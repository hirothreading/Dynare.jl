# `USE_TLS=1`: `blas_memory_alloc` still takes two global mutexes at every call

**Version:** develop at `72195b1` (2026-12-26); the same lock sites are in 0.3.23, 0.3.29 and 0.3.30.
**Platforms measured:** macOS arm64 (Apple M4) and macOS x86_64 (Xeon E5-2697 v2), clang, pthreads, `USE_THREAD=1`,
`DYNAMIC_ARCH=1`, `INTERFACE64=1`, no OpenMP.

## What happens

With `USE_TLS=1` every thread has its own table of buffers, so `blas_memory_alloc` and `blas_memory_free` no longer
need to share anything after the first call. But the thread-local version of `driver/others/memory.c` still takes a
global lock three times in each `blas_memory_alloc`, only to read values that are written once:

- `blas_memory_alloc` locks `alloc_lock` to read `memory_initialized` (lines 1244-1246 at `72195b1`);
- `get_memory_table` locks `key_lock` twice to read `local_storage_key` (lines 644-646 and 659-661).

(`blas_memory_free` takes no lock in this version.)

A program that calls many small BLAS or LAPACK routines from several of its own threads, with OpenBLAS itself on one
thread, therefore contends on these two mutexes at every `gemm`, `trsm`, `getrf`, ... call, and a contended pthread
mutex sleeps in the kernel. The effect is the one `USE_TLS=1` is meant to remove; in our measurements a `USE_TLS=1`
build gained little over the default allocator for this reason.

## Measurements

The program is an econometrics package in Julia (likelihood evaluations of state-space models: many BLAS and LAPACK
calls on matrices with a few tens of rows), run in parallel Julia tasks with OpenBLAS on one thread.
OpenBLAS was built from the tag that the Julia version ships, with `USE_TLS=1`, with and without the patch below, and
compared with the library Julia ships (default allocator).

Time of one evaluation when 1, 2 and 4 run at the same time (Apple M4, OpenBLAS 0.3.29, ms):

| Model | Library | 1 | 2 | 4 |
|---|---|---|---|---|
| A | default allocator | 1.02 | 1.22 | 2.52 |
| A | `USE_TLS=1` with the patch | 1.02 | 1.06 | 1.22 |
| B | default allocator | 0.96 | 1.21 | 2.71 |
| B | `USE_TLS=1` with the patch | 0.96 | 1.00 | 1.15 |

A numerical Hessian (1333 evaluations) on 1, 2, 4 and 12 tasks (Xeon E5-2697 v2, 12 cores, OpenBLAS 0.3.30, seconds):

| Library | 1 | 2 | 4 | 12 |
|---|---|---|---|---|
| default allocator | 4.61 | 3.34 | 3.17 | 3.38 |
| `USE_TLS=1` with the patch | 4.70 | 2.64 | 1.70 | 1.34 |

The numerical results of the patched build are identical to the last bit to those of the library Julia ships (about
32,000 recorded values on arm64 and 31,000 on x86_64, there apart from the sign bit of results that are NaN with
both), and a stress run of 60,000 random BLAS and LAPACK jobs on 8 threads gave the results of a serial run.

## A possible change

The patch below (against 0.3.29; it applies unchanged to 0.3.23, 0.3.30 and to develop at `72195b1`) reads the two
values without the locks:

- in `blas_memory_alloc`, `memory_initialized` is read without `alloc_lock`, behind an acquire fence; the
  initialisation, still done under `alloc_lock` with the second check, sets it behind a release fence, after
  `blas_memory_init` has created the key;
- in `get_memory_table`, `local_storage_key` is read without `key_lock`, and the call of `blas_memory_init` from there
  is dropped: the key exists before `memory_initialized` is set, and `blas_memory_alloc` has checked that flag before
  it calls `get_memory_table`.

The patch is what we tested, not necessarily what you would want to merge: with `HAVE_C11` `memory_initialized` is
already `_Atomic`, so a plain atomic load would do there, and `pthread_once` for the key would be an alternative. We
have not tested Windows (`TlsGetValue`), OpenMP builds (which don't take this path) or `blas_shutdown` followed by
further calls. If the locked reads are there on purpose (for a thread sanitizer, say), an atomic load would keep
that without the mutex. Glad to test a different version of the change on both machines.

Related, for the default allocator: #1782 and #2247.

```diff
--- a/driver/others/memory.c	2026-12-26 01:54:29
+++ b/driver/others/memory.c	2026-12-26 01:54:29
@@ -594,12 +594,7 @@
 /* Returns a pointer to the start of the per-thread memory allocation data */
 static __inline struct alloc_t ** get_memory_table(void) {
 #if defined(SMP)
-LOCK_COMMAND(&key_lock);
-lsk=local_storage_key;
-UNLOCK_COMMAND(&key_lock);
-  if (!lsk) {
-    blas_memory_init();
-  }
+  /* no lock: the key is created before memory_initialized is set, which blas_memory_alloc has read with a fence */
 #  if defined(OS_WINDOWS)
   struct alloc_t ** local_memory_table = (struct alloc_t **)TlsGetValue(local_storage_key);
 #  else
@@ -608,14 +603,7 @@
 #else
   static struct alloc_t ** local_memory_table = NULL;
 #endif /* defined(SMP) */
-#if defined (SMP)
-LOCK_COMMAND(&key_lock);
-lsk=local_storage_key;
-UNLOCK_COMMAND(&key_lock);
-  if (lsk && !local_memory_table) {
-#else
  if (!local_memory_table) {
-#endif /* defined(SMP) */
     local_memory_table = (struct alloc_t **)malloc(sizeof(struct alloc_t *) * NUM_BUFFERS);
     memset(local_memory_table, 0, sizeof(struct alloc_t *) * NUM_BUFFERS);
 #if defined(SMP)
@@ -1194,9 +1182,8 @@
 
 #if defined(SMP) && !defined(USE_OPENMP)
 int mi;
-LOCK_COMMAND(&alloc_lock);
 mi=memory_initialized;
-UNLOCK_COMMAND(&alloc_lock);
+__atomic_thread_fence(__ATOMIC_ACQUIRE);
   if (!LIKELY_ONE(mi)) {
 #else
   if (!LIKELY_ONE(memory_initialized)) {
@@ -1226,6 +1213,7 @@
 #endif
 #endif
 
+      __atomic_thread_fence(__ATOMIC_RELEASE);
       memory_initialized = 1;
 
 #if defined(SMP) && !defined(USE_OPENMP)
```
