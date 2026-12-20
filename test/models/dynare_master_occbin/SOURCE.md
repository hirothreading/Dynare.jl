# Source of this folder

Dynare's OccBin tests and demos, `tests/occbin/` of the `master` branch of
https://git.dynare.org/Dynare/dynare (Dynare Team, GPL-3+), as downloaded by the user (files dated
2026-12-17; the commit isn't known). Copied unchanged on 2026-12-20, `.DS_Store` files removed.
Test material for Dynare.jl; don't edit it here (copy a file elsewhere to change it).

**The parity reference stays MATLAB Dynare 7.2** (CLAUDE.md), and the reference model for OccBin
estimation is 7.2's `NKM.mod` in `test/parity/occbin_nkm/full_7.2/`. `NKM_common.inc`,
`NKM_mh_mode_saved.mat` and `dataobsfile.mat` here are byte-identical to 7.2's; `filter/NKM.mod`
is not: it adds the estimation options `smoothed_shock_variance`, `filter_covariance` and
`updated_covariance` and calls `occbin.forecast` with `oo_.histval`.

## Which files the Dynare 7.2 preprocessor accepts (checked 2026-12-20)

Parse check only (`dynare-preprocessor <file> onlyjson`), not a MATLAB run:

| File | Dynare 7.2 preprocessor |
|---|---|
| `filter/NKM.mod` | rejected: `smoothed_shock_variance` (not in 7.2) |
| `filter/NKM_calib_smoother.mod` | rejected: `smoothed_shock_variance` (not in 7.2) |
| `filter/NKM_0_std_shocks.mod` | parses |
| `filter/NKM_non_restrict_state_space.mod` | parses |
| `model_borrcon/borrcon.mod`, `borrcon_0_std_shocks.mod` | parse |
| `model_irrcap_twoconstraints/dynrbc.mod`, `dynrbc_0_std_shocks.mod` | parse |
| `model_irrcap_twoconstraints/dynrbc_token_xfail.mod` | rejected, as intended: an expected-failure test (exogenous variable in `occbin_constraints`) |
| `ppf/bf_ppf.mod`, `ppf/swpkfppf.mod` | parse |

`updated_covariance` appears once in 7.2's MATLAB code but is not a 7.2 `.mod` option either.

## Files (sha256)

```
3c0281c1efeda58b7ac309ec3b0a278a0f9a33ce78c650968b10375886957dec  ./filter/NKM.mod
3641ca6626fdafa753c28e604690cb7d3ca1bc08383c3eae578c5ff0f52a0b76  ./filter/NKM_0_std_shocks.mod
6c2acb0639d07902d0724f268d4847618c665df7991b51218d2a39e943ef4863  ./filter/NKM_calib_smoother.mod
4667345d834bfdcf76b8992887a55950c79891bc27e7a605a5350310ae1f39fe  ./filter/NKM_common.inc
6eecd4845a3fa836dd52a551992eb0e6474e90c7b28da7718d91d4b5f12e6e8e  ./filter/NKM_mh_mode_saved.mat
033179e71e25ef04e4daf86a51b4c8c5173225aa23f58c808a074c2792f98c91  ./filter/NKM_non_restrict_state_space.mod
8931fe701007f384408f93ea5536561dce09396ac554ff5788113ac3689711a6  ./filter/dataobsfile.mat
4c4df31e59fa4f8ed591ab4c3956d469ed8469042aab7e3b6ddcf96fdb4480c4  ./model_borrcon/borrcon.mod
929f4fd44d86a861384343686d819d65634d6346b87eba43d977f7a4a34486ba  ./model_borrcon/borrcon_0_std_shocks.mod
d5cf8ba1ad3130bcfbe9b59af13c66d8a98e4be4d737c6e6f0987a925fd66372  ./model_borrcon/borrcon_common.inc
5df9c478e04f34f2717d69ffc9bdf80a0efb877d933b2cc1fe1aa316ce63f0ff  ./model_irrcap_twoconstraints/dynrbc.mod
2eb47ef29b05bfa9ba3c2f0f7df10302853ff8a8d7781b5a3b7600ba892a97db  ./model_irrcap_twoconstraints/dynrbc_0_std_shocks.mod
990203d7ea2452949811679d78c121cb0e2517fe5bbeda0097bf20ccc6801109  ./model_irrcap_twoconstraints/dynrbc_common.inc
973f7e360110eecac7b5e974575a60bb65bfe9a5a0dd409359c749e58f2cb51c  ./model_irrcap_twoconstraints/dynrbc_token_xfail.mod
a2de75715d810efe2b574d9b145501782c2f906141b4ed87ccf7bacfb8f8a296  ./ppf/bf_ppf.mod
2897e7cecfa0c3504bfe92c92ce258f0f792b0165b3075153a81d65e45af2c04  ./ppf/bf_ppf/metropolis/bf_ppf_mh1_blck1.mat
b94557cb88c087121f26d1745c9ce6a227313fdabc5dc1b72687dbe4255484c2  ./ppf/bf_ppf/metropolis/bf_ppf_mh1_blck2.mat
afb7b59c44bbdf835ab40c35ed042bd1e6a511304712515621f6623e09b0e7ca  ./ppf/bf_ppf/metropolis/bf_ppf_mh1_blck3.mat
9ee54a6e249c932e3a67432f0472bd6c6fff5b8704d6087ddd2a41bff97bf6a2  ./ppf/bf_ppf/metropolis/bf_ppf_mh1_blck4.mat
09126c02fce7c373edff9c78dfad5cb66fab6423c2d407579baebee8d822acb6  ./ppf/bf_ppf/metropolis/bf_ppf_mh_history_0.mat
3114f977138e7b13a0f8049bb8b78c914b5d7eb4afed76a37aa0cdcbb5982ea6  ./ppf/datafile.mat
da7da759f9286a219b34fd4897c5878ed9901cb07419427467590a0f15a354d6  ./ppf/swpkfest/metropolis/swpkfest_mh1_blck1.mat
32a2bec1a76d0d51e8090559adf3ece18ce526c1cc5a5858e698782569a5b76d  ./ppf/swpkfest/metropolis/swpkfest_mh1_blck2.mat
cd08ec726f50bfd0a550f418bff8d18999e6492dc451a8212d763743278843a0  ./ppf/swpkfest/metropolis/swpkfest_mh1_blck3.mat
aa36cf0d38e54d4aed10cacc8fe1848bdbe9045a2c97a5e77b00b20006a49758  ./ppf/swpkfest/metropolis/swpkfest_mh1_blck4.mat
b79ecec824704112f20de14719ef6d58fad71417ca7b3d8f16d4b94845925285  ./ppf/swpkfest/metropolis/swpkfest_mh_history_0.mat
8ef97dc991da32d23dce3c4015249b73ef79ab1993b8bf4f6b37fd6bb5e0c9cd  ./ppf/swpkfest/metropolis/swpkfest_mh_history_1.mat
04b9e1c4f3d78b80d91efe717e71e5cddf547667d50fe9dcb98cf48fac029d36  ./ppf/swpkfest/metropolis/swpkfest_mh_history_2.mat
26d09e4625bc06aafeb2322bbfd71aec7223ee2dfb7bad2a87ff1c899ee87e19  ./ppf/swpkfest_mh_mode.mat
69ac64e98a9c9a3725483615a92970265c9de9daee54750961f87d70f08ec937  ./ppf/swpkfppf.mod
fb9a5d26599bdbfab7afab6e9140752e3b472cc44676eb78e2e64d47cd44c209  ./ppf/usdata_pkf.mat
```
