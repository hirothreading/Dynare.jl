# The measured-noise criterion for ill-conditioned test points (decided by the user on 2026-12-22),
# shared by the parity tests that list such points. Included by each of them; safe to include twice.

using Dynare.Printf: @printf, @sprintf    # outside the block below: its macros are expanded before it runs

if !@isdefined(MEASURED_NOISE_FACTOR)

"""
The factor, the number of perturbed runs and the relative size of the perturbation of the
measured-noise criterion. Fixed in advance (2026-12-22); never changed after seeing results.
"""
const MEASURED_NOISE_FACTOR = 10
const MEASURED_NOISE_RUNS = 4
const MEASURED_NOISE_PERTURBATION = 1e-13

"""
    measured_noise_plain(matlab)

The plain tolerance of a parity check, `1e-9 * max(1, |MATLAB|)`: what a point that is not
listed as ill conditioned must meet.
"""
measured_noise_plain(matlab) = 1e-9 * max(1.0, abs(matlab))

"""
    measured_noise_bound(matlab, move; plain = measured_noise_plain(matlab))

The bound of the measured-noise criterion for a point listed as ill conditioned:

    |Julia - MATLAB| <= 10 * move + 1e-9 * max(1, |MATLAB|)

where `move` is how far MATLAB's own result moves at that point when the model's parameters are
nudged: the maximum over 4 perturbed MATLAB runs of `|result(perturbed) - result(base)|`, each run
with every parameter `p` replaced by `p * (1 + 1e-13 * s)` (`s = ±1`, signs drawn once from a fixed,
recorded seed; a parameter equal to 0 gets `1e-13 * s`). `move` is measured by the MATLAB fixture
script of the test's folder and stored with the fixtures (the base run reproduces the committed
fixture bit for bit). Where MATLAB's own result does not repeat itself bit for bit (the order-3
decision rules of the DSGE_mod sweep, decided 2026-12-22), the base of the move is the committed
fixture value, so MATLAB's run-to-run spread counts as part of its noise; the bound is the same.
The factor 10, the 4 runs and the 1e-13 are fixed in advance.

`plain` is the second term; it is `1e-9 * max(1, |MATLAB|)` (the plain rule of the parity tests)
unless a test states its own plain tolerance for the quantity, for example a bound on a sum of
entries. Points not listed keep the plain rule alone. A point may be listed only if its measured
`10 * move` exceeds `plain` ([`measured_noise_listable`](@ref)); a `move` that was not measured
(NaN: a perturbed run failed or changed the structure of the result) makes no point listable.
"""
measured_noise_bound(matlab, move; plain = measured_noise_plain(matlab)) = MEASURED_NOISE_FACTOR * move + plain

"""
    measured_noise_listable(matlab, move; plain = measured_noise_plain(matlab))

Whether a point may be listed as ill conditioned: its measured `10 * move` exceeds the plain
tolerance (false for a `move` that was not measured).
"""
measured_noise_listable(matlab, move; plain = measured_noise_plain(matlab)) =
    isfinite(move) && MEASURED_NOISE_FACTOR * move > plain

"""
    measured_noise_check(label, julia, matlab, move; plain = measured_noise_plain.(matlab), io = stdout)

Applies the measured-noise criterion ([`measured_noise_bound`](@ref)) to one listed point, or to the
entries of one listed quantity (`julia`, `matlab`, `move` and `plain` of the same length). An entry
that may be listed ([`measured_noise_listable`](@ref)) must satisfy `|Julia - MATLAB| <= 10 * move +
plain`; an entry that may not (its `10 * move` does not exceed `plain`, or its move was not measured)
keeps the plain rule `|Julia - MATLAB| <= plain`. NaN on both sides passes; NaN on one side fails.
Prints one audit line: the entry with the largest gap / bound, its MATLAB value, gap, move, bound,
margin (bound - gap) and bound relative to |MATLAB| (a bound near or above |MATLAB| asserts little),
and whether the point may be listed. Returns `(ok, listable, gap, move, bound, margin, ratio)`:
`listable` is true when at least one entry may be listed.
"""
function measured_noise_check(label, julia, matlab, move; plain = measured_noise_plain.(matlab), io = stdout)
    j, m, mv, pl = julia isa Number ? ([julia], [matlab], [move], [plain]) :
                   (collect(julia), collect(matlab), collect(move), collect(plain))
    if !(length(j) == length(m) == length(mv) == length(pl))
        @printf(io, "  %s: %d Julia values, %d MATLAB values, %d moves: not comparable\n", label, length(j), length(m), length(mv))
        return (ok = false, listable = false, gap = Inf, move = NaN, bound = NaN, margin = -Inf, ratio = Inf)
    end
    ok = true
    listable = false
    worst = (ratio = -Inf, k = 0, gap = 0.0, bound = 0.0)
    for k in eachindex(m)
        if isnan(j[k]) && isnan(m[k])
            continue
        end
        entry_listable = measured_noise_listable(m[k], mv[k]; plain = pl[k])
        listable |= entry_listable
        gap = abs(j[k] - m[k])
        bound = entry_listable ? measured_noise_bound(m[k], mv[k]; plain = pl[k]) : pl[k]
        pass = gap <= bound        # false for a NaN gap or bound
        ok &= pass
        ratio = pass ? gap / bound : Inf
        if ratio > worst.ratio || worst.k == 0
            worst = (ratio = ratio, k = k, gap = isnan(gap) ? Inf : gap, bound = bound)
        end
    end
    k = worst.k
    if k == 0
        @printf(io, "  %-48s no finite values\n", label)
        return (ok = ok, listable = listable, gap = 0.0, move = NaN, bound = NaN, margin = NaN, ratio = 0.0)
    end
    @printf(io, "  %-48s MATLAB %.10g, gap %.2e, move %.2e, bound %.2e (%.1e relative), margin %.2e (gap/bound %.2f)%s%s\n",
            label, m[k], worst.gap, mv[k], worst.bound, worst.bound / max(1.0, abs(m[k])), worst.bound - worst.gap,
            worst.ratio, length(m) > 1 ? @sprintf(", worst of %d entries", length(m)) : "",
            listable ? "" : "; NOT LISTABLE (10 move <= plain tolerance, or move not measured)")
    return (ok = ok, listable = listable, gap = worst.gap, move = mv[k], bound = worst.bound,
            margin = worst.bound - worst.gap, ratio = worst.ratio)
end

"""
    measured_noise_nan_check(label, julia, flips, lo, hi; io = stdout)

A point where MATLAB's own result is NaN in its base run and not NaN in `flips > 0` of its
$(MEASURED_NOISE_RUNS) perturbed runs (the same perturbation as for the moves): whether MATLAB returns
a value there is not determined at the tolerance (extension of the criterion by the lead, 2026-12-22,
for a threshold that MATLAB applies to a rounding-size quantity). `lo` and `hi` are the smallest and
the largest of MATLAB's perturbed values that are not NaN. Dynare.jl may return NaN (MATLAB's base
result) or a value `julia` with

    lo - bound <= julia <= hi + bound,   bound = $(MEASURED_NOISE_FACTOR) (hi - lo) + 1e-9 max(1, |lo|, |hi|)

Prints one audit line and returns `(ok, listable, gap, bound)`: `listable` is `flips > 0` with
finite `lo` and `hi` (a point may be listed only then), `gap` the distance of `julia` from
`[lo, hi]` (0 inside it, NaN for a NaN `julia`).
"""
function measured_noise_nan_check(label, julia::Real, flips::Real, lo::Real, hi::Real; io = stdout)
    listable = flips > 0 && isfinite(lo) && isfinite(hi)
    if !listable
        @printf(io, "  %-48s NOT LISTABLE (MATLAB's NaN did not move in its perturbed runs, or no values recorded)\n", label)
        return (ok = false, listable = false, gap = NaN, bound = NaN)
    end
    bound = MEASURED_NOISE_FACTOR * (hi - lo) + 1e-9 * max(1.0, abs(lo), abs(hi))
    if isnan(julia)
        @printf(io, "  %-48s MATLAB NaN, and %.10g to %.10g in %d of %d perturbed runs; Julia NaN, as MATLAB's base run\n",
                label, lo, hi, flips, MEASURED_NOISE_RUNS)
        return (ok = true, listable = true, gap = NaN, bound = bound)
    end
    gap = max(lo - julia, julia - hi, 0.0)
    @printf(io, "  %-48s MATLAB NaN, and %.10g to %.10g in %d of %d perturbed runs; Julia %.10g, gap %.2e, bound %.2e (%.1e relative)\n",
            label, lo, hi, flips, MEASURED_NOISE_RUNS, julia, gap, bound, bound / max(1.0, abs(lo), abs(hi)))
    return (ok = gap <= bound, listable = true, gap = gap, bound = bound)
end

"""
    measured_noise_machine(file)

The computer MATLAB reported in a fixture file's header (`#` lines: `MACA64`, `MACI64`, `GLNXA64`,
`PCWIN64`), or `nothing`. A noise fixture is valid only with fixtures written on the same kind of
machine: MATLAB's results differ in the last bits between platforms.
"""
function measured_noise_machine(file)
    for line in eachline(file)
        startswith(line, "#") || continue
        m = match(r"\b(MACA64|MACI64|GLNXA64|PCWIN64)\b", line)
        m === nothing || return String(m.captures[1])
    end
    return nothing
end

end # if !@isdefined(MEASURED_NOISE_FACTOR)
