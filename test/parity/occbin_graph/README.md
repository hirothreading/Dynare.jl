# Parity test: `occbin_graph` (Track B, phase 1)

## Task notes

MATLAB Dynare 7.2 routines ported (`<DYNARE_REF>/matlab/`): `+occbin/graph.m`, `pltorg.m`,
`varlist_indices.m` (with `nocheck`), `dyn_figure.m`, `dyn_saveas.m`; the driver code the 7.2
preprocessor writes for the command (`var_list_ = {...}; options_occbin_ = struct();
options_occbin_.graph.steady_state = false; occbin.graph(M_, options_, options_occbin_, oo_, var_list_);`).
`graph.m` reads only `oo_.occbin.simul` (`piecewise`, `linear`, `ys`, `exo_pos`,
`shocks_sequence`): it draws neither regimes nor smoother results. `+occbin/plot_regimes.m` and
`+occbin/make_chart.m` are called by no 7.2 code, `+occbin/plot_irfs.m` only after `occbin.irf`;
none is ported. Dynare.jl code: `src/occbin/graph.jl`.

Pictures can't be compared, so the test compares what is drawn: `make_fixtures.m` runs each case
in MATLAB without `nodisplay`, so that the figures stay open, and reads back from the figure
handles each figure's name; each axes' subplot grid and position (its `Position` matched against
MATLAB's own `subplot(r, c, p)` for the grids `pltorg.m` can return), title, lines (identified by
colour and style: zero line, piecewise path, linear path) with their `XData` and `YData`, axis
limits and legend; and the files written in `<case>/graphs`.

## Cases

All run the OccBin solver to the end (error flag 0): none reaches the locally patched failure
branch of the install's `+occbin/solver.m` (PORTING_STATUS.md, "Local patches").

| File | What it is |
|---|---|
| `rbc_occbin.mod` | Dynare 7.2's `examples/occbin/rbc_occbin.mod`, unchanged (sha256 `76cbdbbf09a172653164c9c16fcdc9b0968873213a2228db547a31f57b55c8b3`; Dynare Team, GPL-3+): two constraints, `occbin_graph log_C epsilon Lambda log_K log_Invest A;` (5 endogenous variables, then the shock: one 3 × 2 figure). |
| `rbc_occbin_all.mod` | The same with `occbin_graph;` (all 8 endogenous variables, 3 × 3). |
| `rbc_occbin_noconstant.mod` | The same with `occbin_graph(noconstant) epsilon log_C Lambda;` (shock listed first, drawn last; 3 × 1). |
| `nkm_graph_all.mod` | `../occbin_solver/nkm_solver.mod` (Dynare 7.2's `NKM_common.inc`, unchanged, sha256 `4667345d…`, with surprise shocks and `occbin_solver`; one constraint) with `occbin_graph;`: 24 variables, three figures, the last 3 × 2 (`lr`, `lc` of `pltorg.m`). |
| `nkm_graph_noconstant.mod` | The same with `occbin_graph(noconstant);`. |
| `nkm_graph_dup.mod` | `occbin_graph y pi y epss;`: a name given twice (MATLAB warns and keeps it once). |
| `nkm_graph_epsg.mod` | `occbin_graph(noconstant) c epsg inom;`: a shock that is zero in most periods. |
| `nkm_graph_unknown.mod` | `occbin_graph y foo;`: both preprocessors accept the unknown `foo`; MATLAB drops it silently and draws `y` alone; Dynare.jl does the same, with a warning. |

`fixtures_nograph.csv`: `rbc_occbin.mod` run with dynare's `nograph` option: MATLAB still draws
the figure and writes `rbc_occbin_occbin_1.eps` (`graph.m` ignores `options_.nograph`; pydynare's
DYNARE_BUGS.md, OccBin #71).

Regenerate with `./run_matlab.sh` (copies the files to a temporary folder; MATLAB R2026a, Dynare
7.2 arm64, Mac mini). Fixtures written 2026-12-22.

## Tolerance

Every drawn value (paths, zero line, axis limits): `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`.
Figure names, grids, subplot positions, titles, legends, line sets and file names: exact (MATLAB's
`.eps` names are compared with Dynare.jl's `.png`).

## Not compared with MATLAB (MATLAB fails or differs; checked against the single-case fixtures)

- Several shocks in the list: MATLAB fails ("Index in position 2 is invalid": `exo_index =
  NaN(n)` is an n × n matrix, so the index has NaN entries); Dynare.jl draws each shock as MATLAB
  draws it alone (compared with the `epss` and `epsg` panels of the fixtures).
- A list of shocks only: MATLAB fails on its legend (`h2` undefined); Dynare.jl's legend names the
  piecewise path only.
- `graph_format`, `nodisplay` and the `nograph` keyword of `Dynare.occbin_graph!` (files written,
  formats), smoke tests only.

## Results

2026-12-22, Apple M4, Julia 1.12.5: 670 of 670 checks pass. Largest relative differences:
rbc_occbin 2.2e-16, rbc_occbin_all 2.6e-16, rbc_occbin_noconstant 1.4e-16, nkm_graph_all 2.3e-15,
nkm_graph_noconstant 2.0e-14, nkm_graph_dup 1.3e-15, nkm_graph_epsg 7.8e-16. Two cases are also
run through Dynare 7.2's own preprocessor (`DYNARE_PREPROCESSOR`), with the same results.

Mutation checks: Dynare.jl's `pltorg` of `src/graphics.jl` in place of the port of MATLAB's
makes 15 checks of `nkm_graph_all` fail (it coincides with MATLAB's for the 6 panels of
`rbc_occbin`); axis limits without graph.m's 1% margin make `rbc_occbin_noconstant` fail.
