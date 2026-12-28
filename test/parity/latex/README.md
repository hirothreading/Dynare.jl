# LaTeX output commands: parity with MATLAB Dynare 7.2

`write_latex_{original,dynamic,static,steady_state}_model`, `write_latex_definitions`,
`write_latex_parameter_table`, `write_latex_prior_table`, `collect_latex_files`.

- **Fixtures**: `fixtures/<case>/*.tex`, the files that MATLAB Dynare 7.2 (stock files) writes in `<case>/latex/`,
  and the binder `<case>_TeX_binder.tex`. Written by `make_fixtures.m` (`run_matlab.sh`, about two minutes); the
  Dynare and MATLAB versions and the machine are in `fixtures/INFO.txt`.
- **Comparison**: the same set of files, each equal **as text**. No tolerance: numbers are printed with MATLAB's
  formats and must be the same strings.
- **Normalization**: one line only, on both sides: the date of the prior table (`% 28-Dec-2026 02:21:37 `,
  MATLAB's `datestr(now, 0)`), replaced by `% DATE `. The model's name is the same on both sides.
- **Cases** (the `.mod` files of this folder):
  - `sw_latex`: Smets and Wouters (2007) without its estimation; every command; `write_equation_tags`.
  - `NKM_latex`: the OccBin model `NKM` (`NKM_common.inc`, a copy of `test/parity/occbin_nkm/NKM_common.inc`, see
    there for its source): TeX names with backslashes, equation tags with `bind` and `relax`. Its capitals check the
    order of the files in the binder.
  - `nonames_latex`: no TeX names, long names or priors (no prior table); auxiliary variables; several commands on a
    line.
  - `names_latex`: TeX and long names with underscores and percent signs, exogenous deterministic variables,
    `steady_state_model`, a parameter without value (`NaN`).
  - `priors_latex`: every prior shape, shifted and unbounded supports, standard deviations and correlations of shocks
    and measurement errors, declared out of MATLAB's order.
  - `trunc_latex`: `estimation(prior_trunc=0.05, mode_compute=0)` before the table. `trunc_data.csv` is artificial
    (`0.2+0.3*sin(1.7t)+0.1*cos(0.37t^2)`, t = 1..60).
