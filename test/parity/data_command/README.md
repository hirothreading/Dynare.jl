# Parity test: the command `data(file = ...)`

Dynare.jl against MATLAB Dynare 7.2 (stock files) for the command `data` (statement `estimation_data` of the
preprocessor's JSON; `src/estimation/data.jl`), which gives the data of the commands that follow in the place of the options
`datafile`, `first_obs` and `nobs` of `estimation`. MATLAB: `matlab/utilities/dataset/makedataset.m`,
`matlab/estimation/dynare_estimation_init.m`, `matlab/dseries/src/read/load_csv_file_data.m`.

## What MATLAB does (established by these runs)

- `data` only records its options (`options_.dataset`); the file is read by the commands that need the data. A second
  `data` command replaces the options it gives and keeps the others (`toy_two_commands`, `toy_nobs_first_command`).
- `first_obs` and `last_obs` are dates; a file without dates has the dates 1Y, 2Y, ... (`first_obs = 71Y`: row 71).
- The options `first_obs` and `nobs` of the commands that follow (`estimation`, `calib_smoother`, `shock_decomposition`) don't
  change the sample, without a message (`dc_sw_ignored`, `toy_calib_smoother_options`). `first_obs` still dates the
  observation trends: their first period is 1, not the row of the file, unless a command gives `first_obs`
  (`toy_trend*`).
- `data` and a `datafile` option exclude each other, also if the `datafile` was that of an earlier command.
- The files are read with `dseries`: `.csv`, `.m` and `.mat` files with dates (`INIT__`) keep them.
- `xls_sheet` and `xls_range` of the command are read by nothing (`toy_xls_options`).
- A first column of text in a CSV file holds dates, whatever its name: `1901Y`, `1901A`, `1950S1`, `1950H1`, `1950Q1`,
  `1950M1`, `1950W1`, in capitals or not, `1950-01-31`. Only the first is read. `1950-Q1` and `1950-01` are errors; a column of
  numbers (`1901`) is a series.
- The BVAR commands don't see the data of the command (`toy_bvar`: an error).

Two faults of Dynare 7.2:

- `last_obs` and `nobs` both given: "Unrecognized function or variable 'lastobs'" (makedataset.m checks that the options are
  consistent before it sets `lastobs`).
- `realtime_shock_decomposition` after a `data` command runs the smoother of every vintage on the whole sample
  (`dc_sw_rt`), because it asks for the vintages through `options_.nobs`: the results aren't real-time decompositions.

## Where Dynare.jl differs

- `last_obs` with `nobs`: used if they agree, else the error that MATLAB's message announces.
- `realtime_shock_decomposition`: the vintages, as with the options of `estimation`.
- `first_obs` and `nobs` of the later commands: ignored as in MATLAB, with a warning.
- Errors where MATLAB runs: `series` (the name of a MATLAB object), `xls_sheet` and `xls_range`; `first_obs` of `estimation`
  after `data` with trends or `heteroskedastic_filter`; `estimation(datafile = <file with dates>, first_obs = N)` with trends.
- The date form `1950-Q1` and a column of years named `date`, `dates`, `period`, `periods` or `time` are read as dates; rows whose
  dates don't follow each other give a warning (and are numbered from the first, as in MATLAB).

## Files

| File | What |
|---|---|
| `dc_sw_*.mod` | Smets and Wouters (2007), estimation at the mode file, then `shock_decomposition` and `conditional_forecast`: the options (`dc_sw_options`), the command (`_file`), dates (`_dated`), options that are ignored (`_ignored`), a `.mat` file (`_mat`), a dated `datafile` (`_datafile_dated`), real-time decompositions (`_rt`, `_rt_options`) |
| `dc_nkm_*.mod` | NKM with the piecewise Kalman filter, estimation at the initial values, periods 11 to 110: options, command, dates, `.m` file |
| `cases.txt`, `toy_common.inc` | options and errors on an AR(1) of NKM's output growth |
| `date_formats.txt` | first columns of CSV files |
| `make_inputs.sh` | writes `usmodel_dated.csv`, `nkm_dated.csv`, `nkm_dseries.m` from the data of `../sw2007` and `../occbin_nkm` |
| `make_fixtures.m`, `run_matlab.sh` | write `fixtures.csv` (about 5 minutes) |
| `test_data_command.jl`, `test_data_command_calib_smoother.jl` | the tests |

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for the log likelihood, the decompositions and the smoothed values; dates and
numbers of observations exact; the log likelihood with the command equals that with the options bit for bit.
`conditional_forecast` averages random draws: MATLAB's runs, from one seed, give the same values with the command and with the
options, and so do Dynare.jl's; its own parity test is `../conditional_forecast`.
