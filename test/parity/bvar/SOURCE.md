# Source of the models and the data

| File | Source |
| --- | --- |
| `bvar_sample.csv` | Dynare's test suite, `tests/bvar_a_la_sims/bvar_sample.m`: its two columns, `dy` and `dx`, copied as typed (`make_data.sh`; Dynare.jl reads no `.m` data file) |
| `with_missing.csv` | the first 60 rows of `bvar_sample.csv`, with the value of `dx` left out in row 40 (`make_data.sh`) |
| `bvar_and_dsge.mod` | Dynare's test suite, `tests/bvar_a_la_sims/bvar_and_dsge.mod`, down to `check`. Its commands, shortened, are the case `suite_dsge`: `estimation` with `mode_compute = 4` and without MCMC, 3 lags instead of 8, 12 replications; a `stoch_simul` added. `bvar_standalone.mod` is the case `suite_standalone` (12 replications instead of 1000, without the second `bvar_irf`) |
| `bvar_data.mat` | pydynare, `tests/models/bvar/bvar_data.mat`, unchanged. The commands of its models `bvar_basic`, `bvar_lambda0`, `bvar_loglinear`, `bvar_negative`, `bvar_noconstant`, `bvar_prefilter`, `bvar_priors` are the cases `pyd_*`, with fewer replications and without some of the random commands (`pyd_prefilter`: with a training sample) |
| `../sw2007/usmodel_data.csv` | Smets and Wouters (2007), see `../sw2007/README.md`: the cases `sw*` and `error_*`, written for this folder |

The files of Dynare's test suite were read from their copies in pydynare (`https://github.com/harry-jackson/pydynare`, commit
`98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/dynare_runs/7.2/bvar_a_la_sims/`). Dynare and pydynare: GPL-3 or later. No
result of pydynare is used: the fixtures come from MATLAB Dynare 7.2 (`make_fixtures.m`).

The cases have a small `model` block that the BVAR commands don't use: Dynare.jl can't set up a file without any equation yet
(`test_bvar.jl`, the `@test_broken`).
