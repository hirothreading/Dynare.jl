#!/bin/bash
# Runs one of this folder's MATLAB scripts with MATLAB Dynare 7.2, on copies in a temporary
# folder and in batch mode with output redirected (CLAUDE.md §6). Override paths with
# DYNARE_REF / MATLAB.
# Usage: run_matlab.sh make_inputs   (needs SOURCE_DIR with the two 7.2 .mat files, see README.md)
#        run_matlab.sh make_fixtures (writes fixtures.csv)
#        run_matlab.sh check_zlb     (writes check_zlb.txt)
#        run_matlab.sh make_pkf_trace (writes pkf_trace.csv and pkf_coverage.txt; TRACE_DRAWS=7,37
#                                      also traces those draws of pkf_branch_scan.csv)
#        run_matlab.sh scan_pkf_branches (writes pkf_branch_scan.csv)
#        run_matlab.sh make_pkf_noise (writes pkf_branch_scan_noise.csv from pkf_branch_scan.csv)
#        run_matlab.sh make_mode_fixtures (writes fixtures_mode.csv; one mode search, about 12 minutes)
#        run_matlab.sh evaluate_points (writes fixtures_points.csv from points_to_evaluate.csv)
#        run_matlab.sh make_smoother_fixtures (writes fixtures_smoother_{pkf,ivf,regimes,pkf_trace}.csv and
#                                     smoother_checks.txt; needs full_7.2/NKM_mh_mode_saved.mat; about 5 minutes)
#        run_matlab.sh scan_smoother_branches (writes smoother_branch_scan.csv/.txt; SCAN_EXTRA=<n> adds n draws)
#        run_matlab.sh make_smoother_branch_fixtures (writes fixtures_smoother_branches*.csv; needs smoother_branch_scan.csv)
#        run_matlab.sh make_tools_fixtures (occbin_write_regimes and smoother2histval: fixtures_write_regimes_*.csv, fixtures_histval_*.csv, tools_checks.txt)
#        run_matlab.sh make_smoother_option_fixtures (occbin_setup smoother options: fixtures_smoother_options*.csv, smoother_option_checks.txt; about 12 minutes)
#        run_matlab.sh make_mcmc_fixtures (smoother after an MCMC: smoother_mcmc_fields.txt, fixtures_smoother_mcmc_*.csv; three MCMC runs, about 10 minutes)
#        run_matlab.sh time_matlab   (writes ../../../benchmark/occbin_nkm/matlab_timings.csv;
#                                     MATLAB_THREADS=<n> sets maxNumCompThreads)
set -u
SCRIPT=${1:?usage: run_matlab.sh make_inputs|make_fixtures|check_zlb|make_pkf_trace|scan_pkf_branches|make_pkf_noise|make_mode_fixtures|evaluate_points|make_smoother_fixtures|scan_smoother_branches|make_smoother_branch_fixtures|make_tools_fixtures|make_mcmc_fixtures|make_smoother_option_fixtures|time_matlab}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/NKM_common.inc" "$HERE/nkm_pkf.mod" "$HERE/nkm_pkf_mode.mod" "$HERE/nkm_ivf.mod" "$HERE/nkm_pkf_smoother.mod" "$HERE/nkm_pkf_smoother_redux.mod" "$HERE/nkm_ivf_smoother.mod" "$HERE"/nkm_pkf_smoother_write_regimes.mod "$HERE"/nkm_pkf_smoother_histval*.mod "$HERE/nkm_pf_histval_file.mod" "$HERE/nkm_solver_write_regimes.mod" "$HERE"/nkm_pkf_smoother_mcmc*.mod "$HERE"/nkm_pkf_smoother_opt_*.mod "$HERE/nkm_ivf_smoother_mcmc.mod" "$HERE/smoother_lib.m" "$HERE/smoother_fixture_set.m" "$HERE/smoother_instrument.m" "$HERE/smoother_uninstrument.m" "$HERE/$SCRIPT.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/"
if [ "$SCRIPT" = make_inputs ]; then
    cp "${SOURCE_DIR:?set SOURCE_DIR}/dataobsfile.mat" "$SOURCE_DIR/NKM_mh_mode_saved.mat" "$TMP/"
else
    cp "$HERE/nkm_data.csv" "$HERE/nkm_mode_file_point.csv" "$TMP/"
    # the mode file of the 7.2 test, for the smoother models (mode_file=NKM_mh_mode_saved)
    cp "$HERE/full_7.2/NKM_mh_mode_saved.mat" "$TMP/"
    [ -f "$HERE/pkf_branch_scan.csv" ] && cp "$HERE/pkf_branch_scan.csv" "$TMP/"
    [ -f "$HERE/points_to_evaluate.csv" ] && cp "$HERE/points_to_evaluate.csv" "$TMP/"
    [ -f "$HERE/smoother_branch_scan.csv" ] && cp "$HERE/smoother_branch_scan.csv" "$TMP/"
    [ -f "$HERE/fixtures_smoother_branches_points.csv" ] && cp "$HERE/fixtures_smoother_branches_points.csv" "$TMP/"
fi
mkdir -p "$HERE/../../../benchmark/occbin_nkm"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" BENCH_DIR="$(cd "$HERE/../../../benchmark/occbin_nkm" && pwd)" \
    "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
