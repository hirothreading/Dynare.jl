#!/bin/bash
# For each stoch_simul option of the Dynare 7.2 manual: what the preprocessor puts in the JSON
# ("options" of the stoch_simul statement), which is what src/perturbations.jl (StochSimulOptions) reads.
# No MATLAB, no Julia. Usage: preprocessor_options.sh [path to dynare-preprocessor]
#   default: the 7.2 binary of the Mac mini. Output: preprocessor_options.txt. (The artifact of
#   DynarePreprocessor_jll in ~/.julia/artifacts does not run outside Julia on this machine, dyld error, so the
#   7.0 JSON could not be compared; the 7.2 NEWS lists no change to stoch_simul options, see README.md.)
PP=${1:-/Applications/Dynare/7.2-arm64/preprocessor/dynare-preprocessor}
TMP=$(mktemp -d)
cd "$TMP"
base='var y; varexo e; parameters rho; rho=0.9; model; y = rho*y(-1)+e; end; shocks; var e; stderr 0.01; end;'
echo "# preprocessor: $PP"
i=0
while IFS= read -r opt; do
  i=$((i+1)); f=o$i
  echo "$base stoch_simul($opt) y;" > $f.mod
  err=$("$PP" $f.mod json=compute onlyjson 2>&1 | grep -i error)
  if [ -n "$err" ]; then echo "[$opt] ERROR: $err"; else
    python3 -I - <<PYEOF
import json
j=json.load(open('$f/model/json/modfile.json'))
for s in j['statements']:
    if s.get('statementName')=='stoch_simul': print('[$opt] ->', s['options'])
PYEOF
  fi
done <<'LIST'
ar=3
drop=10
hp_filter=1600
one_sided_hp_filter=100
bandpass_filter
bandpass_filter=[6 32]
filtered_theoretical_moments_grid=256
irf=20
irf_shocks=(e)
relative_irf
irf_plot_threshold=1e-8
nocorr
nodecomposition
nofunctions
nomoments
nomodelsummary
nograph
graph
nodisplay
graph_format=pdf
graph_format=(pdf,eps)
noprint
print
order=1
order=3
k_order_solver
periods=100
qz_criterium=1.0001
qz_zero_threshold=1e-5
replic=30
simul_replic=2
solve_algo=2
aim_solver
conditional_variance_decomposition=[1 2]
conditional_variance_decomposition=[1:3]
conditional_variance_decomposition=4
pruning
partial_information
dr=cycle_reduction
dr=logarithmic_reduction
dr=aim
dr=default
dr_cycle_reduction_tol=1e-8
dr_cycle_reduction_maxiter=50
dr_logarithmic_reduction_tol=1e-11
dr_logarithmic_reduction_maxiter=60
loglinear
tex
dr_display_tol=1e-5
contemporaneous_correlation
spectral_density
LIST
rm -rf "$TMP"
