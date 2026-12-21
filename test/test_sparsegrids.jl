using PATHSolver, Dynare
using Test

context = @dynare "models/global/irbc" "-DN=2" "-DMETHOD=\"NewtonRaphson()\"" "stoponerror";
# stoponerror on every run (added 2026-12-21): without it a failure is only printed
context = @dynare "models/global/irbc" "-DN=2" "-DMETHOD=\"TrustRegion()\"" "stoponerror";
context = @dynare "models/global/irbc_irr" "-DN=2" "-DSOLVER=\"NLsolver\"" "stoponerror";
# irbc_irr.mod doesn't read SOLVER, so this run is the same as the previous one (PATH is not
# exercised by it)
context = @dynare "models/global/irbc_irr" "-DN=2" "-DSOLVER=\"PATHSolver\"" "stoponerror";
nothing



