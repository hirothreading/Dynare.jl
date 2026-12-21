using PATHSolver, Dynare
using Test

context = @dynare "models/global/irbc" "-DN=2" "-DMETHOD=\"NewtonRaphson()\"" "stoponerror" "notmpterms";
# stoponerror on every run (added 2026-12-21): without it a failure is only printed. notmpterms on
# every run: the global methods build their blocks from the model's equations one by one and don't
# support temporary terms (make_block_functions), which dynare() uses by default since 2026-12-21
context = @dynare "models/global/irbc" "-DN=2" "-DMETHOD=\"TrustRegion()\"" "stoponerror" "notmpterms";
context = @dynare "models/global/irbc_irr" "-DN=2" "-DSOLVER=\"NLsolver\"" "stoponerror" "notmpterms";
# irbc_irr.mod doesn't read SOLVER, so this run is the same as the previous one (PATH is not
# exercised by it)
context = @dynare "models/global/irbc_irr" "-DN=2" "-DSOLVER=\"PATHSolver\"" "stoponerror" "notmpterms";
nothing



