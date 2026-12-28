// The OccBin estimation model (NKM_common.inc, a copy of test/parity/occbin_nkm/NKM_common.inc) with the LaTeX
// commands. The capital letters of the file's name check the order of the files in the binder.
@#include "NKM_common.inc"

write_latex_original_model(write_equation_tags);
write_latex_dynamic_model(write_equation_tags);
write_latex_static_model;
write_latex_steady_state_model;
write_latex_definitions;
write_latex_parameter_table;
write_latex_prior_table;
collect_latex_files;
