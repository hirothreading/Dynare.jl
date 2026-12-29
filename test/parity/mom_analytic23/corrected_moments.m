function text = corrected_moments(kind)
% Makes MATLAB run copies of files of Dynare 7.2 (../_common/use_replaced_dynare72.m) with corrections, by exact text replacements (README.md), and returns the text for the headers. kind:
% - 'stock': none;
% - 'verbosity': +mom/default_option_mom_values.m also sets options_mom_.verbosity, without which method_of_moments stops at order 3 (as in ../gmm_smm);
% - 'sylvester': matrix_solver/sylvester3.m with its test for the first 2 x 2 block (reached by the derivatives of the decision rule at order 2 and above, README.md);
% - 'corrected': these two, and the three faults of the derivatives at order 3 that reach the moments of GMM: those of ../identification_order23/corrected_order23.m without the ones of
%   identification alone (the spectrum, the Jacobian of the model). The lines of these three are for order > 2.
% Hand-written; no expected value is typed in here. Does nothing if these files are already in place: the change unloads the MEX files, and MATLAB can crash some time after it unloads one
% whose threads have run. So a MATLAB process has one kind only (run_matlab.sh).
global MOM_FILES
defaults = {}; derivs = {}; pruned = {}; sylvester = {};
text = '';
if ismember(kind, {'verbosity', 'corrected'})
    anchor = 'options_mom_.occbin.smoother.status = false;';
    defaults = {anchor, [anchor newline 'options_mom_.verbosity = options_.verbosity;']};
    text = '; +mom/default_option_mom_values.m with options_mom_.verbosity';
end
if ismember(kind, {'sylvester', 'corrected'})
    % the terms of the columns already solved are left out where a 2 x 2 block starts at column n, the number of rows, in place of column 1, where there are none
    sylvester = {'if i == n', 'if i == 1'};
    text = [text '; matrix_solver/sylvester3.m with the correction of corrected_moments.m'];
end
if strcmp(kind, 'corrected')
    % the permutation of the two future shocks in dghuss
    derivs = {'P_uu_u = I_uuu(:,ipermute(id_uuu,[1,2,3,4])) + I_uuu(:,ipermute(id_uuu,[1,3,4,2]));', ...
              'P_uu_u = I_uuu(:,ipermute(id_uuu,[1,2,3,4])) + I_uuu(:,ipermute(id_uuu,[1,3,2,4]));'};
    % the fourth moments of the last standard error or correlation; the derivative of the variance at lag i uses the variance at lag i-1
    pruned = {'if jp2 < (stderrparam_nbr+corrparam_nbr)', 'if jp2 <= (stderrparam_nbr+corrparam_nbr)';
              ['                Var_zi       = A*Var_zi + B*E_inovzlagi;' newline '                dVar_zi_jpVi = dA(:,:,jpVi)*Var_zi + A*dVar_zi_jpVi + dB(:,:,jpVi)*E_inovzlagi + + B*dE_inovzlagi_jpVi;'], ...
              ['                dVar_zi_jpVi = dA(:,:,jpVi)*Var_zi + A*dVar_zi_jpVi + dB(:,:,jpVi)*E_inovzlagi + + B*dE_inovzlagi_jpVi;' newline '                Var_zi       = A*Var_zi + B*E_inovzlagi;']};
    text = [text '; +identification/get_perturbation_params_derivs.m and +pruned_SS/pruned_state_space_system.m with the corrections of corrected_moments.m'];
end
if strcmp(MOM_FILES, kind), return, end
assert(isempty(MOM_FILES), 'corrected_moments: a MATLAB process has one kind of files (run_matlab.sh)');
MOM_FILES = kind;
use_replaced_dynare72('+mom/default_option_mom_values.m', defaults);
use_replaced_dynare72('+identification/get_perturbation_params_derivs.m', derivs);
use_replaced_dynare72('+pruned_SS/pruned_state_space_system.m', pruned);
use_replaced_dynare72('matrix_solver/sylvester3.m', sylvester);
end
