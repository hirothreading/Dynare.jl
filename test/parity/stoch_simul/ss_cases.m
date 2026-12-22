function cases = ss_cases(model)
% The list of cases of the stoch_simul fixtures (README.md). One case = one .mod file
% <model>/<case>.mod = `@#include "common.inc"` + one stoch_simul statement, run by make_fixtures.m.
% Fields: name, kind (a theoretical moments, b simulation, c IRF, d option), order, pruning,
%         opts (the options of the stoch_simul statement), record_draws (instrumented irf.m keeps the
%         random draws), keep_log (the printed output is kept in printed_<model>.txt).
% MODEL is only used to pick the name of the first shock (irf_shocks) and nothing else: the case list is
% the same for the three models.
shock1 = 'e';
if ~ismember(model, {'example1', 'example2', 'caldara2012', 'rbc_loglinear', 'fs2000', 'sw2007', 'cubic', 'linear'})
    error('unknown model %s', model);
end
cases = struct('name', {}, 'kind', {}, 'order', {}, 'pruning', {}, 'opts', {}, 'record_draws', {}, 'keep_log', {});
if ismember(model, {'fs2000', 'sw2007', 'cubic', 'linear'})
    % added 2026-12-21: decision rules only (stage 1 of the Julia test), orders 1, 2, 3 and k_order_solver at 2
    % (cubic, linear: the zero-Hessian fallback of stoch_simul, M_.hessian_eq_zero)
    common = 'periods=0, irf=0, nograph, nomoments';
    cases(end+1) = mk('a_o1', 'a', 1, false, ['order=1, ' common], false, false);
    cases(end+1) = mk('a_o2', 'a', 2, false, ['order=2, ' common], false, false);
    cases(end+1) = mk('a_o3', 'a', 3, false, ['order=3, ' common], false, false);
    cases(end+1) = mk('d_o2_kord', 'd', 2, false, ['order=2, k_order_solver, ' common], false, false);
    return
end
if strcmp(model, 'rbc_loglinear')
    % only for the loglinear option (order 1 only: "Loglinear options currently only works at order 1")
    cases(end+1) = mk('a_o1', 'a', 1, false, 'order=1, periods=0, irf=0, nograph, contemporaneous_correlation, conditional_variance_decomposition=[1 4 20]', false, false);
    cases(end+1) = mk('a_o1_loglinear', 'a', 1, false, 'order=1, loglinear, periods=0, irf=0, nograph, contemporaneous_correlation, conditional_variance_decomposition=[1 4 20]', false, true);
    cases(end+1) = mk('b2_o1_loglinear', 'b', 1, false, 'order=1, loglinear, periods=100, drop=30, irf=0, nograph, contemporaneous_correlation', false, false);
    cases(end+1) = mk('c_o1', 'c', 1, false, 'order=1, irf=40, nograph, nomoments, nofunctions', false, false);
    cases(end+1) = mk('c_o1_loglinear', 'c', 1, false, 'order=1, loglinear, irf=40, nograph, nomoments, nofunctions', false, false);
    return
end
% orders: 1, 2 (no pruning), 2p (pruning), 3 (no pruning), 3p (pruning)
variants = {'o1', 1, false; 'o2', 2, false; 'o2p', 2, true; 'o3', 3, false; 'o3p', 3, true};
common = 'irf=0, nograph, contemporaneous_correlation';
for v = 1:size(variants, 1)
    tag = variants{v, 1}; ord = variants{v, 2}; pr = variants{v, 3};
    pstr = ''; if pr, pstr = ', pruning'; end
    % A: theoretical moments and decision rules
    opts = sprintf('order=%d%s, periods=0, %s', ord, pstr, common);
    if ord <= 2
        opts = [opts ', conditional_variance_decomposition=[1 4 20]']; %#ok<AGROW>
    end
    cases(end+1) = mk(['a_' tag], 'a', ord, pr, opts, false, ismember(tag, {'o1', 'o2', 'o2p'})); %#ok<AGROW>
    % B: simulation with periods
    opts = sprintf('order=%d%s, periods=100, drop=30, %s', ord, pstr, common);
    cases(end+1) = mk(['b2_' tag], 'b', ord, pr, opts, false, false); %#ok<AGROW>
end
% C: IRFs. Order 1: deterministic.
cases(end+1) = mk('c_o1', 'c', 1, false, 'order=1, irf=40, nograph, nomoments, nofunctions', false, false);
cases(end+1) = mk('c_o1_rel', 'c', 1, false, 'order=1, irf=40, relative_irf, nograph, nomoments, nofunctions', false, false);
cases(end+1) = mk('c_o1_shocks', 'c', 1, false, sprintf('order=1, irf=40, irf_shocks=(%s), nograph, nomoments, nofunctions', shock1), false, false);
% C: IRFs at order >= 2, small replic and drop, the draws of irf.m are recorded
for v = 2:size(variants, 1)
    tag = variants{v, 1}; ord = variants{v, 2}; pr = variants{v, 3};
    pstr = ''; if pr, pstr = ', pruning'; end
    cases(end+1) = mk(['c_' tag], 'c', ord, pr, sprintf('order=%d%s, irf=20, replic=20, drop=20, nograph, nomoments, nofunctions', ord, pstr), true, false); %#ok<AGROW>
end
cases(end+1) = mk('c_o2_rel', 'c', 2, false, 'order=2, irf=20, replic=20, drop=20, relative_irf, nograph, nomoments, nofunctions', true, false);
cases(end+1) = mk('c_o2_shocks', 'c', 2, false, sprintf('order=2, irf=20, replic=20, drop=20, irf_shocks=(%s), nograph, nomoments, nofunctions', shock1), true, false);
cases(end+1) = mk('c_o3p_rel', 'c', 3, true, 'order=3, pruning, irf=20, replic=20, drop=20, relative_irf, nograph, nomoments, nofunctions', true, false);
% C: IRFs at order >= 2 with many replications and the default drop (100): only the mean and the
% Monte Carlo standard error are kept (statistical comparison)
for v = 2:size(variants, 1)
    tag = variants{v, 1}; ord = variants{v, 2}; pr = variants{v, 3};
    pstr = ''; if pr, pstr = ', pruning'; end
    cases(end+1) = mk(['c_stat_' tag], 'c', ord, pr, sprintf('order=%d%s, irf=30, replic=1000, nograph, nomoments, nofunctions', ord, pstr), false, false); %#ok<AGROW>
end
% C: the same with the default replic (50 at order >= 2) and default drop (100), irf=30, for the two pruned cases: what stoch_simul(order=k) gives
% without options; the Monte Carlo standard error of each point is recorded too
for v = [3 5]
    tag = variants{v, 1}; ord = variants{v, 2}; pr = variants{v, 3};
    pstr = ''; if pr, pstr = ', pruning'; end
    cases(end+1) = mk(['c_default_' tag], 'c', ord, pr, sprintf('order=%d%s, irf=30, nograph, nomoments, nofunctions', ord, pstr), false, false); %#ok<AGROW>
end
% D: options that change numbers
cases(end+1) = mk('d_o1_ar8', 'd', 1, false, 'order=1, ar=8, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_hp', 'd', 1, false, 'order=1, hp_filter=1600, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_bp', 'd', 1, false, 'order=1, bandpass_filter, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_cr', 'd', 1, false, 'order=1, dr=cycle_reduction, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_lr', 'd', 1, false, 'order=1, dr=logarithmic_reduction, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_aim', 'd', 1, false, 'order=1, dr=aim, irf=0, nograph', false, false);
cases(end+1) = mk('d_o2_kord', 'd', 2, false, 'order=2, k_order_solver, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_sd', 'd', 1, false, 'order=1, spectral_density, filtered_theoretical_moments_grid=64, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_nomoments', 'd', 1, false, 'order=1, nomoments, irf=0, nograph', false, false);
cases(end+1) = mk('d_o1_nodecomp_nocorr', 'd', 1, false, 'order=1, nodecomposition, nocorr, irf=0, nograph', false, false);
cases(end+1) = mk('d_b2_o1_hp', 'd', 1, false, 'order=1, periods=100, drop=30, hp_filter=1600, irf=0, nograph', false, false);
cases(end+1) = mk('d_b2_o1_ohp', 'd', 1, false, 'order=1, periods=100, drop=30, one_sided_hp_filter=1600, irf=0, nograph', false, false);
cases(end+1) = mk('d_b2_o1_bp', 'd', 1, false, 'order=1, periods=100, drop=30, bandpass_filter, irf=0, nograph', false, false);
cases(end+1) = mk('d_b2_o2p_hp', 'd', 2, true, 'order=2, pruning, periods=100, drop=30, hp_filter=1600, irf=0, nograph', false, false);
end

function c = mk(name, kind, order, pruning, opts, record_draws, keep_log)
c = struct('name', name, 'kind', kind, 'order', order, 'pruning', pruning, 'opts', opts, ...
           'record_draws', record_draws, 'keep_log', keep_log);
end
