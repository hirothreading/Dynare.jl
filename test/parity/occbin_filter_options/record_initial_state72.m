function replacements = record_initial_state72()
% Text replacements for use_replaced_dynare72('estimation/prior_posterior_statistics_core.m', ...): the copy records, and
% changes nothing else, what Dynare 7.2 does with smoothed_state_uncertainty at each posterior draw (OccBin, piecewise Kalman
% smoother): the random initial state from which the draw's smoother runs again. Hand-written; no expected value is typed in
% here. Used by make_fixtures_mcmc_initial.m (this folder), ../occbin_nkm/make_mcmc_initial_fixtures.m and
% ../occbin_forecast_mcmc/make_fixtures_options.m, and read back with R = getappdata(0, 'RIS'), which the caller sets to
% struct('draw', {{}}) before the run. R.draw{b}, one per parameter draw:
%   deep               the parameters
%   states             the names of the state variables (dr.state_var)
%   a0, V0             the smoothed state in period 0 (deviations from the steady state) and its variance, from the first smoother
%   U, S               the singular vectors kept (singular values above kalman_tol) and their singular values
%   z                  the standard normal numbers of each try (a column each)
%   x0                 the initial state of each try (deviations; a column each)
%   error              the error flag of the smoother of each try (after the try's fallbacks)
%   alphahat, etahat (deviations, decision-rule order), ss, regimes: the results stored for the draw
%   order              dr.order_var
% The draws are alphahat01 = U*chol(S)'*randn(rank, 1) + a0 (S diagonal: U*sqrt(S)*z + a0).
g = 'R_=getappdata(0,''RIS''); '; s = ' setappdata(0,''RIS'',R_);'; nl = newline;
root = '                    StateVectorVarianceSquareRoot = chol(X(is,is))'';';
b1 = [repmat(' ', 1, 20) 'if not(isempty(is))' nl repmat(' ', 1, 24)];
b2 = ['% try another draw from smoother distribution' nl repmat(' ', 1, 32)];
draw = 'alphahat01 = U(:,is)*StateVectorVarianceSquareRoot*randn(state_variance_rank,1)+alphahat1;';
rdraw = ['z_=randn(state_variance_rank,1); alphahat01 = U(:,is)*StateVectorVarianceSquareRoot*z_+alphahat1; ' g 'R_.draw{end}.z(:,end+1)=z_; R_.draw{end}.x0(:,end+1)=alphahat01;' s];
deep = '    M_ = set_all_parameters(deep,estim_params_,M_);';
flag = '                        error_indicator = any(oo_.occbin.smoother.error_flag(1));';
sto = '            stock_innov(:,:,irun(2))  = etahat;';
replacements = {deep, [deep ' ' g 'R_.draw{end+1}=struct(''deep'',deep(:)'',''states'',{{}},''a0'',[],''V0'',[],''U'',[],''S'',[],''z'',[],''x0'',[],''error'',[]);' s]; ...
    root, [root ' ' g 'R_.draw{end}.states=M_.endo_names(oo_.dr.state_var); R_.draw{end}.a0=alphahat1; R_.draw{end}.V0=state_uncertainty1; R_.draw{end}.U=U(:,is); R_.draw{end}.S=diag(X(is,is));' s]; ...
    [b1 draw], [b1 rdraw]; [b2 draw], [b2 rdraw]; ...
    flag, [flag ' ' g 'R_.draw{end}.error(end+1)=oo_.occbin.smoother.error_flag(1);' s]; ...
    sto, [sto ' ' g 'R_.draw{end}.alphahat=alphahat; R_.draw{end}.etahat=etahat; R_.draw{end}.ss=SteadyState; R_.draw{end}.order=dr.order_var; ' ...
          'if options_.occbin.smoother.inversion_filter, R_.draw{end}.regimes=regime_history; else, R_.draw{end}.regimes=oo_.occbin.smoother.regime_history; end;' s]};
end
