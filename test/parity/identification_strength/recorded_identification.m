function recorded_identification(corrected)
% Puts copies of files of Dynare 7.2 into the current folder (../_common/use_replaced_dynare72.m), changed by the exact text replacements below:
% always so that they pass to ident_record.m what Dynare doesn't save (the simulated sample, the random numbers, the draws from the prior, the results of the
% sample for the spectrum and the minimal system, the data of the figures); with corrected = true also with the corrections of the faults listed in README.md.
% Hand-written; no expected value is typed in here.
an = {'dataset_ = dseries(oo_.endo_simul(options_.varobs_id,100+1:end)'',dates(''1Q1''), options_.varobs); %get information on moments', ...
      'dataset_ = dseries(oo_.endo_simul(options_.varobs_id,100+1:end)'',dates(''1Q1''), options_.varobs); ident_record(''data'', dataset_.data);';
      ['            catch' newline '                %Asymptotic'], ['            catch recorded_error' newline '                ident_record(''fallback'', recorded_error); %Asymptotic'];
      'id = find(diag(DD)>tol_deriv);', 'id = find(diag(DD)>tol_deriv); ident_record(''eigenvalues'', diag(DD), tol_deriv);'};
ru = {'params = Prior.draw()''; %column vector is expected', 'params = ident_record(''prior'', Prior.draw())'';';
      'params = Prior.draw(); % new random draw from prior', 'params = ident_record(''prior'', Prior.draw());';
      '    %print results to console but make sure advanced=0', '    ident_record(''sample'', IDE_SPECTRUM, IDE_MINIMAL);'};
di = {};
mo = {'for j=1:replic', 'ident_record(''record_normals'', true); for j=1:replic';
      'cmm = cov(mm'');', 'ident_record(''record_normals'', false); cmm = cov(mm'');'};
mc = {'indmcf=find(proba<pvalue_ks);', 'indmcf=find(proba<pvalue_ks); recorded = {amcf_name, proba, dproba};';
      'if ~isempty(indmcf) && ~options_.nograph', ['ident_record(''mcf'', recorded{:}, indmcf);' newline 'if ~isempty(indmcf) && ~options_.nograph']};
sa = {['if nodisplay' newline '    close(h);'], ['ident_record(''figure'', h, fname);' newline 'if nodisplay' newline '    close(h);']};
if corrected
    an = [an; {
        % one identified parameter: the reduced form keeps all its rows; a singular information matrix: inverse_form.m
        ['temp1 = ((AHess(ind1,ind1))\si_dREDUCEDFORM(:,ind1)'');' newline '                diag_chh = sum(si_dREDUCEDFORM(:,ind1)''.*temp1)'';'], ...
        'diag_chh = diag(inverse_form(AHess(ind1,ind1), si_dREDUCEDFORM(:,ind1), tol_rank));';
        'cmm = si_dMOMENTS(:,ind1)*((AHess(ind1,ind1))\si_dMOMENTS(:,ind1)'');', 'cmm = inverse_form(AHess(ind1,ind1), si_dMOMENTS(:,ind1), tol_rank);';
        'cdynamic = si_dDYNAMIC(:,ind1-stderrparam_nbr-corrparam_nbr)*((AHess(ind1,ind1))\si_dDYNAMIC(:,ind1-stderrparam_nbr-corrparam_nbr)'');', ...
        'cdynamic = inverse_form(AHess(ind1,ind1), si_dDYNAMIC(:,ind1-stderrparam_nbr-corrparam_nbr), tol_rank);';
        ['temp1 = ((MIM(ind1,ind1))\si_dREDUCEDFORM(:,ind1)'');' newline '                diag_chh = sum(si_dREDUCEDFORM(:,ind1)''.*temp1)'';'], ...
        'diag_chh = diag(inverse_form(MIM(ind1,ind1), si_dREDUCEDFORM(:,ind1), tol_rank));';
        'cdynamic = si_dDYNAMIC(:,ind1-stderrparam_nbr-corrparam_nbr)*((MIM(ind1,ind1))\si_dDYNAMIC(:,ind1-stderrparam_nbr-corrparam_nbr)'');', ...
        'cdynamic = inverse_form(MIM(ind1,ind1), si_dDYNAMIC(:,ind1-stderrparam_nbr-corrparam_nbr), tol_rank);';
        % the lags added at the point count for the draws too
        'persistent ind_dMOMENTS ind_dREDUCEDFORM ind_dDYNAMIC', 'persistent ind_dMOMENTS ind_dREDUCEDFORM ind_dDYNAMIC nlags_point';
        'nlags               = options_ident.ar;', ...
        'if init, nlags_point = options_ident.ar; end, options_ident.ar = nlags_point; options_.ar = nlags_point; nlags = options_ident.ar;';
        '                nlags = nlags + 1;', '                nlags = nlags + 1; nlags_point = nlags;';
        % without normalize_jacobians the draws have no indices of the rows of these two
        '            norm_dMINIMAL = 1;', '            norm_dMINIMAL = 1; ind_dMINIMAL = (find(max(abs(dMINIMAL''),[],1) > tol_deriv));';
        '            norm_dSPECTRUM = 1;', '            norm_dSPECTRUM = 1; ind_dSPECTRUM = (find(max(abs(dSPECTRUM''),[],1) > tol_deriv));';
        % a row that is zero at a draw (the rows are those of the point) stays zero, where 0/0 stops checks.m
        'norm_dDYNAMIC = max(abs(si_dDYNAMIC),[],2);', 'norm_dDYNAMIC = max(abs(si_dDYNAMIC),[],2); norm_dDYNAMIC(norm_dDYNAMIC == 0) = 1;';
        'norm_dREDUCEDFORM = max(abs(si_dREDUCEDFORM),[],2);', 'norm_dREDUCEDFORM = max(abs(si_dREDUCEDFORM),[],2); norm_dREDUCEDFORM(norm_dREDUCEDFORM == 0) = 1;';
        'norm_dMOMENTS = max(abs(si_dMOMENTS),[],2);', 'norm_dMOMENTS = max(abs(si_dMOMENTS),[],2); norm_dMOMENTS(norm_dMOMENTS == 0) = 1;';
        % the derivatives of the initial variance of the filter are taken as zero with lik_init > 2 (../analytic_derivation): simulated moments
        '                analytic_derivation              = options_.analytic_derivation;', ...
        '                if options_.lik_init > 2, error(''no asymptotic Hessian''); end, analytic_derivation              = options_.analytic_derivation;';
        % a matrix that is positive semi-definite but for the rounding errors: relative to its size (with a number in tol_rank its test is absolute, with
        % the default a comparison with the characters of 'robust')
        'if min(eig(AHess))<-tol_rank', 'if min(eig(AHess)) < -sqrt(eps)*norm(AHess)';
        % the error code of the likelihood of the simulated sample is not that of the solution of the model
        '[~, info, ~, ~, AHess] = dsge_likelihood(', '[~, info_likelihood, ~, ~, AHess] = dsge_likelihood('; 
        'AHess = -AHess; %take negative of Hessian', 'if info_likelihood(1), error(''no asymptotic Hessian''); end, AHess = -AHess;'}];
    ru = [ru; {
        % the criterion of the minimal system of draws whose minimal system has another size, or none; its Jacobians, which nothing uses, are not kept
        'if ~options_MC.no_identification_minimal && ~isempty(fieldnames(ide_minimal)) && ide_minimal.minimal_state_space==1', 'if ~options_MC.no_identification_minimal';
        'STO_dMINIMAL             = zeros([size(ide_minimal.dMINIMAL, 1), size(ide_minimal.dMINIMAL, 2), MAX_RUNS_BEFORE_SAVE_TO_FILE]);', ...
        'STO_dMINIMAL             = zeros([2, 2, MAX_RUNS_BEFORE_SAVE_TO_FILE]);';
        'IDE_MINIMAL.ind_dMINIMAL = ide_minimal.ind_dMINIMAL;', '';
        'STO_dMINIMAL(:,:,run_index)                  = ide_minimal.dMINIMAL;', '';
        % without the reduced form
        'size(ide_reducedform.si_dREDUCEDFORM,1)*totparam_nbr', 'size(ide_dynamic.si_dDYNAMIC,1)*totparam_nbr';
        % the draws have the checks of checks.m only
        'options_MC.advanced = 0;    %do not run advanced checking in a Monte Carlo analysis', 'options_MC.advanced = 0; options_MC.checks_via_subsets = 0;';
        % a criterion that is left out at the point (too few moments, a unit root in the spectrum) is left out for the draws, which use the rows of the point
        'options_ident.checks_via_subsets = 0; %', ['options_ident.checks_via_subsets = 0; ' ...
            'if error_indicator_point.identification_moments, options_MC.no_identification_moments = 1; options_ident.no_identification_moments = 1; end, ' ...
            'if error_indicator_point.identification_spectrum, options_MC.no_identification_spectrum = 1; options_ident.no_identification_spectrum = 1; end %'];
        % the sample in several files: the norms of the files before are kept
        'si_dDYNAMICnorm=NaN(max(', 'if ifile_index == 1, si_dDYNAMICnorm = []; end, unused = NaN(max(';
        'si_dREDUCEDFORMnorm=NaN(max(', 'if ifile_index == 1, si_dREDUCEDFORMnorm = []; end, unused = NaN(max(';
        'si_dMOMENTSnorm=NaN(max(', 'if ifile_index == 1, si_dMOMENTSnorm = []; end, unused = NaN(max(';
        % the uniform draws are between the bounds of prior_trunc, as the manual says
        'Prior = dprior(bayestopt_, options_.prior_trunc, true);', 'Prior = dprior(bayestopt_, options_.prior_trunc, true); Prior.p3 = Prior.lb; Prior.p4 = Prior.ub;'}];
    % the minimal system in the report of the sample
    di = {'&& isfield(ide_minimal,''dMINIMAL'')', '&& (SampleSize>1 || isfield(ide_minimal,''dMINIMAL''))'};
    % the simulated autocorrelations, not autocovariances, with useautocorr
    mo = [mo; {'dum=[dum; vec(oo_.autocorr{i}.*(sd*sd''))];', ...
          'if options_.options_ident.useautocorr, dum=[dum; vec(oo_.autocorr{i})]; else, dum=[dum; vec(oo_.autocorr{i}.*(sd*sd''))]; end'}];
    fixed_minimal();
else
    % (Prior.draw() has a loop that would not end)
    ru = [ru; {'Prior = dprior(bayestopt_, options_.prior_trunc, true);', ...
               'Prior = dprior(bayestopt_, options_.prior_trunc, true); if any(isinf(Prior.p4)), error(''ident_record: the loop of Prior.draw() never ends: it draws between bounds of which one is infinite''); end'}];
    use_replaced_dynare72('+identification/get_minimal_state_representation.m', {});
end
use_replaced_dynare72('stochastic_solver/simult.m', {'transpose(randn(nxs,options_.periods))', 'transpose(ident_record(''normals'',nxs,options_.periods))'});
use_replaced_dynare72('+identification/analysis.m', an);
use_replaced_dynare72('+identification/run.m', ru);
use_replaced_dynare72('+identification/display.m', di);
use_replaced_dynare72('+identification/simulated_moment_uncertainty.m', mo);
use_replaced_dynare72('+gsa/monte_carlo_filtering_analysis.m', mc);
use_replaced_dynare72('./dyn_saveas.m', sa);
end
