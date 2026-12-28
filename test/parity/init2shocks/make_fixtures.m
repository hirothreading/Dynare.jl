% Fixtures of the parity test of the init2shocks block and of the option init2shocks of plot_shock_decomposition
% (test/parity/init2shocks, README.md). Run it through run_matlab.sh. The commands are those of the .mod files; the values
% are those that MATLAB Dynare 7.2's plot_shock_decomposition.m passes to graph_decomp.m, recorded by the graph_decomp.m
% of this folder (which shadows Dynare's: nothing is drawn). No expected value is typed in here.
%
% Output (OUT_DIR): fixtures.csv, rows run,plot,figure,<name>,<parameter set>,<first date>,<variables> and
% run,plot,value,<variable>,<component>,v1,...,vT, run,0,initval,<variable>,<column>,v1,... (oo_.initval_decomposition),
% run,0,squeezed,<variables kept by squeeze_shock_decomposition>, run,0,error,<message>.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
assert(startsWith(which('graph_decomp'), pwd), 'the recorder does not shadow graph_decomp.m');
global I2S_FID I2S_RUN I2S_PLOT M_ oo_ options_ estim_params_ bayestopt_
runs = {'i2s_ls2003', 'i2s_sw', 'i2s_sw_sample', 'i2s_sw_icd', 'i2s_sw_short', 'i2s_sw_unknown', 'i2s_sw_squeezed_first', 'i2s_sw_first_plot'};
if ~isempty(getenv('ONLY')), runs = runs(ismember(runs, strsplit(getenv('ONLY'), ','))); end
I2S_FID = fopen(fullfile(getenv('OUT_DIR'), 'fixtures.csv'), 'w');
fx('header', I2S_FID, 'init2shocks: what plot_shock_decomposition.m plots. Rows run,plot,kind,... (make_fixtures.m has the kinds).', 'make_fixtures.m', stock_status);
for r = 1:numel(runs)
    I2S_RUN = runs{r}; I2S_PLOT = 0;
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    try
        dynare(I2S_RUN, 'noclearall');
    catch ME
        fprintf(I2S_FID, '%s,0,error,%s\n', I2S_RUN, strrep(strrep(ME.message, newline, ' '), ',', ';'));
        continue
    end
    if isfield(oo_.shock_decomposition_info, 'i_var'), kept = M_.endo_names(oo_.shock_decomposition_info.i_var); else, kept = {}; end
    fprintf(I2S_FID, '%s,0,squeezed,%s\n', I2S_RUN, strjoin(reshape(kept, 1, []), ' '));
    if isfield(oo_, 'initval_decomposition') && ~strcmp(I2S_RUN, 'i2s_sw_first_plot')
        % the variables of the blocks, for y (Smets and Wouters) or y_obs
        z = oo_.initval_decomposition; names = M_.endo_names; rows = names;
        if isfield(oo_.shock_decomposition_info, 'i_var'), rows = names(oo_.shock_decomposition_info.i_var); end
        f = fieldnames(M_.init2shocks); v = 'y'; if ~ismember('y', rows) || strcmp(I2S_RUN, 'i2s_ls2003'), v = 'y_obs'; end
        cols = unique(cellfun(@(c) c{1}, cat(1, M_.init2shocks.(f{1})), 'UniformOutput', false));
        for k = 1:numel(cols)
            fx('row', I2S_FID, sprintf('%s,0,initval,%s,%s', I2S_RUN, v, cols{k}), z(strcmp(rows, v), strcmp(names, cols{k}), :));
        end
    end
end
fclose(I2S_FID);
fprintf('make_fixtures: done\n');
