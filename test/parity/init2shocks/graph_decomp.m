function graph_decomp(z, shock_names_or_set, varargin)
% Recorder in the place of matlab/shock_decomposition/graph_decomp.m (Dynare 7.2) for make_fixtures.m: writes what
% plot_shock_decomposition.m passes to it (the values of the bars and of the line of each figure, the labels, the name of
% the figure and the parameter set) and draws nothing. Hand-written; no expected value is typed in here.
global I2S_FID I2S_RUN I2S_PLOT
parameter_set = shock_names_or_set;
[shock_names, endo_names, i_var, initial_date, ~, options_] = deal(varargin{:});
I2S_PLOT = I2S_PLOT + 1;
fprintf(I2S_FID, '%s,%d,figure,%s,%s,%s,%s\n', I2S_RUN, I2S_PLOT, strtrim(options_.plot_shock_decomp.fig_name), parameter_set, ...
        char(initial_date), strjoin(endo_names(i_var)', ' '));
labels = [shock_names(1:min(end, size(z, 2) - 2))' repmat({'(rest)'}, 1, size(z, 2) - 1 - min(numel(shock_names), size(z, 2) - 2)) {'Smoothed'}];
if strcmp(I2S_RUN, 'i2s_sw_first_plot'), return, end   % the figure of i2s_sw
for i = reshape(i_var, 1, [])
    for k = 1:size(z, 2), fx('row', I2S_FID, sprintf('%s,%d,value,%s,%s', I2S_RUN, I2S_PLOT, endo_names{i}, labels{k}), z(i, k, :)); end
end
end
