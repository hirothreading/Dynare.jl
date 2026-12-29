function varargout = online_lib(fn, varargin)
% What make_fixtures.m, make_noise.m and make_behaviour.m share. No expected value is typed in here.
switch fn
    case 'record', record();
    case 'cases', varargout{1} = read_cases(varargin{:});
    case 'write', write_mod(varargin{:});
    case 'run', varargout{1} = run_case(varargin{:});
    otherwise, error('online_lib: unknown function %s', fn);
end
end

function record()
% a copy of Dynare's online_auxiliary_filter.m in the current folder, with calls of online_recorder.m
global PF
src = fileread(fullfile(fileparts(which('dynare')), 'estimation', 'online', 'online_auxiliary_filter.m'));
% online_seeded.m: Dynare's file with the seed of the global ON_SEED, which only gives its results to the recorder (make_fixtures.m, seeds.csv)
finish = 'online_recorder(''end'', mean_xparam, median_xparam, std_xparam, lb95_xparam, ub95_xparam, param); %s';
seeded = insert(src, 'function online_auxiliary_filter(', 'function online_seeded(');
seeded = insert(seeded, 'set_dynare_seed_local_options([],false,''default'');', 'global ON_SEED, set_dynare_seed_local_options([],false,ON_SEED);');
seeded = insert(seeded, '%% Plot parameters trajectory', finish);
fid = fopen('online_seeded.m', 'w'); fwrite(fid, seeded); fclose(fid);
src = insert(src, 'set_dynare_seed_local_options([],false,''default'');', '%s online_recorder(''start'', {xparam1, dataset_, options_, M_, estim_params_, bayestopt_, oo_});');
src = insert(src, 'candidate = Prior.draw();', 'candidate = online_recorder(''prior'', Prior);');
src = insert(src, 'counter=counter+1;', '%s online_recorder(''try'', t, i, counter);');
src = insert(src, 'w_stage1 = weights(indx)./tau_tilde(indx);', '%s online_recorder(''stage1'', t, tau_tilde, indx);');
src = insert(src, 'save(sprintf(''%s%sparameters_particles-%u.mat'', SimulationFolder, filesep(), t), ''xparam'');', ...
             'online_recorder(''period'', t, xparam, StateVectors, weights, variance_update); %s');
src = insert(src, '%% Plot parameters trajectory', finish);
fid = fopen('online_auxiliary_filter.m', 'w'); fwrite(fid, src); fclose(fid);
addpath(fullfile(pwd, 'recorder'));
clear functions
rehash
PF = struct('active', false, 'draws', []);
end

function src = insert(src, anchor, new)
assert(numel(strfind(src, anchor)) == 1, 'online_lib: anchor not found once: %s', anchor);
src = strrep(src, anchor, strrep(new, '%s', anchor));
end

function c = read_cases(file)
c = {};
for l = splitlines(fileread(file))'
    s = strtrim(l{1});
    if isempty(s) || s(1) == '#', continue, end
    c(end+1, :) = strtrim(strsplit(s, '|')); %#ok<AGROW>
end
end

function s = data_options(model)
switch model
    case {'nkm_online', 'nkm'}, s = 'datafile=''nkm_data.csv'', nobs=8';
    case 'nkm_missing', s = 'datafile=''nkm_missing.csv''';
    case 'small', s = 'datafile=''small_data.csv''';
    case 'sw_online', s = 'datafile=''usmodel_data.csv'', first_obs=71, nobs=8';
    case {'dsge_online', 'liu_west'}, s = 'datafile=''dsge_data.csv'', nobs=50';
end
end

function write_mod(name, model, define, sampler, opt)
fid = fopen([name '.mod'], 'w');
if ~strcmp(define, '-'), fprintf(fid, '@#define %s\n', define); end
method = 'posterior_sampling_method=''online''';
if ~strcmp(sampler, '-'), method = [method ', posterior_sampler_options=(' sampler ')']; end
fprintf(fid, '@#include "%s.inc"\nestimation(%s, %s, %s, plot_priors=0, nograph, nodisplay, graph_format=none);\n', strrep(model, '_missing', ''), method, opt, data_options(model));
fclose(fid);
end

function r = run_case(name, varargin)
% runs a case as a .mod file; what the recorder kept, Dynare's results, and its error if it stops after the filter (in the graph of the parameters: see README.md)
global ON oo_ bayestopt_
fx('clear');
write_mod(name, varargin{:});
assignin('base', 'ON_NAME', name);
message = '';
try
    evalin('base', 'dynare(ON_NAME, ''noclearall'', ''nointeractive'')');
catch ME
    message = sprintf('%s (%s, line %d)', strrep(ME.message, newline, ' '), ME.stack(1).name, ME.stack(1).line);
    k = find(strcmp({ME.stack.name}, 'online_auxiliary_filter'), 1);
    assert(~isempty(k) && isfield(ON, 'param'), 'the case %s stops before the end of the filter: %s', name, message);
end
r = ON;
r.names = bayestopt_.name(:);
r.oo_ = oo_;
r.message = message;
end
