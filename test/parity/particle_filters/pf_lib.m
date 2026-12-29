function varargout = pf_lib(fn, varargin)
% What make_fixtures.m, make_noise.m, make_commands.m and make_behaviour.m share. No expected value is typed in here.
switch fn
    case 'setup', varargout{1} = setup();
    case 'cases', varargout{1} = read_cases(varargin{:});
    case 'arguments', varargout{1} = arguments_of(varargin{:});
    case 'write', write_mod(varargin{:});
    case 'points', varargout{1} = points(varargin{:});
    case 'evaluate', [varargout{1:nargout}] = evaluate(varargin{:});
    otherwise, error('pf_lib: unknown function %s', fn);
end
end

function stock = setup()
% the stock files of Dynare; non_linear_dsge_likelihood.m under the name nonlinear_stock, and in its place a function that keeps the arguments
global PF
stock = use_stock_dynare72();
src = fileread(fullfile(fileparts(which('dynare')), 'estimation', 'non_linear_dsge_likelihood.m'));
head = '= non_linear_dsge_likelihood(xparam1,dataset_,dataset_info,options_,M_,estim_params_,bayestopt_,BoundsInfo,dr, endo_steady_state, exo_steady_state, exo_det_steady_state)';
k = strfind(src, head);
assert(~isempty(k) && startsWith(src, 'function '), 'pf_lib: the header of non_linear_dsge_likelihood.m is not the one expected');
src = [src(1:k(1)-1) strrep(head, 'non_linear_dsge_likelihood', 'nonlinear_stock') src(k(1)+numel(head):end)];
fid = fopen('nonlinear_stock.m', 'w'); fwrite(fid, src); fclose(fid);
copyfile('likelihood_recorder.m', 'non_linear_dsge_likelihood.m', 'f');
addpath(fullfile(pwd, 'recorder'));
clear functions
rehash
PF = struct('arguments', {{}}, 'active', false, 'record', false, 'trace', {{}});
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
    case 'nkm', s = 'datafile=''nkm_data.csv'', nobs=40';
    case 'nkm_missing', s = 'datafile=''nkm_missing.csv''';
    case 'small', s = 'datafile=''small_data.csv''';
    case 'sw', s = 'datafile=''usmodel_data.csv'', first_obs=71, nobs=20';
    case 'dsge', s = 'datafile=''dsge_data.csv'', nobs=30';
end
end

function write_mod(name, model, define, opt)
fid = fopen([name '.mod'], 'w');
if ~strcmp(define, '-'), fprintf(fid, '@#define %s\n', define); end
fprintf(fid, ['@#include "%s.inc"\nverbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\n' ...
              'estimation(%s, %s, plot_priors=0, nograph);\n'], strrep(model, '_missing', ''), opt, data_options(model));
fclose(fid);
end

function A = arguments_of(name, model, define, opt)
% runs the case as a .mod file; the arguments of the first evaluation of the likelihood
global PF
fx('clear');
PF.arguments = {}; PF.active = false; PF.record = false;
write_mod(name, model, define, [opt ', mode_compute=0, mh_replic=0, cova_compute=0']);
assignin('base', 'PF_NAME', name);
try
    evalin('base', 'dynare(PF_NAME, ''noclearall'', ''nointeractive'')');
catch ME
    fprintf('CASE %s stops: %s\n', name, ME.message);
end
A = PF.arguments;
assert(~isempty(A), 'no evaluation in the case %s', name);
end

function X = points(A)
% the initial values, and a second point with each value up to 0.5% smaller
x = A{1}(:);
X = [x, x.*(1 - 0.005*(1:numel(x))'/numel(x))];
end

function [fval, info, lik, draws, simulated, rf, message] = evaluate(A, x, seed)
% the likelihood at x with the arguments A, Dynare's filter and recorded (rounded) random numbers; the global generator starts from the seed
% (the simulation of nonlinear_filter_initialization = 2; the filters set theirs)
global PF
A{1} = x;
PF.algorithm = A{4}.particle.algorithm;
A{4}.particle.algorithm = 'filter_recorder';
PF.draws = zeros(0, 1); PF.simulated = 0; PF.lik = []; PF.reduced_form = [];
message = '';
RandStream.setGlobalStream(RandStream('mt19937ar', 'Seed', seed));
PF.active = true;
c = onCleanup(@stop_recording);
try
    [fval, info] = nonlinear_stock(A{:});
    info = [info(1) info(end)];
    if info(1) == 0, info = [0 0]; end
catch ME
    fval = NaN; info = [-1 0];
    message = sprintf('%s (%s, line %d)', ME.message, ME.stack(1).name, ME.stack(1).line);
end
lik = PF.lik; draws = PF.draws; simulated = PF.simulated; rf = PF.reduced_form;
end

function stop_recording()
global PF
PF.active = false;
end
