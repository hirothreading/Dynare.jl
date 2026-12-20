function varargout = fx(fn, varargin)
% Helpers for the fixture-writing scripts of the parity folders (CLAUDE.md §5). Hand-written; no expected value is
% typed in here. Calls: fx('header', fid, what, script): two '#' lines (what the file is; script, Dynare, MATLAB,
% computer, date); fx('row', fid, prefix, values): one line 'prefix,v1,v2,...' (values in %.17g, NaN as NaN);
% fx('clear'): clears the Dynare globals; fx('name', M_.endo_names...) not needed.
switch fn
    case 'header'
        [fid, what, script] = deal(varargin{:});
        fprintf(fid, '# %s\n', what);
        fprintf(fid, '# Written by %s; do not edit. Dynare %s, MATLAB %s, %s, %s\n', script, dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
    case 'row'
        [fid, prefix, v] = deal(varargin{:});
        v = v(:)';
        fprintf(fid, '%s', prefix);
        if ~isempty(v), fprintf(fid, ',%.17g', v); end
        fprintf(fid, '\n');
    case 'clear'
        evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info');
    otherwise
        error('fx: unknown function %s', fn);
end
end
