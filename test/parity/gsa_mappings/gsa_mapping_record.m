function varargout = gsa_mapping_record(what, varargin)
% Keeps what the copies of Dynare's files made by make_fixtures.m pass on. No expected value is typed in.
global GSA_OUT %#ok<GVMIS>
switch what
    case 'permutation'
        GSA_OUT.inputs(end+1, :) = {'permutation', varargin{1}(:)'}; varargout{1} = varargin{1};
    case 'filter'      % name, p-values, statistics, selected, correlated pairs of each group, the two groups
        GSA_OUT.filters(end+1, :) = varargin;
    case 'extreme'     % name, p-values, selected parameters of redform_mcf
        GSA_OUT.extreme(end+1, :) = varargin;
    case 'fit'         % ixx, PP, PPV
        GSA_OUT.fit = varargin;
end
end
