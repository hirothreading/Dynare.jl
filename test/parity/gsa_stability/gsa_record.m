function varargout = gsa_record(what, varargin)
% Keeps what the copies of Dynare's files made by make_fixtures.m pass on: MATLAB's random numbers and the results that Dynare doesn't save. No expected value is typed in.
%   p = gsa_record('permutation', p)   a permutation of the draws
%   z = gsa_record('normals', z)       normal numbers, rounded to six decimals (a short file; MATLAB goes on with the rounded numbers)
%   gsa_record('filter', name, p, d, i, c1, c2)   p-values, statistics, selected parameters and correlated pairs of gsa.monte_carlo_filtering_analysis
global GSA_OUT %#ok<GVMIS>
switch what
    case 'permutation'
        GSA_OUT.inputs(end+1, :) = {'permutation', varargin{1}(:)'};
        varargout{1} = varargin{1};
    case 'normals'
        z = round(1e6*varargin{1});
        GSA_OUT.inputs(end+1, :) = {'normals', z};
        varargout{1} = z/1e6;
    case 'filter'
        GSA_OUT.filters(end+1, :) = varargin;
end
end
