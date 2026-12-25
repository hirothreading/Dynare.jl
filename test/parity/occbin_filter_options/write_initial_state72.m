function write_initial_state72(fid, variant, R, M_, what, stored)
% Writes what record_initial_state72.m recorded, ragged rows 'variant,draw,object,name,values' (%.17g). Hand-written; no
% expected value is typed in here. what: a cell of 'initial' (V0, a0, U, S, z, x0, tries, error; nothing where the draw has no
% random initial state) and 'results' (smoothed, shock, regimes; variables in levels; of the draws `stored`, by default all).
%   V0,<state>   the row of the variance of period 0 (columns: the states in the order of the rows); a0,<state>
%   U,<state>    the row of the singular vectors kept; S,, their singular values
%   z,<try>  x0,<state> (a value per try)  tries, error
%   regimes      for each period the number of regimes, the regimes and the periods where they start
if nargin < 6, stored = 1:numel(R.draw); end
for b = 1:numel(R.draw)
    d = R.draw{b};
    pre = sprintf('%s,%d,', variant, b);
    if any(strcmp(what, 'initial')) && ~isempty(d.V0)
        for i = 1:numel(d.states)
            fx('row', fid, [pre 'V0,' d.states{i}], d.V0(i, :));
            fx('row', fid, [pre 'a0,' d.states{i}], d.a0(i));
            fx('row', fid, [pre 'U,' d.states{i}], d.U(i, :));
            fx('row', fid, [pre 'x0,' d.states{i}], d.x0(i, :));
        end
        fx('row', fid, [pre 'S,'], d.S);
        for k = 1:size(d.z, 2), fx('row', fid, sprintf('%sz,%d', pre, k), d.z(:, k)); end
        fx('row', fid, [pre 'error,'], d.error);
    end
    if any(strcmp(what, 'results')) && ismember(b, stored)
        o = d.order;
        S = NaN(M_.endo_nbr, size(d.alphahat, 2));
        S(o, :) = d.alphahat(1:M_.endo_nbr, :) + repmat(d.ss(o), 1, size(S, 2));
        for i = 1:M_.endo_nbr, fx('row', fid, [pre 'smoothed,' M_.endo_names{i}], S(i, :)); end
        for i = 1:M_.exo_nbr, fx('row', fid, [pre 'shock,' M_.exo_names{i}], d.etahat(i, :)); end
        fx('row', fid, [pre 'regimes,'], flat(d.regimes));
    end
end
end

function v = flat(r)
v = [];
for t = 1:numel(r), v = [v, numel(r(t).regime), r(t).regime, r(t).regimestart]; end %#ok<AGROW>
end
