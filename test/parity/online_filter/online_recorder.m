function varargout = online_recorder(what, varargin)
% Called by the copy of online_auxiliary_filter.m that online_lib.m writes (Dynare's file with these calls added at five places). Keeps in the global ON what the filter draws and
% computes; the numbers of rand and randn are recorded by ../particle_filters/recorder (global PF), rounded to six decimals, while the filter runs.
global PF ON
switch what
    case 'start'
        PF.draws = zeros(0, 1); PF.active = true;
        ON = struct('prior', [], 'tries', [], 'indx', [], 'tau', [], 'xparam', [], 'states', [], 'weights', [], 'updates', [], 'arguments', {varargin{1}});
    case 'prior'   % a draw from the prior, kept as it is (its own random numbers are not)
        PF.active = false;
        varargout{1} = varargin{1}.draw();
        PF.active = true;
        ON.prior(:, end+1) = varargout{1};
    case 'try'
        [t, i, counter] = varargin{:};
        ON.tries(i, t) = counter;
    case 'stage1'
        [t, tau, indx] = varargin{:};
        ON.tau(:, t) = tau; ON.indx(:, t) = indx;
    case 'period'
        [t, xparam, states, weights, updates] = varargin{:};
        ON.xparam(:, :, t) = xparam; ON.states(:, :, t) = states; ON.weights(:, t) = weights; ON.updates(t) = updates;
    case 'end'
        PF.active = false;
        ON.draws = PF.draws;
        [ON.mean, ON.median, ON.std, ON.lb95, ON.ub95, ON.param] = varargin{:};
end
end
