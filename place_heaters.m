function [c, T, info] = place_heaters(base, n, how, T0)
%PLACE_HEATERS  Choose the extraction points for n feedwater heaters.
%
%   [c, T] = place_heaters(base, n, 'equal')        equal temperature rise per heater
%   [c, T] = place_heaters(base, n, 'optimal')      numerically best efficiency
%   [c, T] = place_heaters(base, n, 'optimal', T0)  same, from another starting point
%   [c, T] = place_heaters(base, n, 'given', T)     your own temperatures
%
%   base  plant data from RANKINE_CYCLE()
%   T     saturation temperature of the steam bled to each heater [degC]
%   c     solved cycle (c.eta is the efficiency)
%   The ceil(n/2)-th heater is the open deaerator, the rest are closed.
%
%   'optimal' runs FMINSEARCH (base MATLAB) on free variables x whose softmax
%   gives the steps between heaters, so the temperatures always stay in order
%   and inside (T_cond, T_boiler). x = 0 is exactly the equal-rise rule.

    Tc = XSteam('Tsat_p', base.p_cond);
    Tb = XSteam('Tsat_p', base.p_boiler);
    info = struct();
    switch lower(how)
        case 'equal'
            T = Tc + (1:n) * (Tb - Tc) / (n + 1);
        case 'given'
            T = sort(T0(:).');
        case 'optimal'
            x0 = zeros(1, n);
            if nargin > 3
                g = diff([Tc, sort(T0(:).'), Tb]);        % invert the softmax map
                x0 = log(g(1:n) / g(end));
            end
            obj = @(x) -solve_at(base, to_T(x, Tc, Tb)).eta;
            opts = optimset('TolX', 1e-7, 'TolFun', 1e-12, 'MaxFunEvals', 600 * n, ...
                            'MaxIter', 600 * n, 'Display', 'off');
            x = fminsearch(obj, x0, opts);
            T = to_T(x, Tc, Tb);
            info.eta_start = -obj(x0);
        otherwise
            error('place_heaters:how', 'Unknown option "%s".', how);
    end
    c = solve_at(base, T);
end

function c = solve_at(spec, T)
    spec.p_heaters = arrayfun(@(t) XSteam('psat_T', t), T);
    spec.open_idx = ceil(numel(T) / 2);
    c = rankine_cycle(spec);
end

function T = to_T(x, Tc, Tb)
    s = cumsum(exp([x, 0]) / sum(exp([x, 0])));
    T = Tc + (Tb - Tc) * s(1:end-1);
end
