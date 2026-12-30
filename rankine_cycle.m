function c = rankine_cycle(spec)
%RANKINE_CYCLE  Regenerative Rankine cycle with any number of feedwater heaters.
%
%   spec = rankine_cycle()     default plant: 160 bar / 540 degC, 0.10 bar condenser
%   c = rankine_cycle(spec)    solve the cycle
%
%   spec.p_boiler   boiler / turbine-inlet pressure [bar]
%   spec.T_boiler   turbine-inlet temperature [degC]
%   spec.p_cond     condenser pressure [bar]
%   spec.eta_t      turbine isentropic efficiency (applied along one
%                   expansion line from the inlet to each extraction)
%   spec.eta_p      pump isentropic efficiency
%   spec.p_heaters  extraction pressures [bar], one per heater (any order)
%   spec.open_idx   which heater (counted from the LOWEST pressure) is the
%                   open / deaerating heater; 0 = all closed. Default 0.
%
%   Heater model (standard textbook assumptions):
%     - closed heaters: feedwater leaves at the saturation temperature of
%       the bled steam (terminal temperature difference 0); the drain
%       leaves as saturated liquid and is throttled to the next lower
%       heater (cascaded backwards); drains below the open heater, or all
%       drains if there is none, end in the condenser
%     - open heater: streams mix and leave as saturated liquid
%     - pump 1 lifts condensate to the open-heater pressure (or straight
%       to boiler pressure if there is no open heater); pump 2 lifts the
%       open-heater outlet to boiler pressure
%
%   With these assumptions every enthalpy is fixed by the pressures alone,
%   so the heater energy balances are LINEAR in the extraction fractions
%   y (per kg of steam entering the turbine) and are solved directly with
%   one backslash - no iterative nonlinear solver is needed.
%
%   c.eta (thermal efficiency), c.w_net, c.w_turbine, c.w_pump, c.q_in,
%   c.q_out [kJ/kg], c.y (extraction fractions, low -> high pressure),
%   c.m_cond (flow through the condenser), c.closure (q_in - q_out - w_net,
%   should be ~0), c.T_heaters (saturation temperatures), c.states (for
%   plotting).
%
%   Needs XSteam.m (steam properties, IAPWS-IF97) by Magnus Holmgren:
%   https://www.mathworks.com/matlabcentral/fileexchange/9817

    if nargin == 0
        if exist('XSteam', 'file') ~= 2
            error('rankine:XSteam', ['XSteam.m not found. Download it from ' ...
                  'https://www.mathworks.com/matlabcentral/fileexchange/9817 ' ...
                  'and put it in this folder.']);
        end
        c = struct('p_boiler', 160, 'T_boiler', 540, 'p_cond', 0.10, ...
                   'eta_t', 0.88, 'eta_p', 0.85, 'p_heaters', [], 'open_idx', 0);
        return
    end
    if ~isfield(spec, 'open_idx'), spec.open_idx = 0; end
    ph = sort(spec.p_heaters(:).');
    n = numel(ph);
    o = spec.open_idx;
    pb = spec.p_boiler; pc = spec.p_cond; et = spec.eta_t; ep = spec.eta_p;
    if any(ph <= pc) || any(ph >= pb)
        error('rankine_cycle:pressures', 'Heater pressures must lie between condenser and boiler pressure.');
    end
    if o < 0 || o > n
        error('rankine_cycle:open_idx', 'open_idx must be between 0 and the number of heaters.');
    end

    % ---- turbine expansion line ------------------------------------------
    h_in = XSteam('h_pT', pb, spec.T_boiler);
    s_in = XSteam('s_pT', pb, spec.T_boiler);
    expand = @(p) h_in - et * (h_in - XSteam('h_ps', p, s_in));
    h_ext = arrayfun(expand, ph);                     % bled steam to each heater
    h_exh = expand(pc);

    % ---- liquid side --------------------------------------------------------
    hf_c = XSteam('hL_p', pc);  vf_c = XSteam('vL_p', pc);
    h_d = arrayfun(@(p) XSteam('hL_p', p), ph);       % saturated drains
    T_sat = arrayfun(@(p) XSteam('Tsat_p', p), ph);
    if o > 0, p_low = ph(o); else, p_low = pb; end   % feedwater pressure below the open heater
    w_p1 = vf_c * (p_low - pc) * 100 / ep;            % kJ/kg (bar*m^3/kg = 100 kJ/kg)
    w_p2 = 0;
    if o > 0
        vf_o = XSteam('vL_p', ph(o));
        w_p2 = vf_o * (pb - ph(o)) * 100 / ep;
    end
    % feedwater pressure on the tube side of each heater
    p_fw = pb * ones(1, n);
    if o > 0, p_fw(1:o-1) = p_low; end
    % outlet enthalpy of each heater
    h_out = zeros(1, n);
    for j = 1:n
        if j == o
            h_out(j) = h_d(j);                        % open heater: saturated liquid
        else
            h_out(j) = XSteam('h_pT', p_fw(j), T_sat(j));   % compressed liquid at T_sat
        end
    end
    % inlet enthalpy of each heater (outlet of the previous stage)
    h_inlet = zeros(1, n);
    for j = 1:n
        if j == 1
            h_inlet(j) = hf_c + w_p1;
        elseif j == o + 1 && o > 0
            h_inlet(j) = h_d(o) + w_p2;               % after pump 2
        else
            h_inlet(j) = h_out(j - 1);
        end
    end

    % ---- linear energy balances  A * y = b ----------------------------------
    A = zeros(n); b = zeros(n, 1);
    for j = 1:n
        dh = h_out(j) - h_inlet(j);
        if j == o
            A(j, j) = h_ext(j) - h_inlet(j);
            A(j, j+1:n) = h_d(min(j + 1, n)) - h_inlet(j);
            b(j) = dh;
        else
            A(j, j) = h_ext(j) - h_d(j);
            % drains cascading into heater j (from closed heaters above it,
            % stopping at the open heater)
            if o > 0 && j < o, upper = o - 1; else, upper = n; end
            if j < upper
                A(j, j+1:upper) = A(j, j+1:upper) + (h_d(j + 1) - h_d(j));
            end
            b(j) = dh;
            % below the open heater the feedwater flow is 1 - sum(y(o:n))
            if o > 0 && j < o
                A(j, o:n) = A(j, o:n) + dh;
            end
        end
    end
    y = (A \ b).';

    % ---- work, heat, efficiency ----------------------------------------------
    p_line = [pb, fliplr(ph), pc];
    h_line = [h_in, fliplr(h_ext), h_exh];
    flow = 1 - [0, cumsum(fliplr(y))];               % flow in each turbine section
    w_t = sum(flow .* (h_line(1:end-1) - h_line(2:end)));
    if o > 0
        m_low = 1 - sum(y(o:n));
    else
        m_low = 1;
    end
    w_p = m_low * w_p1 + w_p2;
    if n > 0, h_boiler_in = h_out(n); else, h_boiler_in = hf_c + w_p1; end
    if n > 0 && n == o, h_boiler_in = h_d(n) + w_p2; end
    q_in = h_in - h_boiler_in;
    % condenser: turbine exhaust plus any drains cascading to it
    if o > 0, to_cond = 1:o-1; else, to_cond = 1:n; end
    d_cond = sum(y(to_cond));
    m_cond = (1 - sum(y)) + d_cond;
    if d_cond > 0, h_drain_cond = h_d(1); else, h_drain_cond = 0; end
    q_out = (1 - sum(y)) * h_exh + d_cond * h_drain_cond - m_cond * hf_c;

    c.eta = (w_t - w_p) / q_in;
    c.w_net = w_t - w_p; c.w_turbine = w_t; c.w_pump = w_p;
    c.q_in = q_in; c.q_out = q_out;
    c.closure = q_in - q_out - c.w_net;
    c.y = y; c.m_cond = m_cond;
    c.p_heaters = ph; c.T_heaters = T_sat; c.open_idx = o;
    c.states = struct('p_line', p_line, 'h_line', h_line, 's_in', s_in, ...
                      'h_out', h_out, 'h_inlet', h_inlet, 'p_fw', p_fw, ...
                      'h_boiler_in', h_boiler_in, 'hf_c', hf_c, 'w_p1', w_p1, 'w_p2', w_p2);
end
