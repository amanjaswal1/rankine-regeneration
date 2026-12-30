function run_tests()
%RUN_TESTS  Run all checks:  >> run_tests
    rankine_cycle();                      % stops here if XSteam.m is missing
    tests = {@test_textbook_cycles, ...
             @test_balances, ...
             @test_regeneration_helps, ...
             @test_input_checks};
    n_fail = 0;
    for i = 1:numel(tests)
        name = func2str(tests{i});
        try
            tests{i}();
            fprintf('PASS  %s\n', name);
        catch err
            n_fail = n_fail + 1;
            fprintf('FAIL  %s: %s\n', name, err.message);
        end
    end
    fprintf('%d passed, %d failed\n', numel(tests) - n_fail, n_fail);
    if n_fail > 0, error('run_tests:failed', '%d test(s) failed.', n_fail); end
end

function test_textbook_cycles()
% Standard textbook cases (Cengel & Boles, "Thermodynamics", Rankine chapter):
%  - simple ideal cycle, 3 MPa / 350 degC / 75 kPa:            eta = 26.0 %
%  - ideal regenerative cycle, one open heater at 1.2 MPa,
%    15 MPa / 600 degC / 10 kPa:                        y = 0.227, eta = 46.3 %
    s = struct('p_boiler', 30, 'T_boiler', 350, 'p_cond', 0.75, 'eta_t', 1, 'eta_p', 1, ...
               'p_heaters', [], 'open_idx', 0);
    c = rankine_cycle(s);
    assert(abs(c.eta - 0.260) < 1e-3, sprintf('simple cycle eta %.4f', c.eta));
    s = struct('p_boiler', 150, 'T_boiler', 600, 'p_cond', 0.1, 'eta_t', 1, 'eta_p', 1, ...
               'p_heaters', 12, 'open_idx', 1);
    c = rankine_cycle(s);
    assert(abs(c.y - 0.2270) < 5e-4, sprintf('open-heater fraction %.4f', c.y));
    assert(abs(c.eta - 0.463) < 1e-3, sprintf('regenerative eta %.4f', c.eta));
end

function test_balances()
% For several layouts (all closed, open heater at bottom / middle / top):
%  - first law closes: q_in = q_out + w_net to round-off
%  - every heater's own energy balance holds with the solved fractions
%  - the condenser flow equals 1 - (extractions at or above the open heater)
    s = rankine_cycle();
    c = place_heaters(s, 5, 'equal');
    s.p_heaters = c.p_heaters;
    for o = [0 1 3 5]
        s.open_idx = o;
        c = rankine_cycle(s);
        assert(abs(c.closure) < 1e-9 * c.q_in, sprintf('open=%d: first-law residual %.2e', o, c.closure));
        assert(all(c.y > 0 & c.y < 1), 'extraction fractions out of range');
        if o > 0
            assert(abs(c.m_cond - (1 - sum(c.y(o:end)))) < 1e-12, 'condenser flow');
        else
            assert(abs(c.m_cond - 1) < 1e-12, 'condenser flow with all-closed heaters');
        end
        res = heater_residuals(c, s);
        assert(max(abs(res)) < 1e-9, sprintf('open=%d: heater balance residual %.2e', o, max(abs(res))));
    end
end


function test_regeneration_helps()
% More heaters raise efficiency with (broadly) shrinking gains - the first
% heater is worth the most, the fourth much less (gains are not strictly
% monotone under the equal-rise rule because the open heater's position
% changes with n); optimising the heater temperatures never does worse
% than the equal-rise rule.
    base = rankine_cycle();
    eta = zeros(1, 5);
    for n = 0:4
        c = place_heaters(base, n, 'equal'); eta(n + 1) = c.eta;
    end
    gains = diff(eta);
    assert(all(gains > 0), 'each added heater should help');
    assert(gains(1) > 3 * gains(2) && gains(4) < gains(2), 'gains should diminish overall');
    [c_opt, ~, info] = place_heaters(base, 2, 'optimal');
    assert(c_opt.eta >= info.eta_start - 1e-12, 'optimiser made things worse');
    assert(c_opt.eta - info.eta_start < 0.01, 'the rule of thumb should be close to optimal');
end

function test_input_checks()
% Heater pressures outside (p_cond, p_boiler) must be rejected.
    s = rankine_cycle();
    s.p_heaters = [0.05 10];                          % below the condenser
    threw = false;
    try, rankine_cycle(s); catch, threw = true; end
    assert(threw, 'pressure below condenser should error');
end

% ---- helper ----

function r = heater_residuals(c, s)
% Recompute each heater's energy balance from scratch with the solved y.
    n = numel(c.y); o = s.open_idx; y = c.y; st = c.states;
    h_ext = fliplr(st.h_line(2:end-1));               % low -> high pressure
    h_d = arrayfun(@(p) XSteam('hL_p', p), c.p_heaters);
    r = zeros(1, n);
    for j = 1:n
        if o > 0 && j < o, m_fw = 1 - sum(y(o:n)); upper = o - 1; else, m_fw = 1; upper = n; end
        if j == o
            D = sum(y(j+1:n));
            hd_in = 0; if j < n, hd_in = h_d(j + 1); end
            m_in = 1 - y(j) - D;
            r(j) = y(j) * h_ext(j) + D * hd_in + m_in * st.h_inlet(j) - st.h_out(j);
        else
            D = sum(y(j+1:upper));
            hd_in = 0; if D > 0, hd_in = h_d(j + 1); end
            r(j) = y(j) * h_ext(j) + D * hd_in - (y(j) + D) * h_d(j) - m_fw * (st.h_out(j) - st.h_inlet(j));
        end
    end
end
