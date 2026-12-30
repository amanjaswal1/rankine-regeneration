function make_figures()
%MAKE_FIGURES  Recreate every figure and number in README.md.
%   Plots are saved in figures/. No toolboxes. Takes a couple of minutes.
    close all;
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    base = rankine_cycle();
    Tc = XSteam('Tsat_p', base.p_cond); Tb = XSteam('Tsat_p', base.p_boiler);
    fprintf('\nBase design: %g bar / %g degC, condenser %g bar (T_sat %.1f degC), boiler T_sat %.1f degC, eta_t %.2f, eta_p %.2f\n', ...
            base.p_boiler, base.T_boiler, base.p_cond, Tc, Tb, base.eta_t, base.eta_p);

    %% Efficiency vs number of heaters: rule of thumb vs optimum ----------------
    n_list = 0:8;
    eta_eq = zeros(size(n_list)); eta_opt = eta_eq; T_opt_all = cell(size(n_list));
    for k = 1:numel(n_list)
        n = n_list(k);
        c = place_heaters(base, n, 'equal'); eta_eq(k) = c.eta;
        if n == 0
            eta_opt(k) = eta_eq(k); T_opt_all{k} = [];
        else
            [c, T_opt_all{k}] = place_heaters(base, n, 'optimal');
            eta_opt(k) = c.eta;
        end
    end
    fprintf('\nThermal efficiency [%%] vs number of heaters (one open deaerator, the rest closed):\n');
    fprintf('  n   equal-rise   optimised   gap [pp]   gain from last heater (optimised) [pp]\n');
    for k = 1:numel(n_list)
        g = NaN; if k > 1, g = 100 * (eta_opt(k) - eta_opt(k-1)); end
        fprintf('  %d   %8.3f    %8.3f    %6.3f     %6.3f\n', n_list(k), 100*eta_eq(k), 100*eta_opt(k), ...
                100*(eta_opt(k) - eta_eq(k)), g);
    end
    k5 = find(n_list == 5);
    fprintf('  5 heaters vs none: +%.2f pp (%.1f %% less fuel per MWh)\n', 100*(eta_opt(k5) - eta_opt(1)), ...
            100 * (1 - eta_opt(1) / eta_opt(k5)));

    % Multi-start check of the optimiser for n = 3
    rng(1);
    best = -Inf; worst = Inf;
    for r = 1:6
        T0 = sort(Tc + (Tb - Tc) * rand(1, 3));
        c = place_heaters(base, 3, 'optimal', T0);
        best = max(best, c.eta); worst = min(worst, c.eta);
    end
    fprintf('  optimiser multi-start check (n = 3, 6 random starts): eta %.4f%% .. %.4f%% (from equal-rise start: %.4f%%)\n', ...
            100*worst, 100*best, 100*eta_opt(n_list == 3));

    fig = figure('Visible', 'off', 'Color', 'w');
    subplot(1, 2, 1); hold on;
    plot(n_list, 100 * eta_eq, 's--', 'Color', palette('grey'), 'LineWidth', 1.5, 'MarkerFaceColor', palette('grey'));
    plot(n_list, 100 * eta_opt, 'o-', 'Color', palette('blue'), 'LineWidth', 1.8, 'MarkerFaceColor', palette('blue'));
    grid on; box on; xlim([-0.3 8.3]); set(gca, 'XTick', n_list);
    xlabel('number of feedwater heaters'); ylabel('thermal efficiency [%]');
    legend({'equal temperature rise (rule of thumb)', 'numerically optimised'}, 'Location', 'southoutside');
    ylim([36.5 44]);
    title('(a) Efficiency vs heaters (computed, not interpolated)');
    subplot(1, 2, 2); hold on;
    gain = 100 * diff(eta_opt);
    for k = 1:numel(gain)
        fill(k + [-0.35 0.35 0.35 -0.35], [0 0 gain(k) gain(k)], palette('blue'), 'EdgeColor', 'none');
        text(k, gain(k) + 0.08, sprintf('%.2f', gain(k)), 'HorizontalAlignment', 'center', 'FontSize', 9);
    end
    grid on; box on; xlim([0.3 8.7]); set(gca, 'XTick', 1:8);
    xlabel('heater added (n-th)'); ylabel('efficiency gain [percentage points]');
    title('(b) Diminishing returns');
    save_png(fig, fullfile(out_dir, 'fig1_efficiency_vs_heaters.png'), 1100, 560);

    %% The optimum is flat: two heaters, efficiency map ------------------------
    T1g = linspace(Tc + 5, Tb - 10, 40); T2g = linspace(Tc + 10, Tb - 5, 40);
    E = NaN(numel(T2g), numel(T1g));
    for i = 1:numel(T1g)
        for j = 1:numel(T2g)
            if T2g(j) > T1g(i) + 2
                c = place_heaters(base, 2, 'given', [T1g(i) T2g(j)]); E(j, i) = c.eta;
            end
        end
    end
    [~, T_eq2] = place_heaters(base, 2, 'equal');
    T_op2 = T_opt_all{n_list == 2};
    e_eq2 = eta_eq(n_list == 2); e_op2 = eta_opt(n_list == 2);
    fprintf('\nTwo heaters: equal-rise (%.1f, %.1f) degC -> %.3f %%; optimum (%.1f, %.1f) degC -> %.3f %%\n', ...
            T_eq2, 100*e_eq2, T_op2, 100*e_op2);
    within = E >= e_op2 - 0.001;
    fprintf('  share of the feasible (T1, T2) grid within 0.1 pp of the optimum: %.0f %%\n', ...
            100 * sum(within(:)) / sum(isfinite(E(:))));

    fig = figure('Visible', 'off', 'Color', 'w'); hold on;
    lv = 100 * e_op2 - [0.05 0.1 0.25 0.5 1 1.5 2 3 4];
    [C, hc] = contour(T1g, T2g, 100 * E - 100 * e_op2, sort(lv - 100 * e_op2), 'LineWidth', 1.4);
    cb = colorbar; ylabel(cb, 'efficiency minus optimum [percentage points]');
    plot(T_eq2(1), T_eq2(2), 's', 'MarkerSize', 10, 'MarkerFaceColor', palette('grey'), 'Color', 'k');
    plot(T_op2(1), T_op2(2), 'p', 'MarkerSize', 14, 'MarkerFaceColor', palette('orange'), 'Color', 'k');
    grid on; box on;
    xlabel('lower heater (open deaerator) T_{sat} [degC]'); ylabel('upper heater (closed) T_{sat} [degC]');
    legend({'contours: -0.05 ... -4 pp', sprintf('equal-rise rule: %.2f %%', 100*e_eq2), sprintf('optimum: %.2f %%', 100*e_op2)}, ...
           'Location', 'southeast');
    title(sprintf('Two heaters: the rule of thumb lands %.2f pp below the optimum', 100*(e_op2 - e_eq2)));
    save_png(fig, fullfile(out_dir, 'fig2_two_heater_map.png'), 900, 620);

    %% Five-heater design: T-s diagram and where the rule differs --------------
    T5 = T_opt_all{k5};
    c5 = place_heaters(base, 5, 'given', T5);
    [c5e, T5e] = place_heaters(base, 5, 'equal');
    fprintf('\nFive heaters (open deaerator = heater 3):\n');
    fprintf('  heater T_sat [degC]  equal-rise %s | optimised %s\n', mat2str(T5e, 4), mat2str(T5, 4));
    fprintf('  feedwater temperature rise per stage [K]: equal %s | optimised %s\n', ...
            mat2str(diff([Tc, T5e, Tb]), 3), mat2str(diff([Tc, T5, Tb]), 3));
    fprintf('  extraction pressures [bar] (optimised): %s\n', mat2str(c5.p_heaters, 3));
    fprintf('  extraction fractions y (optimised): %s, total %.3f\n', mat2str(c5.y, 3), sum(c5.y));
    fprintf('  w_net %.1f kJ/kg, q_in %.1f kJ/kg, eta %.3f %%, first-law residual %.1e kJ/kg\n', ...
            c5.w_net, c5.q_in, 100*c5.eta, c5.closure);

    fig = figure('Visible', 'off', 'Color', 'w');
    subplot(1, 2, 1); hold on;
    Td = linspace(0.01, 373.9, 400);
    sl = arrayfun(@(T) XSteam('sL_p', XSteam('psat_T', T)), Td);
    sv = arrayfun(@(T) XSteam('sV_p', XSteam('psat_T', T)), Td);
    hd = plot(sl, Td, 'k-', 'LineWidth', 1.5); plot(sv, Td, 'k-', 'LineWidth', 1.5);
    st = c5.states;
    % turbine expansion with extraction points
    s_line = arrayfun(@(p, h) XSteam('s_ph', p, h), st.p_line, st.h_line);
    T_line = arrayfun(@(p, h) XSteam('T_ph', p, h), st.p_line, st.h_line);
    ht = plot(s_line, T_line, 'o-', 'Color', palette('red'), 'LineWidth', 1.8, 'MarkerFaceColor', palette('red'));
    % feedwater heating path (heater outlets) and boiler
    s_fw = arrayfun(@(p, h) XSteam('s_ph', p, h), st.p_fw, st.h_out);
    T_fw = arrayfun(@(p, h) XSteam('T_ph', p, h), st.p_fw, st.h_out);
    hf = plot([XSteam('sL_p', base.p_cond), s_fw], [Tc, T_fw], 's-', 'Color', palette('blue'), 'LineWidth', 1.8, ...
         'MarkerFaceColor', palette('blue'));
    hb = linspace(st.h_boiler_in, st.h_line(1), 120);
    hbo = plot(arrayfun(@(h) XSteam('s_ph', base.p_boiler, h), hb), arrayfun(@(h) XSteam('T_ph', base.p_boiler, h), hb), ...
         '-', 'Color', palette('orange'), 'LineWidth', 1.8);
    hco = plot([s_line(end) XSteam('sL_p', base.p_cond)], [T_line(end) Tc], '-', 'Color', palette('purple'), 'LineWidth', 1.5);
    grid on; box on; xlim([0 9]); ylim([0 600]);
    xlabel('entropy s [kJ/(kg K)]'); ylabel('temperature T [degC]');
    legend([hd ht hf hbo hco], {'saturation dome', 'turbine + 5 extractions', 'feedwater heating', 'boiler', 'condenser'}, ...
           'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8);
    title(sprintf('(a) Optimised 5-heater cycle, eta = %.2f %%', 100*c5.eta));
    subplot(1, 2, 2); hold on;
    rise_e = diff([Tc, T5e, Tb]); rise_o = diff([Tc, T5, Tb]);
    for k = 1:6
        fill(k - 0.2 + [-0.17 0.17 0.17 -0.17], [0 0 rise_e(k) rise_e(k)], palette('grey'), 'EdgeColor', 'none');
        fill(k + 0.2 + [-0.17 0.17 0.17 -0.17], [0 0 rise_o(k) rise_o(k)], palette('blue'), 'EdgeColor', 'none');
    end
    hh = [fill(NaN, NaN, palette('grey')), fill(NaN, NaN, palette('blue'))];
    labels = {'H1', 'H2', 'DA', 'H4', 'H5', 'boiler'};
    set(gca, 'XTick', 1:6, 'XTickLabel', labels); xlim([0.4 6.6]); grid on; box on;
    xlabel('heating stage (DA = open deaerator)');
    ylabel('temperature rise [K]');
    legend(hh, {sprintf('equal rise (%.2f %%)', 100*c5e.eta), sprintf('optimised (%.2f %%)', 100*c5.eta)}, ...
           'Location', 'southoutside', 'NumColumns', 2);
    title('(b) Where the optimum departs from the rule');
    save_png(fig, fullfile(out_dir, 'fig3_five_heater_cycle.png'), 1150, 560);
    fprintf('\n');
end

function c = palette(name)
%PALETTE  Consistent colours for all figures in this repo.
    switch lower(name)
        case 'blue',   c = [0.000 0.447 0.741];
        case 'orange', c = [0.850 0.325 0.098];
        case 'green',  c = [0.466 0.674 0.188];
        case 'purple', c = [0.494 0.184 0.556];
        case 'red',    c = [0.800 0.100 0.150];
        case 'grey',   c = [0.450 0.450 0.450];
        case 'black',  c = [0.000 0.000 0.000];
        otherwise,     error('palette:name', 'Unknown colour "%s".', name);
    end
end

function save_png(fig, file, width_px, height_px)
%SAVE_PNG  Save a figure as a PNG at a fixed pixel size.
%   Forces the light theme first: MATLAB R2025a+ follows the desktop theme,
%   which would otherwise export dark figures with grey text.
    if isprop(fig, 'Theme')
        set(fig, 'Theme', 'light');
    end
    dpi = 150;
    set(fig, 'Units', 'pixels', 'Position', [50 50 width_px height_px]);
    set(fig, 'PaperUnits', 'inches', ...
             'PaperPosition', [0 0 width_px/dpi height_px/dpi], ...
             'PaperSize', [width_px/dpi height_px/dpi]);
    print(fig, file, '-dpng', sprintf('-r%d', dpi));
    fprintf('  saved %s\n', file);
end
