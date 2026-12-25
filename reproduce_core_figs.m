function res = reproduce_core_figs(cfg, sty)
% REPRODUCE_CORE_FIGS Redraw all core manuscript figures (Figs. 2-6) with unified styling.
%
% Outputs written to results/figures/ (both .eps and 600 dpi .png):
%   - Fig. 2 (DFE, R0=0.107240)       : S, I, Q, M, E
%   - Fig. 3 (Beretta-Kuang Tn map)   : T0
%   - Fig. 4 (Media k-scan)           : media_coverage
%   - Fig. 5 (Stable EE, tau=10)      : SE, IE, QE, ME, Es   (uppercase fixes Linux case bug)
%   - Fig. 6 (Hopf cycles, tau=32.5)  : PS, PI, PQ, PM, PE
%
% Critical fixes integrated:
%   1) Decoupled pure infected quarantine dQ/dt = q*I - (d+gamma2+nu2)*Q
%   2) Exact multi-branch Beretta-Kuang scan locating true tau_0 = 30.259262 on varpi_+
%      and exposing legacy 30.511589 as a 2*pi phase-wrap discontinuity on varpi_-
%   3) Explicit equilibrium legend labels S^0, I^0, Q^0, M^0 in Fig. 2 (R1-11)
%   4) Unified plot_cfg.m styling & parula colormap across Figs. 2-6 (R1-12)
%   5) Dual-parameter audit of media_coverage (manuscript nu1=0.02, q=0.10 vs legacy 0.20, 0.20)

if nargin < 1 || isempty(cfg), cfg = config_params('all'); end
if nargin < 2 || isempty(sty), sty = plot_cfg();           end

fn = cfg.fn;
res = struct();

fprintf('\n======================================================================\n');
fprintf('  REPRODUCING CORE MANUSCRIPT FIGURES (FIGS. 2-6)\n');
fprintf('======================================================================\n');

%% ===================== 1) FIGURE 2: DFE Global Stability (R0 < 1) =====================
fprintf('[Fig 2] Running DFE age-structured PDE simulation (R0 < 1)...\n');
pDFE = cfg.dfe;
[R0_dfe, ~, S0_dfe, ~] = fn.eval_R0(pDFE, pDFE.tau);
assert(abs(R0_dfe - 0.107240) < 1e-5, 'DFE R0 mismatch: got %.6f', R0_dfe);

opt_dfe = struct('solver', 'pde', 'Tend', pDFE.Tend, 'Amax', pDFE.Amax, ...
                 'ha', 0.02, 'ht', 0.02, 'nSnap', 500, 'nAgePlot', 100, ...
                 'saveSurf', true, 'verify_dde', true);
sol_dfe = solve_age_pde(pDFE, pDFE.ic, opt_dfe);
assert(sol_dfe.dde_check.max_rel_L2 < 5e-3, ...
    'DFE PDE-vs-DDE relative error too large: %.3e', sol_dfe.dde_check.max_rel_L2);

fprintf('  DFE R0 = %.6f | Final (S,I,Q,M) = (%.5f, %.2e, %.2e, %.2e) | PDE-vs-DDE max rel L2 = %.3e\n', ...
    R0_dfe, sol_dfe.S(end), sol_dfe.I(end), sol_dfe.Q(end), sol_dfe.M(end), sol_dfe.dde_check.max_rel_L2);

plot_single_2d(sol_dfe.t, sol_dfe.S, S0_dfe, 'S(t)', sprintf('S^0 = %.2f', S0_dfe), ...
    pDFE.Tend, 0:30:150, 'S', sty, false);
plot_single_2d(sol_dfe.t, sol_dfe.I, 0.0,    'I(t)', 'I^0 = 0', ...
    pDFE.Tend, 0:30:150, 'I', sty, true);
plot_single_2d(sol_dfe.t, sol_dfe.Q, 0.0,    'Q(t)', 'Q^0 = 0', ...
    pDFE.Tend, 0:30:150, 'Q', sty, true);
plot_single_2d(sol_dfe.t, sol_dfe.M, 0.0,    'M(t)', 'M^0 = 0', ...
    pDFE.Tend, 0:30:150, 'M', sty, true);
plot_single_3d_E(sol_dfe.a_snap, sol_dfe.t_snap, sol_dfe.E_snap, pDFE.Tend, 0:30:150, 'E', sty);

res.dfe = struct('R0', R0_dfe, 'S0', S0_dfe, ...
                 'final_state', [sol_dfe.S(end), sol_dfe.I(end), sol_dfe.Q(end), sol_dfe.M(end), sol_dfe.Sm(end)], ...
                 'dde_check', sol_dfe.dde_check);

%% ===================== 2) FIGURE 3: Beretta-Kuang T0(tau), T1(tau) =====================
fprintf('[Fig 3] Scanning BOTH positive root branches (varpi_+, varpi_-) for Hopf thresholds...\n');
pH = cfg.hopf;
RH0 = fn.eval_RH_tau0(pH);
assert(RH0.ok, 'Routh-Hurwitz stability at tau=0 failed!');

hscan = fn.find_hopf_all(pH, 100.0, 2400);
assert(isfinite(hscan.tau_0_true) && abs(hscan.tau_0_true - 30.259262) < 1e-4, ...
    'True Hopf tau_0 mismatch: got %.6f', hscan.tau_0_true);
g0 = hscan.genuine(1);
assert(g0.res_h < 1e-10, 'Residual |h(i*varpi_+, tau_0_true)| = %.3e >= 1e-10', g0.res_h);
assert(g0.Fprime > 0 && g0.dTn_dtau > 0 && g0.sign_cross > 0, ...
    'Transversality sign check failed at tau_0_true!');
assert(isfinite(hscan.tau_jump_legacy) && abs(hscan.tau_jump_legacy - 30.511589) < 1e-3, ...
    'Legacy jump diagnosis mismatch: got %.6f', hscan.tau_jump_legacy);

fprintf('  TRUE tau_0 = %.6f (rIdx=%d, varpi_+=%.6f, F''=%.3e, dT0/dtau=%.4f, |h|=%.2e)\n', ...
    g0.tau, g0.rIdx, g0.varpi, g0.Fprime, g0.dTn_dtau, g0.res_h);
for jj = 2:numel(hscan.genuine)
    gj = hscan.genuine(jj);
    fprintf('  Additional genuine crossing #%d: tau = %.6f (rIdx=%d, n=%d, sign=%+d, |h|=%.2e)\n', ...
        jj, gj.tau, gj.rIdx, gj.n, gj.sign_cross, gj.res_h);
end
for jj = 1:numel(hscan.jumps)
    jp = hscan.jumps(jj);
    fprintf('  [Legacy Audit] Non-root 2*pi phase-wrap jump on rIdx=%d (n=%d) at tau = %.6f (T: %.2f -> %.2f, |h|=%.3e)\n', ...
        jp.rIdx, jp.n, jp.tau, jp.T_left, jp.T_right, jp.res_h);
end

plot_T0_figure(hscan, sty);
res.hopf_scan = hscan;
res.RH_tau0   = RH0;

%% ===================== 3) FIGURE 4: Media Coverage Intensity k-Scan =====================
fprintf('[Fig 4] Scanning media coverage k in [0, 0.8] (manuscript vs legacy dual audit)...\n');
res.media_manuscript = run_media_scan(cfg.media_manuscript, fn);
res.media_legacy     = run_media_scan(cfg.media_legacy, fn);

fprintf('  Manuscript (nu1=0.02, q=0.10, R0=%.4f): Outbreak I_max %.4f -> %.4f (-%.1f%%) | Endemic I* %.4f -> %.4f (-%.1f%%)\n', ...
    res.media_manuscript.R0, res.media_manuscript.I_out_max(1), res.media_manuscript.I_out_max(end), ...
    res.media_manuscript.out_red_pct, res.media_manuscript.I_star(1), res.media_manuscript.I_star(end), ...
    res.media_manuscript.eq_red_pct);
fprintf('  Legacy     (nu1=0.20, q=0.20, R0=%.4f): Outbreak I_max %.4f -> %.4f (-%.1f%%) | Endemic I* %.4f -> %.4f (-%.1f%%)\n', ...
    res.media_legacy.R0, res.media_legacy.I_out_max(1), res.media_legacy.I_out_max(end), ...
    res.media_legacy.out_red_pct, res.media_legacy.I_star(1), res.media_legacy.I_star(end), ...
    res.media_legacy.eq_red_pct);
fprintf('  PDE spot-check max relative diff (manuscript set, 5 k-points): %.3e\n', ...
    res.media_manuscript.pde_check_max_rel);

plot_media_figure(res.media_manuscript, res.media_legacy, sty);

%% ===================== 4) FIGURE 5: Locally Stable EE (tau = 10 < tau_0) =====================
fprintf('[Fig 5] Running stable EE age-structured PDE simulation (tau = 10)...\n');
pS = cfg.hopf_stable;
eeS = fn.eval_EE(pS, pS.tau);
assert(abs(eeS.R0 - 12.725370) < 1e-5, 'Stable EE R0 mismatch: %.6f', eeS.R0);
assert(abs(eeS.Q - 0.053651) < 1e-5,   'Decoupled Q*(tau=10) mismatch: %.6f', eeS.Q);

icS = fn.make_ee_perturbed_ic(pS, pS.tau, pS.pert);
opt_ee = struct('solver', 'pde', 'Tend', pS.Tend, 'Amax', pS.Amax, ...
                'ha', 0.025, 'ht', 0.025, 'nSnap', 600, 'nAgePlot', 110, ...
                'saveSurf', true, 'verify_dde', true);
solS = solve_age_pde(pS, icS, opt_ee);
assert(solS.dde_check.max_rel_L2 < 5e-3, ...
    'Stable EE PDE-vs-DDE error too large: %.3e', solS.dde_check.max_rel_L2);

tailS = solS.t >= 1200;
ampS_I = max(solS.I(tailS)) - min(solS.I(tailS));
fprintf('  tau=10: R0=%.6f | Q*=%.6f (legacy %.6f) | Sm*=%.6f | tail amp(I)=%.2e | PDE-vs-DDE max rel L2=%.3e\n', ...
    eeS.R0, eeS.Q, eeS.Q_legacy, eeS.Sm, ampS_I, solS.dde_check.max_rel_L2);

plot_single_2d(solS.t, solS.S, eeS.S, 'S(t)', sprintf('S^* = %.3f', eeS.S), ...
    pS.Tend, 0:300:1500, 'SE', sty, false);
plot_single_2d(solS.t, solS.I, eeS.I, 'I(t)', sprintf('I^* = %.4f', eeS.I), ...
    pS.Tend, 0:300:1500, 'IE', sty, false);
plot_single_2d(solS.t, solS.Q, eeS.Q, 'Q(t)', sprintf('Q^* = %.4f', eeS.Q), ...
    pS.Tend, 0:300:1500, 'QE', sty, false);
plot_single_2d(solS.t, solS.M, eeS.M, 'M(t)', sprintf('M^* = %.4f', eeS.M), ...
    pS.Tend, 0:300:1500, 'ME', sty, false);
plot_single_3d_E(solS.a_snap, solS.t_snap, solS.E_snap, pS.Tend, 0:300:1500, 'Es', sty);

res.ee_stable = struct('tau', pS.tau, 'EE', eeS, 'ic', icS, ...
                       'tail_amp_I', ampS_I, 'final_state', [solS.S(end), solS.I(end), solS.Q(end), solS.M(end), solS.Sm(end)], ...
                       'dde_check', solS.dde_check);

%% ===================== 5) FIGURE 6: Periodic Hopf Solutions (tau = 32.5 > tau_0) =====================
fprintf('[Fig 6] Running periodic Hopf age-structured PDE simulation (tau = 32.5)...\n');
pP = cfg.hopf_osc;
eeP = fn.eval_EE(pP, pP.tau);
assert(abs(eeP.Q - 0.032551) < 1e-5, 'Decoupled Q*(tau=32.5) mismatch: %.6f', eeP.Q);

icP = fn.make_ee_perturbed_ic(pP, pP.tau, pP.pert);
solP = solve_age_pde(pP, icP, opt_ee);

% Also measure early-window L2 error and limit-cycle amplitude/period agreement vs exact DDE
solP_dde = solve_age_pde(pP, icP, struct('solver', 'dde', 'Tend', pP.Tend, 'Amax', pP.Amax, ...
                                         'RelTol', 1e-8, 'AbsTol', 1e-10, 'tEval', linspace(0, pP.Tend, 6001)));
cyc_pde = measure_cycle_stats(solP.t, solP.I, 900.0);
cyc_dde = measure_cycle_stats(solP_dde.t, solP_dde.I, 900.0);
cyc_S   = measure_cycle_stats(solP.t, solP.S, 900.0);
cyc_Q   = measure_cycle_stats(solP.t, solP.Q, 900.0);
cyc_M   = measure_cycle_stats(solP.t, solP.M, 900.0);

% Early-window (0..400) trajectory agreement (before tiny O(h^2) period diff causes phase drift)
t_early = linspace(0, 400, 1601).';
I_p_e = interp1(solP.t, solP.I, t_early);
I_d_e = interp1(solP_dde.t, solP_dde.I, t_early);
rel_early_I = norm(I_p_e - I_d_e) / norm(I_d_e);
rel_amp_err = abs(cyc_pde.amp - cyc_dde.amp) / max(cyc_dde.amp, 1e-12);
rel_per_err = abs(cyc_pde.period - cyc_dde.period) / max(cyc_dde.period, 1e-12);

assert(cyc_pde.amp > 1e-3, 'Expected sustained periodic oscillations at tau=32.5, got amp=%.3e', cyc_pde.amp);
assert(rel_early_I < 1e-2 && rel_per_err < 1e-2, ...
    'Hopf PDE-vs-DDE check failed: earlyL2=%.3e, periodErr=%.3e', rel_early_I, rel_per_err);

T_hopf_linear = 2 * pi / g0.varpi;
fprintf('  tau=32.5: R0=%.6f | Q*=%.6f (legacy %.6f) | Sm*=%.6f\n', eeP.R0, eeP.Q, eeP.Q_legacy, eeP.Sm);
fprintf('  Limit cycle I(t): [min=%.5f, max=%.5f], amp=%.5f, T_pde=%.3f (T_dde=%.3f, linear 2pi/w+=%.3f)\n', ...
    cyc_pde.vmin, cyc_pde.vmax, cyc_pde.amp, cyc_pde.period, cyc_dde.period, T_hopf_linear);
fprintf('  PDE-vs-DDE check: early(0..400) rel L2(I)=%.3e | amp rel err=%.3e | period rel err=%.3e\n', ...
    rel_early_I, rel_amp_err, rel_per_err);

plot_single_2d(solP.t, solP.S, eeP.S, 'S(t)', sprintf('S^* = %.3f', eeP.S), ...
    pP.Tend, 0:300:1500, 'PS', sty, false);
plot_single_2d(solP.t, solP.I, eeP.I, 'I(t)', sprintf('I^* = %.4f', eeP.I), ...
    pP.Tend, 0:300:1500, 'PI', sty, false);
plot_single_2d(solP.t, solP.Q, eeP.Q, 'Q(t)', sprintf('Q^* = %.4f', eeP.Q), ...
    pP.Tend, 0:300:1500, 'PQ', sty, false);
plot_single_2d(solP.t, solP.M, eeP.M, 'M(t)', sprintf('M^* = %.4f', eeP.M), ...
    pP.Tend, 0:300:1500, 'PM', sty, false);
plot_single_3d_E(solP.a_snap, solP.t_snap, solP.E_snap, pP.Tend, 0:300:1500, 'PE', sty);

res.ee_osc = struct('tau', pP.tau, 'EE', eeP, 'ic', icP, ...
                    'cyc_I', cyc_pde, 'cyc_I_dde', cyc_dde, 'cyc_S', cyc_S, 'cyc_Q', cyc_Q, 'cyc_M', cyc_M, ...
                    'T_linear_tau0', T_hopf_linear, ...
                    'rel_early_I', rel_early_I, 'rel_amp_err', rel_amp_err, 'rel_per_err', rel_per_err, ...
                    'dde_check', solP.dde_check);

end

%% ===================== Internal Plotting & Calculation Helpers =====================

function plot_single_2d(t, y, yref, ylbl, refLbl, Tend, xtk, figName, sty, lowerZero)
    fig = sty.new_fig(sty.sizeSingle);
    ax  = axes(fig);
    hold(ax, 'on');
    plot(ax, t, y, '-', 'Color', sty.col.blue, 'LineWidth', sty.lwMain, 'DisplayName', ylbl);
    yline(ax, yref, '--', 'Color', sty.col.slate, 'LineWidth', sty.lwRef, 'DisplayName', refLbl);
    hold(ax, 'off');

    xlabel(ax, 'Time $t$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax, ['$', ylbl, '$'], 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    xlim(ax, [0, Tend]);
    xticks(ax, xtk);
    ylim(ax, sty.pad_ylim([y(:); yref], lowerZero));
    sty.style_ax(ax, false);

    lgd = legend(ax, 'Location', 'northeast');
    sty.style_legend(lgd);

    sty.export_fig(fig, figName, false);
    close(fig);
end

function plot_single_3d_E(a_snap, t_snap, E_snap, Tend, ytk, figName, sty)
    [A_grid, T_grid] = meshgrid(a_snap, t_snap);
    fig = sty.new_fig([660, 495]);
    ax  = axes(fig, 'Position', [0.15, 0.21, 0.60, 0.71]);
    surf(ax, A_grid, T_grid, E_snap, 'EdgeColor', 'none');
    shading(ax, 'interp');
    colormap(ax, sty.cmapName);
    view(ax, -285.4, 31.6);

    xlabel(ax, 'Age $a$',  'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax, 'Time $t$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    zlabel(ax, '$E(t,a)$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    if max(a_snap) >= 80
        xticks(ax, 0:25:100);
        view(ax, -292.0, 31.6);
    end
    ylim(ax, [0, Tend]);
    yticks(ax, ytk);
    sty.style_ax(ax, true);

    cb = colorbar(ax);
    sty.style_cb(cb, 'Exposed density E(t,a)');

    sty.export_fig(fig, figName, true);
    close(fig);
end

function plot_T0_figure(hscan, sty)
    fig = sty.new_fig([780, 500]);
    ax  = axes(fig);
    hold(ax, 'on');

    taus = hscan.taus;
    % Insert NaN across any 2*pi phase-wrap discontinuity so no spurious vertical line crosses T=0
    T0p = break_jumps(hscan.T0_plus,  8.0);
    T1p = break_jumps(hscan.T1_plus,  8.0);
    T0m = break_jumps(hscan.T0_minus, 8.0);
    T1m = break_jumps(hscan.T1_minus, 8.0);

    yline(ax, 0, '-', 'Color', sty.col.slate, 'LineWidth', 1.1, 'HandleVisibility', 'off');

    plot(ax, taus, T0p, '-',  'Color', sty.col.blue,   'LineWidth', 2.2, 'DisplayName', 'T_0^+(\tau)  (\varpi_+ branch)');
    plot(ax, taus, T1p, '-',  'Color', sty.col.vermil, 'LineWidth', 1.9, 'DisplayName', 'T_1^+(\tau)  (\varpi_+ branch)');
    plot(ax, taus, T0m, '--', 'Color', sty.col.sky,    'LineWidth', 1.5, 'DisplayName', 'T_0^-(\tau)  (\varpi_- branch, 2\pi jump)');
    plot(ax, taus, T1m, '--', 'Color', sty.col.purple, 'LineWidth', 1.5, 'DisplayName', 'T_1^-(\tau)  (\varpi_- branch)');

    % Mark all genuine Hopf zeros
    g0 = hscan.genuine(1);
    plot(ax, g0.tau, 0, 'o', 'MarkerSize', 8, 'MarkerFaceColor', sty.col.blue, ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.0, 'DisplayName', sprintf('True Hopf \\tau_0 = %.4f', g0.tau));

    for k = 2:numel(hscan.genuine)
        gk = hscan.genuine(k);
        if gk.rIdx == 2
            mc = sty.col.vermil;
        else
            mc = sty.col.purple;
        end
        plot(ax, gk.tau, 0, 's', 'MarkerSize', 7, 'MarkerFaceColor', mc, ...
            'MarkerEdgeColor', 'k', 'LineWidth', 0.9, 'HandleVisibility', 'off');
        if gk.rIdx == 2 && gk.n == 1
            text(ax, gk.tau - 4.5, 4.8, sprintf('\\tau_1^+ = %.2f', gk.tau), ...
                'FontSize', sty.fsAnnot, 'FontWeight', 'bold', 'Color', mc);
        elseif gk.rIdx == 1 && gk.n == 1
            text(ax, gk.tau - 5.2, 4.8, sprintf('\\tau_1^- = %.2f', gk.tau), ...
                'FontSize', sty.fsAnnot, 'FontWeight', 'bold', 'Color', mc);
        end
    end

    % Label primary genuine Hopf point cleanly on main axes
    text(ax, g0.tau + 1.4, -5.8, sprintf('\\tau_0 = %.4f', g0.tau), ...
        'FontSize', sty.fsAnnot, 'FontWeight', 'bold', 'Color', sty.col.blue);

    % Mark discontinuity jump endpoints on T0_- cleanly with open circles
    if ~isempty(hscan.jumps)
        jp = hscan.jumps(1);
        plot(ax, [jp.tau, jp.tau], [jp.T_left, jp.T_right], ':', 'Color', sty.col.gray, ...
            'LineWidth', 1.1, 'HandleVisibility', 'off');
        plot(ax, [jp.tau, jp.tau], [jp.T_left, jp.T_right], 'o', 'MarkerSize', 5.5, ...
            'MarkerFaceColor', 'w', 'MarkerEdgeColor', sty.col.sky, 'LineWidth', 1.2, ...
            'DisplayName', sprintf('2\\pi jump at \\tau = %.4f (non-root)', jp.tau));
    end

    hold(ax, 'off');
    xlim(ax, [26, 96]);
    ylim(ax, [-44, 65]);
    xlabel(ax, 'Time delay $\tau$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax, '$T_n^{\pm}(\tau)$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    sty.style_ax(ax, false);

    lgd = legend(ax, 'Location', 'northwest');
    sty.style_legend(lgd);

    sty.export_fig(fig, 'T0', false);
    close(fig);
end

function y = break_jumps(y_in, thresh)
    y = y_in;
    for i = 1:numel(y)-1
        if isfinite(y(i)) && isfinite(y(i+1)) && abs(y(i+1) - y(i)) > thresh
            y(i) = NaN;
        end
    end
end

function mres = run_media_scan(par_base, fn)
    k_grid = par_base.k_grid;
    nK     = numel(k_grid);
    S0     = par_base.Upsilon / par_base.d;
    R0     = fn.eval_R0(par_base, par_base.tau);

    I_out_max  = zeros(nK, 1);
    I_star     = zeros(nK, 1);
    I_tail_max = zeros(nK, 1);

    % Fixed outbreak initial condition (common across all k)
    ic_out = struct('S0', S0 - 0.5, 'I0', 0.5, 'Q0', 0.0, 'M0', 0.0, 'Sm0', 0.0, 'R0_pop', 0.0, ...
                    'E0_fun', @(a) zeros(size(a)));
    opt_out  = struct('solver', 'dde', 'Tend', 300.0,  'Amax', par_base.Amax, 'RelTol', 1e-6, 'AbsTol', 1e-8);
    opt_tail = struct('solver', 'dde', 'Tend', 1500.0, 'Amax', par_base.Amax, 'RelTol', 1e-6, 'AbsTol', 1e-8);

    for i = 1:nK
        pk = par_base;
        pk.k = k_grid(i);
        ee = fn.eval_EE(pk, pk.tau);
        I_star(i) = ee.I;

        s_out = solve_age_pde(pk, ic_out, opt_out);
        I_out_max(i) = max(s_out.I);

        % Legacy-style perturbed EE tail check (t >= 600)
        ic_eq = struct('S0', 1.35*ee.S, 'I0', 2.05*ee.I, 'Q0', 0.895*ee.Q, 'M0', 0.825*ee.M, ...
                       'Sm0', ee.Sm, 'R0_pop', ee.R, ...
                       'E0_fun', @(a) fn.eval_Estar_profile(pk, a, pk.tau));
        s_tl = solve_age_pde(pk, ic_eq, opt_tail);
        I_tail_max(i) = max(s_tl.I(s_tl.t >= 600.0));
    end

    % Spot-check 5 k values with full age-structured PDE solver (both outbreak peak and post-transient EE)
    k_spot = [0.0, 0.2, 0.4, 0.6, 0.8];
    pde_out_spot = zeros(size(k_spot));
    pde_eq_spot  = zeros(size(k_spot));
    rel_diffs    = zeros(size(k_spot));
    for j = 1:numel(k_spot)
        pk = par_base; pk.k = k_spot(j);
        ee_j = fn.eval_EE(pk, pk.tau);
        sp_out = solve_age_pde(pk, ic_out, struct('solver', 'pde', 'Tend', 120.0, 'Amax', 40.0, ...
                                                  'ha', 0.05, 'ht', 0.05, 'saveSurf', false));
        pde_out_spot(j) = max(sp_out.I);

        ic_eq_j = struct('S0', 1.35*ee_j.S, 'I0', 2.05*ee_j.I, 'Q0', 0.895*ee_j.Q, 'M0', 0.825*ee_j.M, ...
                         'Sm0', ee_j.Sm, 'R0_pop', ee_j.R, ...
                         'E0_fun', @(a) fn.eval_Estar_profile(pk, a, pk.tau));
        sp_eq = solve_age_pde(pk, ic_eq_j, struct('solver', 'pde', 'Tend', 1000.0, 'Amax', 40.0, ...
                                                  'ha', 0.05, 'ht', 0.05, 'saveSurf', false));
        pde_eq_spot(j) = max(sp_eq.I(sp_eq.t >= 600.0));

        [~, idx_k] = min(abs(k_grid - k_spot(j)));
        r_out = abs(pde_out_spot(j) - I_out_max(idx_k)) / max(I_out_max(idx_k), 1e-12);
        r_eq  = abs(pde_eq_spot(j)  - I_tail_max(idx_k)) / max(I_tail_max(idx_k), 1e-12);
        rel_diffs(j) = max(r_out, r_eq);
    end

    mres = struct('label', par_base.label, 'nu1', par_base.nu1, 'q', par_base.q, 'R0', R0, ...
                  'k_grid', k_grid(:), 'I_out_max', I_out_max, 'I_star', I_star, 'I_tail_max', I_tail_max, ...
                  'out_red_pct', 100 * (I_out_max(1) - I_out_max(end)) / I_out_max(1), ...
                  'eq_red_pct',  100 * (I_star(1) - I_star(end)) / I_star(1), ...
                  'k_spot', k_spot(:), 'pde_out_spot', pde_out_spot(:), 'pde_eq_spot', pde_eq_spot(:), ...
                  'pde_check_max_rel', max(rel_diffs));
end

function plot_media_figure(ms, ~, sty)
    fig = sty.new_fig(sty.sizeWide1x2);
    tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Panel (a): Transient outbreak peak max_{t>=0} I(t)
    ax1 = nexttile(tl, 1);
    plot(ax1, ms.k_grid, ms.I_out_max, '-', 'Color', sty.col.blue, 'LineWidth', sty.lwMain);
    xlabel(ax1, 'Media protection rate $k$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax1, 'Outbreak peak $\max_{t\ge 0} I(t)$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax1, '(a) Transient Outbreak Peak', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    xlim(ax1, [0, 0.8]);
    ylim(ax1, [6.0, 14.0]);
    sty.style_ax(ax1, false);

    % Panel (b): Endemic equilibrium level I*(k)
    ax2 = nexttile(tl, 2);
    plot(ax2, ms.k_grid, ms.I_star, '-', 'Color', sty.col.blue, 'LineWidth', sty.lwMain);
    xlabel(ax2, 'Media protection rate $k$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax2, 'Endemic level $I^*(k)$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax2, '(b) Endemic Equilibrium Level', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    xlim(ax2, [0, 0.8]);
    ylim(ax2, [0, 1.45]);
    sty.style_ax(ax2, false);

    sty.export_fig(fig, 'media_coverage', false);
    close(fig);
end

function c = measure_cycle_stats(t, y, t_start)
    mask = (t >= t_start);
    tw = t(mask);
    yw = y(mask);
    c = struct();
    c.vmin = min(yw);
    c.vmax = max(yw);
    c.amp  = c.vmax - c.vmin;
    c.mean = mean(yw);

    % Detect local maxima to compute exact oscillation period
    pk_idx = find(yw(2:end-1) > yw(1:end-2) & yw(2:end-1) >= yw(3:end)) + 1;
    % Keep prominent peaks above midpoint
    ymid = 0.5 * (c.vmin + c.vmax);
    pk_idx = pk_idx(yw(pk_idx) > ymid);
    if numel(pk_idx) >= 2
        c.period = mean(diff(tw(pk_idx)));
        c.n_peaks = numel(pk_idx);
    else
        c.period = NaN;
        c.n_peaks = numel(pk_idx);
    end
end
