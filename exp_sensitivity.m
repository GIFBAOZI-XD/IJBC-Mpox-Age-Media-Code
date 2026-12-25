function res = exp_sensitivity(cfg, sty)
% EXP_SENSITIVITY Sensitivity analysis, LHS 95% CI, and global PRCC (Fig. 8).
%
% Quantifies uncertainty around the genuine Hopf threshold tau_0_true = 30.259262,
% outbreak peak I_max, and cumulative infections via:
%   1) One-at-a-Time (OAT) +/-10% and +/-20% perturbation ranges & local elasticities
%   2) Global Latin Hypercube Sampling (N = 500, +/-10% uniform, rng(2026,'twister'))
%      yielding median, +/-1*sigma, 95% CI, and Partial Rank Correlation Coefficients (PRCC)
%
% Output written to results/figures/:
%   - fig_sensitivity_prcc_tau0.{eps,png}

if nargin < 1 || isempty(cfg), cfg = config_params('all'); end
if nargin < 2 || isempty(sty), sty = plot_cfg();           end

rng(2026, 'twister');
fn  = cfg.fn;
res = struct();

fprintf('\n======================================================================\n');
fprintf('  EXPERIMENT 2: OAT, LHS (N=500) 95%% CI & GLOBAL PRCC SENSITIVITY\n');
fprintf('======================================================================\n');

pH = cfg.hopf;
pC = cfg.clade2b;

% Nominal baseline metrics
[tau0_nom, ~] = fn.find_hopf_tau0_true(pH, 100.0, 800);
assert(abs(tau0_nom - 30.259262) < 1e-4, 'Nominal tau_0 mismatch: %.6f', tau0_nom);

% Fixed outbreak invasion initial condition for Hopf-scale peak/cumulative sweep
S0_H = pH.Upsilon / pH.d;
ic_H_out = struct('S0', S0_H - 0.5, 'I0', 0.5, 'Q0', 0.0, 'M0', 0.0, 'Sm0', 0.0, 'R0_pop', 0.0, ...
                  'E0_fun', @(a) zeros(size(a)));
pH_out = pH; pH_out.tau = 10.0;
[Imax_H_nom, CumI_H_nom] = eval_outbreak_metrics(pH_out, ic_H_out, 180.0);
[Imax_C_nom, CumI_C_nom] = eval_outbreak_metrics(pC, pC.ic, 320.0);

% Verify Clade IIb Hopf existence across ENTIRE endemic window (0, tau_max_clade2b)
tau_max_clade2b = log(fn.eval_R0(pC, 0.0)) / pC.d;
[tau0_clade2b, ~] = fn.find_hopf_tau0_true(pC, tau_max_clade2b, 1500);
if isfinite(tau0_clade2b)
    fprintf('  Nominal tau_0_true (Hopf set) = %.6f | Clade IIb tau_0_true = %.2f days (%.2f yr)\n', ...
        tau0_nom, tau0_clade2b, tau0_clade2b / 365.25);
else
    fprintf('  Nominal tau_0_true (Hopf set) = %.6f | Clade IIb: NO Hopf bifurcation across entire endemic domain tau in (0, %.1f d] (%.1f yr)\n', ...
        tau0_nom, tau_max_clade2b, tau_max_clade2b / 365.25);
end

%% ===================== 1) OAT (+/-10% and +/-20%) Sensitivity =====================
pnames  = {'delta', 'k', 'p', 'rho', 'iota', 'gamma1', 'nu1', 'q', 'Upsilon', 'd'};
plabels = {'\delta', 'k', 'p', '\rho', '\iota', '\gamma_1', '\nu_1', 'q', '\Upsilon', 'd'};
nP      = numel(pnames);

fprintf('[Sens 1] Computing OAT +/-10%% and +/-20%% perturbations across %d core parameters...\n', nP);
oat = struct();
oat.pnames     = pnames;
oat.plabels    = plabels;
oat.tau0_m20   = nan(nP, 1); oat.tau0_m10   = nan(nP, 1);
oat.tau0_p10   = nan(nP, 1); oat.tau0_p20   = nan(nP, 1);
oat.elast_tau0 = nan(nP, 1);
oat.ImaxC_m10  = nan(nP, 1); oat.ImaxC_p10  = nan(nP, 1);
oat.ImaxC_m20  = nan(nP, 1); oat.ImaxC_p20  = nan(nP, 1);
oat.CumC_m10   = nan(nP, 1); oat.CumC_p10   = nan(nP, 1);

for i = 1:nP
    nm = pnames{i};
    pm20 = pH; pm20.(nm) = pH.(nm) * 0.80;
    pm10 = pH; pm10.(nm) = pH.(nm) * 0.90;
    pp10 = pH; pp10.(nm) = pH.(nm) * 1.10;
    pp20 = pH; pp20.(nm) = pH.(nm) * 1.20;

    oat.tau0_m20(i) = fn.find_hopf_tau0_true(pm20, 120.0, 500);
    oat.tau0_m10(i) = fn.find_hopf_tau0_true(pm10, 120.0, 500);
    oat.tau0_p10(i) = fn.find_hopf_tau0_true(pp10, 120.0, 500);
    oat.tau0_p20(i) = fn.find_hopf_tau0_true(pp20, 120.0, 500);

    % Local elasticity d(ln tau0)/d(ln param) via +/-2% central difference
    pm2 = pH; pm2.(nm) = pH.(nm) * 0.98;
    pp2 = pH; pp2.(nm) = pH.(nm) * 1.02;
    t_m2 = fn.find_hopf_tau0_true(pm2, 100.0, 400);
    t_p2 = fn.find_hopf_tau0_true(pp2, 100.0, 400);
    if isfinite(t_m2) && isfinite(t_p2)
        oat.elast_tau0(i) = ((t_p2 - t_m2) / tau0_nom) / 0.04;
    end

    % Clade IIb OAT peak & cumulative
    cm20 = pC; cm20.(nm) = pC.(nm) * 0.80;
    cm10 = pC; cm10.(nm) = pC.(nm) * 0.90;
    cp10 = pC; cp10.(nm) = pC.(nm) * 1.10;
    cp20 = pC; cp20.(nm) = pC.(nm) * 1.20;
    [oat.ImaxC_m20(i), ~]               = eval_outbreak_metrics(cm20, pC.ic, 320.0);
    [oat.ImaxC_m10(i), oat.CumC_m10(i)] = eval_outbreak_metrics(cm10, pC.ic, 320.0);
    [oat.ImaxC_p10(i), oat.CumC_p10(i)] = eval_outbreak_metrics(cp10, pC.ic, 320.0);
    [oat.ImaxC_p20(i), ~]               = eval_outbreak_metrics(cp20, pC.ic, 320.0);
end

% Verify decoupled Q parameters (gamma2, nu2) have exact zero effect on tau_0
p_g2 = pH; p_g2.gamma2 = pH.gamma2 * 1.50; p_g2.nu2 = pH.nu2 * 2.00;
tau0_g2_check = fn.find_hopf_tau0_true(p_g2, 100.0, 600);
assert(abs(tau0_g2_check - tau0_nom) < 1e-10, 'Decoupled Q parameters altered tau_0!');

%% ===================== 2) Global LHS (N = 500, +/-10%) & PRCC =====================
N_lhs = 500;
fprintf('[Sens 2] Running Global LHS (N = %d, +/-10%%) for tau_0, I_max, Cum_I & PRCC...\n', N_lhs);
U_lhs     = lhs_unit(N_lhs, nP);
scale_lhs = 0.90 + 0.20 * U_lhs;   % Uniform in [0.90, 1.10]

tau0_lhs  = nan(N_lhs, 1);
ImaxH_lhs = zeros(N_lhs, 1);
CumH_lhs  = zeros(N_lhs, 1);
ImaxC_lhs = zeros(N_lhs, 1);
CumC_lhs  = zeros(N_lhs, 1);

for s = 1:N_lhs
    psH = pH;
    psC = pC;
    for j = 1:nP
        nm = pnames{j};
        psH.(nm) = pH.(nm) * scale_lhs(s, j);
        psC.(nm) = pC.(nm) * scale_lhs(s, j);
    end
    tau0_lhs(s) = fn.find_hopf_tau0_true(psH, 100.0, 260);

    psH_out = psH; psH_out.tau = 10.0;
    ic_s = ic_H_out; ic_s.S0 = max(psH.Upsilon / psH.d - 0.5, 1.0);
    [ImaxH_lhs(s), CumH_lhs(s)] = eval_outbreak_metrics(psH_out, ic_s, 180.0);
    [ImaxC_lhs(s), CumC_lhs(s)] = eval_outbreak_metrics(psC, pC.ic, 320.0);
end

valid_t0 = isfinite(tau0_lhs);
t0_v     = tau0_lhs(valid_t0);
fprintf('  LHS valid Hopf draws: %d/%d (%.1f%%)\n', sum(valid_t0), N_lhs, 100*mean(valid_t0));

lhs_stats = struct();
lhs_stats.N_lhs       = N_lhs;
lhs_stats.valid_frac  = mean(valid_t0);
lhs_stats.tau0_nom    = tau0_nom;
lhs_stats.tau0_mean   = mean(t0_v);
lhs_stats.tau0_sd     = std(t0_v);
lhs_stats.tau0_median = median(t0_v);
lhs_stats.tau0_ci95   = prctile_pure(t0_v, [2.5, 97.5]);
lhs_stats.tau0_iqr    = prctile_pure(t0_v, [25.0, 75.0]);
lhs_stats.tau0_samples = t0_v;

lhs_stats.ImaxH_nom   = Imax_H_nom;
lhs_stats.ImaxH_med   = median(ImaxH_lhs);
lhs_stats.ImaxH_sd    = std(ImaxH_lhs);
lhs_stats.ImaxH_ci95  = prctile_pure(ImaxH_lhs, [2.5, 97.5]);

lhs_stats.ImaxC_nom   = Imax_C_nom;
lhs_stats.ImaxC_med   = median(ImaxC_lhs);
lhs_stats.ImaxC_sd    = std(ImaxC_lhs);
lhs_stats.ImaxC_ci95  = prctile_pure(ImaxC_lhs, [2.5, 97.5]);

lhs_stats.CumC_nom    = CumI_C_nom;
lhs_stats.CumC_med    = median(CumC_lhs);
lhs_stats.CumC_sd     = std(CumC_lhs);
lhs_stats.CumC_ci95   = prctile_pure(CumC_lhs, [2.5, 97.5]);

[prcc_tau0, pval_tau0]   = compute_prcc(scale_lhs(valid_t0, :), t0_v);
[prcc_ImaxC, pval_ImaxC] = compute_prcc(scale_lhs, ImaxC_lhs);
[prcc_CumC, pval_CumC]   = compute_prcc(scale_lhs, CumC_lhs);
[prcc_ImaxH, pval_ImaxH] = compute_prcc(scale_lhs, ImaxH_lhs);

fprintf('  tau_0_true LHS (+/-10%%): median = %.4f, mean +/- 1sd = %.4f +/- %.4f, 95%% CI = [%.4f, %.4f]\n', ...
    lhs_stats.tau0_median, lhs_stats.tau0_mean, lhs_stats.tau0_sd, lhs_stats.tau0_ci95(1), lhs_stats.tau0_ci95(2));
fprintf('  Clade IIb I_max LHS (+/-10%%): median = %.5f, 95%% CI = [%.5f, %.5f]\n', ...
    lhs_stats.ImaxC_med, lhs_stats.ImaxC_ci95(1), lhs_stats.ImaxC_ci95(2));

prcc = struct('pnames', {pnames}, 'plabels', {plabels}, ...
              'tau0', prcc_tau0, 'pval_tau0', pval_tau0, ...
              'ImaxC', prcc_ImaxC, 'pval_ImaxC', pval_ImaxC, ...
              'CumC', prcc_CumC, 'pval_CumC', pval_CumC, ...
              'ImaxH', prcc_ImaxH, 'pval_ImaxH', pval_ImaxH);

plot_sensitivity_prcc_tau0(oat, lhs_stats, prcc, sty);

%% ===================== 3) Finalize Results Struct =====================

res.tau0_nom        = tau0_nom;
res.tau0_clade2b    = tau0_clade2b;
res.tau_max_clade2b = tau_max_clade2b;
res.oat             = oat;
res.lhs             = lhs_stats;
res.prcc            = prcc;
res.heatmaps        = [];

end

%% ===================== Computation Helpers (Pure Base MATLAB) =====================

function [I_max, Cum_I] = eval_outbreak_metrics(par, ic, Tend)
    sol = solve_age_pde(par, ic, struct('solver', 'dde', 'Tend', Tend, 'Amax', par.Amax, ...
                                        'RelTol', 1e-5, 'AbsTol', 1e-7, ...
                                        'tEval', linspace(0, Tend, 401)));
    I_max = max(sol.I);
    Cum_I = sol.cum_inc(end);
end

function U = lhs_unit(N, D)
    U = zeros(N, D);
    for j = 1:D
        perm = randperm(N).';
        U(:, j) = (perm - rand(N, 1)) / N;
    end
end

function q = prctile_pure(x, p_vec)
% PRCTILE_PURE Pure-MATLAB linear-interpolated percentiles (no Statistics Toolbox required).
    xs = sort(x(:));
    n  = numel(xs);
    q  = zeros(size(p_vec));
    for i = 1:numel(p_vec)
        pos = 1 + (n - 1) * (p_vec(i) / 100.0);
        lo  = floor(pos);
        hi  = ceil(pos);
        if lo == hi
            q(i) = xs(lo);
        else
            q(i) = xs(lo) + (pos - lo) * (xs(hi) - xs(lo));
        end
    end
end

function [r_prcc, p_vals] = compute_prcc(X, y)
% COMPUTE_PRCC Exact Partial Rank Correlation Coefficients via rank regression residuals.
% Zero Statistics Toolbox dependency.
    [N, D] = size(X);
    RX = zeros(N, D);
    for j = 1:D
        RX(:, j) = rank_vec(X(:, j));
    end
    Ry = rank_vec(y(:));

    r_prcc = zeros(D, 1);
    p_vals = zeros(D, 1);
    df     = N - D - 1;

    for j = 1:D
        other = setdiff(1:D, j);
        Z     = [ones(N, 1), RX(:, other)];
        res_x = RX(:, j) - Z * (Z \ RX(:, j));
        res_y = Ry       - Z * (Z \ Ry);
        r     = (res_x.' * res_y) / max(norm(res_x) * norm(res_y), 1e-15);
        r     = max(min(r, 0.999999), -0.999999);
        r_prcc(j) = r;
        t_stat = r * sqrt(df / max(1.0 - r^2, 1e-15));
        % Two-sided Student-t p-value via built-in betainc (base MATLAB)
        p_vals(j) = betainc(df / (df + t_stat^2), 0.5 * df, 0.5);
    end
end

function r = rank_vec(v)
    [vs, idx] = sort(v(:));
    n = numel(v);
    r_sorted = (1:n).';
    % Average ties
    i = 1;
    while i <= n
        j = i;
        while j < n && vs(j+1) == vs(i)
            j = j + 1;
        end
        if j > i
            r_sorted(i:j) = 0.5 * (i + j);
        end
        i = j + 1;
    end
    r = zeros(n, 1);
    r(idx) = r_sorted;
end

%% ===================== Publication Plots =====================

function plot_sensitivity_prcc_tau0(oat, lhs, prcc, sty)
    fig = sty.new_fig(sty.sizeWide1x3);
    tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % --- Panel (a): OAT +/-10% and +/-20% Tornado Plot for tau_0_true ---
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');
    % Rank by |elasticity| so parameters where +10%/+20% exits Hopf region stay properly ranked
    rank_score = abs(oat.elast_tau0);
    rank_score(~isfinite(rank_score)) = 0;
    [~, ord] = sort(rank_score, 'ascend');

    y_pos = 1:numel(ord);
    t0 = lhs.tau0_nom;
    for ii = 1:numel(ord)
        idx = ord(ii);
        v20 = [oat.tau0_m20(idx), oat.tau0_p20(idx), t0];
        v20 = v20(isfinite(v20));
        if numel(v20) >= 2
            lo20 = min(v20); hi20 = max(v20);
            rectangle(ax1, 'Position', [lo20, ii - 0.34, max(hi20 - lo20, 1e-4), 0.68], ...
                'FaceColor', sty.blend_white(sty.col.sky, 0.40), 'EdgeColor', sty.col.sky, 'LineWidth', 0.7);
        end
        v10 = [oat.tau0_m10(idx), oat.tau0_p10(idx), t0];
        v10 = v10(isfinite(v10));
        if numel(v10) >= 2
            lo10 = min(v10); hi10 = max(v10);
            if oat.elast_tau0(idx) >= 0
                fc = sty.col.blue;
            else
                fc = sty.col.vermil;
            end
            rectangle(ax1, 'Position', [lo10, ii - 0.22, max(hi10 - lo10, 1e-4), 0.44], ...
                'FaceColor', fc, 'EdgeColor', 'none');
        end
        % Annotate boundary exit to No-Hopf stability when +10% or +20% exits Hopf window
        if ~isfinite(oat.tau0_p10(idx))
            text(ax1, t0 + 0.35, ii, '\rightarrow No Hopf (+10%)', 'FontSize', 8, ...
                'Color', sty.col.blue, 'VerticalAlignment', 'middle');
        elseif ~isfinite(oat.tau0_p20(idx))
            text(ax1, max(v10) + 0.35, ii, '\rightarrow No Hopf (+20%)', 'FontSize', 8, ...
                'Color', sty.col.blue, 'VerticalAlignment', 'middle');
        end
    end
    xline(ax1, t0, '--', 'Color', sty.col.slate, 'LineWidth', 1.3);
    % Dummy handles for clean legend
    h1 = plot(ax1, NaN, NaN, 's', 'MarkerFaceColor', sty.col.blue,   'MarkerEdgeColor', 'none', 'MarkerSize', 8, 'DisplayName', '+10% increases \tau_0');
    h2 = plot(ax1, NaN, NaN, 's', 'MarkerFaceColor', sty.col.vermil, 'MarkerEdgeColor', 'none', 'MarkerSize', 8, 'DisplayName', '+10% decreases \tau_0');
    h3 = plot(ax1, NaN, NaN, 's', 'MarkerFaceColor', sty.blend_white(sty.col.sky, 0.40), 'MarkerEdgeColor', sty.col.sky, 'MarkerSize', 8, 'DisplayName', '\pm20% OAT range');
    hold(ax1, 'off');
    yticks(ax1, y_pos);
    yticklabels(ax1, oat.plabels(ord));
    xlim(ax1, [24.8, 45.2]);
    ylim(ax1, [0.3, numel(ord) + 2.3]);
    xlabel(ax1, 'Critical Hopf threshold $\tau_0$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax1, '(a) OAT Sensitivity of \tau_0', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    sty.style_ax(ax1, false);
    lgd1 = legend(ax1, [h1, h2, h3], 'Location', 'north', 'NumColumns', 2);
    sty.style_legend(lgd1);
    set(lgd1, 'FontSize', 8.8);

    % --- Panel (b): LHS (N=500) Distribution & 95% CI of tau_0_true ---
    ax2 = nexttile(tl, 2);
    hold(ax2, 'on');
    t_samp = lhs.tau0_samples;
    h_hist = histogram(ax2, t_samp, 24, 'Normalization', 'pdf', ...
        'FaceColor', sty.blend_white(sty.col.blue, 0.45), ...
        'EdgeColor', sty.col.blue, 'LineWidth', 0.8, 'DisplayName', sprintf('LHS (N=%d, \\pm10%%)', lhs.N_lhs));
    ymax_h = max(h_hist.Values) * 1.28;

    % Shade +/-1*sigma band
    fill(ax2, [lhs.tau0_mean - lhs.tau0_sd, lhs.tau0_mean + lhs.tau0_sd, ...
               lhs.tau0_mean + lhs.tau0_sd, lhs.tau0_mean - lhs.tau0_sd], ...
         [0, 0, ymax_h, ymax_h], sty.blend_white(sty.col.amber, 0.22), ...
         'EdgeColor', 'none', 'DisplayName', '\pm1\sigma band');
    uistack(h_hist, 'top');

    xline(ax2, lhs.tau0_nom,     '-',  'Color', sty.col.slate,  'LineWidth', 1.8, 'DisplayName', sprintf('Nominal = %.2f', lhs.tau0_nom));
    xline(ax2, lhs.tau0_ci95(1), '--', 'Color', sty.col.vermil, 'LineWidth', 1.5, 'DisplayName', sprintf('95%% CI [%.2f, %.2f]', lhs.tau0_ci95(1), lhs.tau0_ci95(2)));
    xline(ax2, lhs.tau0_ci95(2), '--', 'Color', sty.col.vermil, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    hold(ax2, 'off');

    ylim(ax2, [0, ymax_h]);
    xlabel(ax2, 'Critical Hopf threshold $\tau_0$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax2, 'Probability density', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax2, '(b) LHS Uncertainty of \tau_0', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    sty.style_ax(ax2, false);
    sty.style_legend(legend(ax2, 'Location', 'northeast'));

    % --- Panel (c): PRCC Ranking (tau_0 vs Clade IIb I_max) ---
    ax3 = nexttile(tl, 3);
    [~, ord_p] = sort(abs(prcc.tau0), 'ascend');
    y_p = (1:numel(ord_p)).';
    hold(ax3, 'on');
    barh(ax3, y_p + 0.17, prcc.tau0(ord_p),  0.34, 'FaceColor', sty.col.blue,   'EdgeColor', 'none', 'DisplayName', 'PRCC(\tau_0)');
    barh(ax3, y_p - 0.17, prcc.ImaxC(ord_p), 0.34, 'FaceColor', sty.col.vermil, 'EdgeColor', 'none', 'DisplayName', 'PRCC(I_{max}, Clade IIb)');
    xline(ax3, 0, '-', 'Color', sty.col.slate, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    for ii = 1:numel(ord_p)
        idx = ord_p(ii);
        if prcc.pval_tau0(idx) < 0.01
            xt = prcc.tau0(idx) + 0.05 * sign(prcc.tau0(idx));
            text(ax3, xt, ii + 0.17, '*', 'FontSize', 11, 'FontWeight', 'bold', ...
                'Color', sty.col.blue, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        end
    end
    hold(ax3, 'off');
    yticks(ax3, y_p);
    yticklabels(ax3, prcc.plabels(ord_p));
    xlim(ax3, [-1.18, 1.18]);
    ylim(ax3, [0.3, numel(ord_p) + 1.8]);
    xlabel(ax3, 'Partial Rank Correlation Coefficient (PRCC)', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax3, '(c) Global PRCC Ranking (* p < 0.01)', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    sty.style_ax(ax3, false);
    lgd3 = legend(ax3, 'Location', 'north', 'Orientation', 'horizontal');
    sty.style_legend(lgd3);
    set(lgd3, 'FontSize', 9.0);

    sty.export_fig(fig, 'fig_sensitivity_prcc_tau0', false);
    close(fig);
end

function plot_sensitivity_heatmaps(hm, sty)
    fig = sty.new_fig(sty.sizeGrid2x2);
    tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % --- (a) tau_0(delta, k) ---
    ax1 = nexttile(tl, 1);
    plot_heatmap_panel(ax1, hm.del_vec, hm.k_vec, hm.tau0_dk, [], hm.unstab0_dk, ...
        hm.nom_delta, hm.nom_k, ...
        'Transmission rate $\delta$', 'Media protection rate $k$', ...
        '(a) Critical Hopf Threshold \tau_0(\delta, k)', '\tau_0', true, sty);
    text(ax1, 0.275, 0.14, 'No Hopf switch (stable)', 'FontSize', 9.5, 'FontWeight', 'bold', ...
        'Color', [0.22, 0.22, 0.22], 'HorizontalAlignment', 'center', ...
        'BackgroundColor', [0.95, 0.95, 0.95], 'Margin', 2);
    if any(hm.unstab0_dk(:))
        text(ax1, 0.190, 0.81, 'Unstable at \tau=0', 'FontSize', 8.5, 'FontWeight', 'bold', ...
            'Color', [0.45, 0.12, 0.05], 'HorizontalAlignment', 'center', ...
            'BackgroundColor', [0.97, 0.91, 0.88], 'Margin', 2);
    end

    % --- (b) Net Media Peak Reduction Delta I_max(delta, k) ---
    ax2 = nexttile(tl, 2);
    plot_heatmap_panel(ax2, hm.del_vec, hm.k_vec, hm.dI_dk, hm.pct_dk, [], ...
        hm.nom_delta, hm.nom_k, ...
        'Transmission rate $\delta$', 'Media protection rate $k$', ...
        '(b) Net Media Peak Reduction \DeltaI_{max}(\delta, k) & % Contours', '\DeltaI_{max}', false, sty);

    % --- (c) tau_0(rho, p) ---
    ax3 = nexttile(tl, 3);
    plot_heatmap_panel(ax3, hm.rho_vec, hm.p_vec, hm.tau0_rp, [], hm.unstab0_rp, ...
        hm.nom_rho, hm.nom_p, ...
        'Media waning rate $\rho$', 'Media reporting intensity $p$', ...
        '(c) Critical Hopf Threshold \tau_0(\rho, p)', '\tau_0', true, sty);
    text(ax3, 0.178, 0.14, 'No Hopf switch (stable)', 'FontSize', 9.5, 'FontWeight', 'bold', ...
        'Color', [0.22, 0.22, 0.22], 'HorizontalAlignment', 'center', ...
        'BackgroundColor', [0.95, 0.95, 0.95], 'Margin', 2);

    % --- (d) Net Media Peak Reduction Delta I_max(rho, p) ---
    ax4 = nexttile(tl, 4);
    plot_heatmap_panel(ax4, hm.rho_vec, hm.p_vec, hm.dI_rp, hm.pct_rp, [], ...
        hm.nom_rho, hm.nom_p, ...
        'Media waning rate $\rho$', 'Media reporting intensity $p$', ...
        '(d) Net Media Peak Reduction \DeltaI_{max}(\rho, p) & % Contours', '\DeltaI_{max}', false, sty);

    % Use 600 dpi image-EPS export (avoids R2023a painters heap crash on RGB image+contour tiledlayout)
    sty.export_fig(fig, 'fig_sensitivity_heatmaps', true);
    close(fig);
end

function plot_heatmap_panel(ax, xvec, yvec, Z, Zpct, unstab0Mask, x_nom, y_nom, xlbl, ylbl, ttl, cbLbl, maskNaN, sty)
    hold(ax, 'on');

    z_fin = Z(isfinite(Z));
    c_lo  = min(z_fin);
    c_hi  = max(z_fin);
    if c_hi <= c_lo, c_hi = c_lo + 1.0; end

    if maskNaN
        % Single opaque Truecolor RGB image (zero AlphaData) for crisp PostScript Level 2 EPS
        cmap = feval(sty.cmapName, 256);
        RGB  = repmat(reshape([0.91, 0.91, 0.91], 1, 1, 3), size(Z, 1), size(Z, 2));
        finMask = isfinite(Z);
        if any(finMask(:))
            tNorm = (Z(finMask) - c_lo) / max(c_hi - c_lo, eps);
            idxC  = max(1, min(256, 1 + round(tNorm * 255)));
            Rch = RGB(:,:,1); Gch = RGB(:,:,2); Bch = RGB(:,:,3);
            Rch(finMask) = cmap(idxC, 1);
            Gch(finMask) = cmap(idxC, 2);
            Bch(finMask) = cmap(idxC, 3);
            RGB = cat(3, Rch, Gch, Bch);
        end
        if ~isempty(unstab0Mask) && any(unstab0Mask(:))
            uMask = logical(unstab0Mask);
            Rch = RGB(:,:,1); Gch = RGB(:,:,2); Bch = RGB(:,:,3);
            Rch(uMask) = 0.96; Gch(uMask) = 0.87; Bch(uMask) = 0.84;
            RGB = cat(3, Rch, Gch, Bch);
        end
        image(ax, xvec, yvec, RGB);
        set(ax, 'YDir', 'normal');
        colormap(ax, sty.cmapName);
        if ~isempty(unstab0Mask) && any(unstab0Mask(:))
            contour(ax, xvec, yvec, double(unstab0Mask), [0.5, 0.5], ...
                'LineColor', [0.55, 0.20, 0.12], 'LineWidth', 1.3);
        end
        [C, hC] = contour(ax, xvec, yvec, Z, [22, 25, 28, 30, 35, 42], 'LineColor', 'w', 'LineWidth', 1.15);
        clabel(C, hC, 'FontSize', 8.5, 'Color', 'w', 'FontName', sty.fontName, 'LabelSpacing', 240);
    else
        imagesc(ax, xvec, yvec, Z);
        set(ax, 'YDir', 'normal');
        colormap(ax, sty.cmapName);
        if ~isempty(Zpct)
            [C, hC] = contour(ax, xvec, yvec, Zpct, [10, 20, 30, 40, 50, 60], 'LineColor', 'w', 'LineStyle', '--', 'LineWidth', 1.15);
            clabel(C, hC, 'FontSize', 8.5, 'Color', 'w', 'FontName', sty.fontName, 'LabelSpacing', 240);
        end
    end

    % CRITICAL: lock color limits to Z AFTER contour calls so contour levels never stretch colorbar!
    clim(ax, [c_lo, c_hi]);

    % Mark nominal benchmark parameter point
    plot(ax, x_nom, y_nom, 'p', 'MarkerSize', 11.5, 'MarkerFaceColor', sty.col.vermil, ...
        'MarkerEdgeColor', 'w', 'LineWidth', 1.0);
    hold(ax, 'off');

    xlim(ax, [xvec(1), xvec(end)]);
    ylim(ax, [yvec(1), yvec(end)]);
    xlabel(ax, xlbl, 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax, ylbl, 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax, ttl, 'FontSize', sty.fsTitle - 0.5, 'FontWeight', 'bold');
    sty.style_ax(ax, false);
    set(ax, 'XGrid', 'off', 'YGrid', 'off');
    cb = colorbar(ax);
    sty.style_cb(cb, cbLbl);
end
