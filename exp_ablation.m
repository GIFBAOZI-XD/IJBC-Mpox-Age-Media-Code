function res = exp_ablation(cfg, sty)
% EXP_ABLATION Mechanism-ablation study replicating Yang et al. (2023) Fig. 3 (R2-iii).
%
% Overlays 4 nested model variants on identical axes, parameters, and initial conditions
% with LHS +/-10% parameter-perturbation +/-1*sigma confidence bands (rng(2026,'twister')):
%   (a) Full decoupled SEIQRM (age-structured delay tau > 0 + media k > 0)
%   (b) No-delay model        (tau = 0, media k > 0 retained)
%   (c) No-media model        (k = 0, age-structured delay tau > 0 retained)
%   (d) Mean-matched ODE      (memoryless exposed ODE with iota_eff = iota/(1 + iota*tau)
%                              preserving exact mean incubation tau + 1/iota, media k > 0)
%
% Dual-scale coverage -> combined 1x2 figure fig_ablation_combined.{eps,png}:
%   (a) Post-Hopf theoretical benchmark (tau = 32.5 > tau_0)
%   (b) Clade IIb literature-anchored acute outbreak (R0 = 1.80, days)

if nargin < 1 || isempty(cfg), cfg = config_params('all'); end
if nargin < 2 || isempty(sty), sty = plot_cfg();           end

rng(2026, 'twister');
fn  = cfg.fn;
res = struct();

fprintf('\n======================================================================\n');
fprintf('  EXPERIMENT 1 (R2-iii): MECHANISM ABLATION + LHS +/-1*SIGMA BANDS\n');
fprintf('======================================================================\n');

%% ===================== 1) Hopf Theoretical Benchmark (tau=10 & tau=32.5) =====================
N_lhs_hopf = 80;
pert_frac  = 0.10;  % +/-10% uniform LHS parameter perturbation
pnames_h   = {'delta', 'k', 'p', 'rho', 'iota', 'gamma1', 'q'};

% --- 1A) Stable delay regime (tau = 10) ---
fprintf('[Ablation 1A] Hopf benchmark stable regime (tau = 10, N_LHS = %d)...\n', N_lhs_hopf);
pH10 = cfg.hopf_stable;
ic10 = fn.make_ee_perturbed_ic(pH10, pH10.tau, 0.02);
t10  = linspace(0, 300, 601).';
ab_h10 = run_four_model_ablation(pH10, ic10, t10, pnames_h, N_lhs_hopf, pert_frac, 200.0);

% --- 1B) Post-Hopf oscillatory regime (tau = 32.5) ---
fprintf('[Ablation 1B] Hopf benchmark periodic regime (tau = 32.5, N_LHS = %d)...\n', N_lhs_hopf);
pH32 = cfg.hopf_osc;
ic32 = fn.make_ee_perturbed_ic(pH32, pH32.tau, 0.02);
t32  = linspace(0, 1200, 1201).';
ab_h32 = run_four_model_ablation(pH32, ic32, t32, pnames_h, N_lhs_hopf, pert_frac, 800.0);

print_ablation_table('Hopf Stable (tau=10)', ab_h10);
print_ablation_table('Hopf Oscillatory (tau=32.5)', ab_h32);

res.hopf_stable = ab_h10;
res.hopf_osc    = ab_h32;

%% ===================== 2) Clade IIb Literature-Anchored Acute Outbreak =====================
N_lhs_c2b = 100;
pnames_c  = {'delta', 'k', 'p', 'rho', 'iota', 'gamma1', 'q', 'tau'};
fprintf('[Ablation 2] Clade IIb acute outbreak (R0 = 1.80, mean inc = 8.5 d, N_LHS = %d)...\n', N_lhs_c2b);
pC  = cfg.clade2b;
tC  = linspace(0, 320, 641).';
ab_c2b = run_four_model_ablation(pC, pC.ic, tC, pnames_c, N_lhs_c2b, pert_frac, 260.0);

print_ablation_table('Clade IIb Acute Outbreak (days)', ab_c2b);
plot_ablation_combined(ab_h32, ab_c2b, sty);

res.clade2b = ab_c2b;

end

%% ===================== Core 4-Model + LHS Band Engine =====================

function ab = run_four_model_ablation(par_nom, ic_common, tGrid, pnames, N_lhs, pert_frac, tTail)
    Tend = tGrid(end);
    Amax = par_nom.Amax;

    keys   = {'full', 'nodelay', 'nomedia', 'ode_mean'};
    labels = { ...
        'Full SEIQRM (delay + media)', ...
        'No delay (\tau = 0)', ...
        'No media (k = 0)', ...
        'Mean-matched ODE (no age structure)'};

    U = lhs_unit(N_lhs, numel(pnames));
    scale_mat = (1.0 - pert_frac) + 2.0 * pert_frac * U; % Uniform in [1-pert, 1+pert]

    models = struct();
    for m = 1:4
        key = keys{m};
        % Nominal trajectory
        snom = solve_variant(key, par_nom, ic_common, Tend, Amax, tGrid);

        % LHS ensemble
        I_ens   = zeros(numel(tGrid), N_lhs);
        Cum_ens = zeros(numel(tGrid), N_lhs);
        pk_ens  = zeros(N_lhs, 1);
        tpk_ens = zeros(N_lhs, 1);
        cum_ens = zeros(N_lhs, 1);
        amp_ens = zeros(N_lhs, 1);

        tailMask = (tGrid >= tTail);

        for s = 1:N_lhs
            ps = par_nom;
            for j = 1:numel(pnames)
                ps.(pnames{j}) = par_nom.(pnames{j}) * scale_mat(s, j);
            end
            ss = solve_variant(key, ps, ic_common, Tend, Amax, tGrid);
            I_ens(:, s)   = ss.I;
            Cum_ens(:, s) = ss.cum_inc;
            [pk_ens(s), idx_s] = max(ss.I);
            tpk_ens(s) = tGrid(idx_s);
            cum_ens(s) = ss.cum_inc(end);
            amp_ens(s) = max(ss.I(tailMask)) - min(ss.I(tailMask));
        end

        [I_pk, idx_pk] = max(snom.I);
        t_pk           = tGrid(idx_pk);
        cum_tot        = snom.cum_inc(end);
        tail_amp       = max(snom.I(tailMask)) - min(snom.I(tailMask));
        I_end          = snom.I(end);
        Sm_end         = snom.Sm(end);

        models.(key) = struct( ...
            'label',       labels{m}, ...
            'I_nom',       snom.I, ...
            'Cum_nom',     snom.cum_inc, ...
            'I_mean',      mean(I_ens, 2), ...
            'I_sd',        std(I_ens, 0, 2), ...
            'Cum_mean',    mean(Cum_ens, 2), ...
            'Cum_sd',      std(Cum_ens, 0, 2), ...
            'I_peak',      I_pk, ...
            'I_peak_sd',   std(pk_ens), ...
            't_peak',      t_pk, ...
            't_peak_sd',   std(tpk_ens), ...
            'cum_inc',     cum_tot, ...
            'cum_inc_sd',  std(cum_ens), ...
            'tail_amp',    tail_amp, ...
            'tail_amp_sd', std(amp_ens), ...
            'I_end',       I_end, ...
            'Sm_end',      Sm_end);
    end

    % Compute exact percentage shifts relative to Full SEIQRM
    ref = models.full;
    for m = 1:4
        key = keys{m};
        mm  = models.(key);
        mm.dPeak_pct = 100.0 * (mm.I_peak  - ref.I_peak)  / max(ref.I_peak,  1e-12);
        mm.dCum_pct  = 100.0 * (mm.cum_inc - ref.cum_inc) / max(ref.cum_inc, 1e-12);
        mm.dtPeak    = mm.t_peak - ref.t_peak;
        models.(key) = mm;
    end

    ab = struct('t', tGrid, 'keys', {keys}, 'models', models, ...
                'N_lhs', N_lhs, 'pert_frac', pert_frac, 'tTail', tTail);
end

function sol = solve_variant(key, par, ic, Tend, Amax, tGrid)
    opt = struct('Tend', Tend, 'Amax', Amax, 'RelTol', 1e-6, 'AbsTol', 1e-8, 'tEval', tGrid);
    switch key
        case 'full'
            opt.solver = 'dde';
            sol = solve_age_pde(par, ic, opt);
        case 'nodelay'
            p2 = par; p2.tau = 0.0;
            opt.solver = 'ode_nodelay';
            sol = solve_age_pde(p2, ic, opt);
        case 'nomedia'
            p2 = par; p2.k = 0.0;
            opt.solver = 'dde';
            sol = solve_age_pde(p2, ic, opt);
        case 'ode_mean'
            opt.solver = 'ode_mean';
            sol = solve_age_pde(par, ic, opt);
        otherwise
            error('Unknown ablation variant: %s', key);
    end
end

function U = lhs_unit(N, D)
% LHS_UNIT Pure-MATLAB Latin Hypercube Sampler on [0,1]^D (zero toolbox dependencies).
    U = zeros(N, D);
    for j = 1:D
        perm = randperm(N).';
        U(:, j) = (perm - rand(N, 1)) / N;
    end
end

function print_ablation_table(tag, ab)
    fprintf('\n  --- Ablation Summary: %s ---\n', tag);
    fprintf('  %-36s | %10s | %8s | %10s | %9s | %10s\n', ...
        'Model Variant', 'I_peak', 'dPeak%', 'CumInc', 'dCum%', 'TailAmp');
    for m = 1:4
        k  = ab.keys{m};
        mm = ab.models.(k);
        fprintf('  %-36s | %10.5f | %+7.1f%% | %10.4f | %+8.1f%% | %10.4e\n', ...
            mm.label, mm.I_peak, mm.dPeak_pct, mm.cum_inc, mm.dCum_pct, mm.tail_amp);
    end
end

%% ===================== Publication Plot (Combined 1x2) =====================

function plot_ablation_combined(ab32, ab_c2b, sty)
    fig = sty.new_fig([1140, 460]);
    tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    cols = {sty.col.blue, sty.col.green, sty.col.vermil, sty.col.purple};
    lss  = {'-', '--', '-.', ':'};
    lws  = [2.2, 1.8, 1.8, 2.0];

    % --- Panel (a): Post-Hopf periodic regime tau = 32.5 ---
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');
    for m = [3, 4, 2, 1]
        k  = ab32.keys{m};
        mm = ab32.models.(k);
        draw_band(ax1, ab32.t, mm.I_nom, mm.I_sd, sty.blend_white(cols{m}, 0.16));
    end
    for m = 1:4
        k  = ab32.keys{m};
        mm = ab32.models.(k);
        plot(ax1, ab32.t, mm.I_nom, lss{m}, 'Color', cols{m}, 'LineWidth', lws(m), ...
            'DisplayName', mm.label);
    end
    hold(ax1, 'off');
    xlabel(ax1, 'Time $t$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax1, 'Infectious density $I(t)$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax1, '(a) Post-Hopf Regime (\tau = 32.5 > \tau_0)', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    xlim(ax1, [0, 1200]);
    ymax_a = 1.05;
    ylim(ax1, [0, ymax_a]);
    text(ax1, 52, 0.98, '\leftarrow \tau=0 initial spike (2.82)', ...
        'FontSize', 9, 'Color', sty.col.green, 'FontWeight', 'bold');
    sty.style_ax(ax1, false);
    set(ax1, 'Layer', 'bottom');

    % --- Panel (b): Clade IIb Acute Wave (R_0 = 1.80) ---
    pct = 100.0;
    ax2 = nexttile(tl, 2);
    hold(ax2, 'on');
    for m = [3, 4, 2, 1]
        k  = ab_c2b.keys{m};
        mm = ab_c2b.models.(k);
        draw_band(ax2, ab_c2b.t, pct*mm.I_nom, pct*mm.I_sd, sty.blend_white(cols{m}, 0.16));
    end
    for m = 1:4
        k  = ab_c2b.keys{m};
        mm = ab_c2b.models.(k);
        plot(ax2, ab_c2b.t, pct*mm.I_nom, lss{m}, 'Color', cols{m}, 'LineWidth', lws(m), ...
            'DisplayName', mm.label);
    end
    hold(ax2, 'off');
    xlabel(ax2, 'Time $t$ (days)', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax2, 'Active infectious prevalence $I(t)$ (\%)', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax2, '(b) Clade IIb Acute Wave (R_0 = 1.80)', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    xlim(ax2, [0, 320]);
    ymax_c1 = 9.8;
    ylim(ax2, [0, ymax_c1]);
    txt1 = sprintf('Peak vs Full (%.2f%%):\n  No media: %+.1f%% (%.2f%%)\n  No delay: %+.1f%% (\\Deltat=%+.1fd)\n  Mean ODE: %+.1f%% (\\Deltat=%+.1fd)', ...
        pct*ab_c2b.models.full.I_peak, ...
        ab_c2b.models.nomedia.dPeak_pct, pct*ab_c2b.models.nomedia.I_peak, ...
        ab_c2b.models.nodelay.dPeak_pct, ab_c2b.models.nodelay.dtPeak, ...
        ab_c2b.models.ode_mean.dPeak_pct, ab_c2b.models.ode_mean.dtPeak);
    text(ax2, 208, 8.25, txt1, ...
        'FontSize', 8.5, 'BackgroundColor', [1 1 1], 'EdgeColor', [0.80 0.80 0.80], 'Margin', 4);
    sty.style_ax(ax2, false);
    set(ax2, 'Layer', 'bottom');
    sty.style_legend(legend(ax2, 'Location', 'northwest'));

    % Force layout computation so inset positions strictly inside ax1 open upper-right space
    drawnow;
    p1 = ax1.Position;
    axIn = axes(fig, 'Position', [p1(1) + 0.41*p1(3), p1(2) + 0.62*p1(4), 0.53*p1(3), 0.29*p1(4)]);
    hold(axIn, 'on');
    maskZ = (ab32.t >= 700);
    for m = [4, 2, 1]
        k  = ab32.keys{m};
        mm = ab32.models.(k);
        plot(axIn, ab32.t(maskZ), mm.I_nom(maskZ), lss{m}, 'Color', cols{m}, 'LineWidth', 1.6);
    end
    hold(axIn, 'off');
    xlim(axIn, [700, 1200]);
    xticks(axIn, [700, 850, 1000, 1150]);
    yl_z = [min(ab32.models.full.I_nom(maskZ))*0.85, max([ab32.models.full.I_nom(maskZ); ab32.models.nodelay.I_nom(maskZ); ab32.models.ode_mean.I_nom(maskZ)])*1.08];
    ylim(axIn, yl_z);
    yticks(axIn, [0.10, 0.16, 0.22]);
    title(axIn, 'Zoom: Limit Cycle vs Stable ODE', 'FontSize', 8.5, 'FontWeight', 'normal');
    sty.style_ax(axIn, false);
    set(axIn, 'FontSize', 8.0, 'Color', [1 1 1], 'TickDir', 'in');

    sty.export_fig(fig, 'fig_ablation_combined', false);
    close(fig);
end

function draw_band(ax, t, mu, sd, fillRGB)
    lo = max(mu - sd, 0.0);
    hi = mu + sd;
    fill(ax, [t; flipud(t)], [lo; flipud(hi)], fillRGB, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
end
