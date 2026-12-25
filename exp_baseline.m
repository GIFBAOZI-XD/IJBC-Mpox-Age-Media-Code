function res = exp_baseline(cfg, sty)
% EXP_BASELINE Same-parameter baseline comparison against Introduction models (R2-v).
%
% Evaluates our decoupled age-structured delay-media SEIQRM model alongside the two
% foundational models cited in Section 1 under identical parameters & initial conditions:
%   1) Our Full Decoupled SEIQRM : Age-structured delay tau > 0 + Media k > 0 (eta = 0)
%   2) Cao et al. (2021)         : Age-structured delay tau > 0, NO media (k = 0),
%                                  matched recruitment Upsilon and total exit rate mu_I
%   3) Chang et al. (2020), eta=0: Immediate-infection media ODE (no incubation delay),
%                                  matched (Upsilon, d, delta, k, p, rho, mu_I), eta = 0
%   4) Chang et al. (2020), eta>0: Same media ODE WITH behavioral relapse eta*S_m -> S
%                                  (tested at eta = 0.02 and eta = 0.05 to quantify
%                                   ADR-001 relapse sensitivity)
%
% Dual-scale evaluation:
%   - Hopf benchmark (tau = 32.5): Hopf existence, endemic I*, peak I_max, cycle amplitude/period
%   - Clade IIb acute outbreak (R0 = 1.80, days): Peak prevalence, peak timing, cumulative incidence,
%     and behavioral-relapse impact
%
% Output written to results/figures/fig_baseline_comparison.{eps,png}.

if nargin < 1 || isempty(cfg), cfg = config_params('all'); end
if nargin < 2 || isempty(sty), sty = plot_cfg();           end

fn  = cfg.fn;
res = struct();

fprintf('\n======================================================================\n');
fprintf('  EXPERIMENT 3 (R2-v): SAME-PARAMETER BASELINE COMPARISON\n');
fprintf('  (Full SEIQRM vs Cao et al. 2021 vs Chang et al. 2020 [eta=0, >0])\n');
fprintf('======================================================================\n');

%% ===================== 1) Hopf Benchmark Comparison (tau = 32.5) =====================
pH = cfg.hopf_osc;
icH = fn.make_ee_perturbed_ic(pH, pH.tau, 0.02);
tH  = linspace(0, 1200, 2401).';

% Critical Hopf thresholds for each model structure
[tau0_full, ~] = fn.find_hopf_tau0_true(pH, 120.0, 800);
pCao_H = pH; pCao_H.k = 0.0;
[tau0_cao, ~]  = fn.find_hopf_tau0_true(pCao_H, 135.0, 1000); % Cao et al. 2021 (k=0)

optH = struct('Tend', 1200.0, 'Amax', pH.Amax, 'RelTol', 1e-7, 'AbsTol', 1e-9, 'tEval', tH);

% Run 5 models on identical parameters & initial conditions
opt_f = optH; opt_f.solver = 'dde';
sH_full = solve_age_pde(pH, icH, opt_f);

sH_cao  = solve_age_pde(pCao_H, icH, opt_f);

opt_ch = optH; opt_ch.solver = 'ode_sir_media';
pCh0_H = pH; pCh0_H.eta = 0.0;
sH_ch0 = solve_age_pde(pCh0_H, icH, opt_ch);

pCh2_H = pH; pCh2_H.eta = 0.02;
sH_ch2 = solve_age_pde(pCh2_H, icH, opt_ch);

pCh5_H = pH; pCh5_H.eta = 0.05;
sH_ch5 = solve_age_pde(pCh5_H, icH, opt_ch);

hopf_rows = { ...
    summarize_hopf('Full SEIQRM (Ours)',          sH_full, tau0_full, 800.0), ...
    summarize_hopf('Cao et al. (2021) [k=0]',     sH_cao,  tau0_cao,  800.0), ...
    summarize_hopf('Chang et al. (2020) [eta=0]', sH_ch0,  NaN,       800.0), ...
    summarize_hopf('Chang (2020) [eta=0.02]',     sH_ch2,  NaN,       800.0), ...
    summarize_hopf('Chang (2020) [eta=0.05]',     sH_ch5,  NaN,       800.0)};

fprintf('\n  --- Hopf Benchmark (tau = 32.5) ---\n');
fprintf('  %-30s | %9s | %9s | %9s | %9s | %8s\n', 'Model', 'tau_0', 'I_peak', 'I_mean', 'TailAmp', 'Period');
for i = 1:numel(hopf_rows)
    r = hopf_rows{i};
    fprintf('  %-30s | %9.4f | %9.4f | %9.4f | %9.4e | %8.2f\n', ...
        r.name, r.tau0, r.I_peak, r.I_tail_mean, r.tail_amp, r.period);
end

%% ===================== 2) Clade IIb Acute Outbreak Comparison =====================
pC = cfg.clade2b;
tC = linspace(0, 320, 1281).';
optC = struct('Tend', 320.0, 'Amax', pC.Amax, 'RelTol', 1e-7, 'AbsTol', 1e-9, 'tEval', tC);

opt_fc = optC; opt_fc.solver = 'dde';
sC_full = solve_age_pde(pC, pC.ic, opt_fc);

pCao_C = pC; pCao_C.k = 0.0;
sC_cao = solve_age_pde(pCao_C, pC.ic, opt_fc);

opt_cc = optC; opt_cc.solver = 'ode_sir_media';
pCh0_C = pC; pCh0_C.eta = 0.0;
sC_ch0 = solve_age_pde(pCh0_C, pC.ic, opt_cc);

pCh2_C = pC; pCh2_C.eta = 0.02;
sC_ch2 = solve_age_pde(pCh2_C, pC.ic, opt_cc);

pCh5_C = pC; pCh5_C.eta = 0.05;
sC_ch5 = solve_age_pde(pCh5_C, pC.ic, opt_cc);

c2b_rows = { ...
    summarize_outbreak('Full SEIQRM (Ours)',          sC_full), ...
    summarize_outbreak('Cao et al. (2021) [k=0]',     sC_cao), ...
    summarize_outbreak('Chang et al. (2020) [eta=0]', sC_ch0), ...
    summarize_outbreak('Chang (2020) [eta=0.02]',     sC_ch2), ...
    summarize_outbreak('Chang (2020) [eta=0.05]',     sC_ch5)};

refC = c2b_rows{1};
fprintf('\n  --- Clade IIb Acute Outbreak (R0 = 1.80, days) ---\n');
fprintf('  %-30s | %9s | %8s | %8s | %9s | %8s | %8s\n', ...
    'Model', 'I_peak%', 'dPeak%', 't_peak', 'CumInc%', 'dCum%', 'Sm_end%');
for i = 1:numel(c2b_rows)
    r = c2b_rows{i};
    r.dPeak_pct = 100.0 * (r.I_peak  - refC.I_peak)  / refC.I_peak;
    r.dCum_pct  = 100.0 * (r.cum_inc - refC.cum_inc) / refC.cum_inc;
    r.dt_peak   = r.t_peak - refC.t_peak;
    c2b_rows{i} = r;
    fprintf('  %-30s | %8.3f%% | %+7.1f%% | %7.1fd | %8.2f%% | %+7.1f%% | %7.2f%%\n', ...
        r.name, 100*r.I_peak, r.dPeak_pct, r.t_peak, 100*r.cum_inc, r.dCum_pct, 100*r.Sm_end);
end

%% ===================== 3) Plot Clean 1x2 Baseline Comparison Figure =====================
plot_baseline_figure(tH, sH_full, sH_cao, sH_ch0, sH_ch2, sH_ch5, ...
                     tC, sC_full, sC_cao, sC_ch0, sC_ch2, sC_ch5, sty);

res.hopf    = hopf_rows;
res.clade2b = c2b_rows;

end

%% ===================== Helpers =====================

function r = summarize_hopf(name, sol, tau0, tTail)
    mask = (sol.t >= tTail);
    tw = sol.t(mask); yw = sol.I(mask);
    r = struct('name', name, 'tau0', tau0, 'I_peak', max(sol.I), ...
               'I_tail_mean', mean(yw), 'tail_amp', max(yw) - min(yw), ...
               'I_end', sol.I(end), 'Sm_end', sol.Sm(end), 'cum_inc', sol.cum_inc(end));
    % Only classify as sustained limit cycle when relative amplitude > 1% of mean AND non-decaying
    mid = floor(numel(yw) / 2);
    amp1 = max(yw(1:mid)) - min(yw(1:mid));
    amp2 = max(yw(mid+1:end)) - min(yw(mid+1:end));
    isSustained = (r.tail_amp / max(r.I_tail_mean, 1e-12) > 1e-2) && (amp2 >= 0.85 * amp1);
    if isSustained
        pk = find(yw(2:end-1) > yw(1:end-2) & yw(2:end-1) >= yw(3:end)) + 1;
        pk = pk(yw(pk) > 0.5*(max(yw)+min(yw)));
        if numel(pk) >= 2
            r.period = mean(diff(tw(pk)));
        else
            r.period = NaN;
        end
    else
        r.period = NaN;
    end
end

function r = summarize_outbreak(name, sol)
    [pk, idx] = max(sol.I);
    r = struct('name', name, 'I_peak', pk, 't_peak', sol.t(idx), ...
               'cum_inc', sol.cum_inc(end), 'Sm_end', sol.Sm(end), 'S_end', sol.S(end));
end

function plot_baseline_figure(tH, sHf, sHcao, sHch0, sHch2, sHch5, ...
                              tC, sCf, sCcao, sCch0, sCch2, sCch5, sty)
    fig = sty.new_fig([1140, 460]);
    tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % --- Panel (a): Hopf Benchmark Trajectories (tau = 32.5), all solid lines ---
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');
    plot(ax1, tH, sHf.I,   '-', 'Color', sty.col.blue,   'LineWidth', 2.4, 'DisplayName', 'Full SEIQRM (Ours)');
    plot(ax1, tH, sHcao.I, '-', 'Color', sty.col.vermil, 'LineWidth', 2.0, 'DisplayName', 'Cao et al. (2021) [k=0]');
    plot(ax1, tH, sHch0.I, '-', 'Color', sty.col.green,  'LineWidth', 1.9, 'DisplayName', 'Chang et al. (2020) [\eta=0]');
    plot(ax1, tH, sHch2.I, '-', 'Color', sty.col.sky,    'LineWidth', 1.9, 'DisplayName', 'Chang (2020) [\eta=0.02]');
    plot(ax1, tH, sHch5.I, '-', 'Color', sty.col.purple, 'LineWidth', 1.9, 'DisplayName', 'Chang (2020) [\eta=0.05]');
    hold(ax1, 'off');
    xlabel(ax1, 'Time $t$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax1, 'Infectious density $I(t)$', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax1, '(a) Hopf Benchmark (\tau = 32.5)', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    xlim(ax1, [0, 1200]);
    ylim(ax1, [0, 6.8]);
    sty.style_ax(ax1, false);
    sty.style_legend(legend(ax1, 'Location', 'northeast'));

    % --- Panel (b): Clade IIb Acute Outbreak Trajectories, all solid lines ---
    ax2 = nexttile(tl, 2);
    hold(ax2, 'on');
    plot(ax2, tC, 100*sCf.I,   '-', 'Color', sty.col.blue,   'LineWidth', 2.4, 'DisplayName', 'Full SEIQRM (Ours)');
    plot(ax2, tC, 100*sCcao.I, '-', 'Color', sty.col.vermil, 'LineWidth', 2.0, 'DisplayName', 'Cao et al. (2021) [k=0]');
    plot(ax2, tC, 100*sCch0.I, '-', 'Color', sty.col.green,  'LineWidth', 1.9, 'DisplayName', 'Chang et al. (2020) [\eta=0]');
    plot(ax2, tC, 100*sCch2.I, '-', 'Color', sty.col.sky,    'LineWidth', 1.9, 'DisplayName', 'Chang (2020) [\eta=0.02 /d]');
    plot(ax2, tC, 100*sCch5.I, '-', 'Color', sty.col.purple, 'LineWidth', 1.9, 'DisplayName', 'Chang (2020) [\eta=0.05 /d]');
    hold(ax2, 'off');
    xlabel(ax2, 'Time $t$ (days)', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    ylabel(ax2, 'Active infectious prevalence $I(t)$ (\%)', 'Interpreter', 'latex', 'FontSize', sty.fsLabel);
    title(ax2, '(b) Clade IIb Outbreak (R_0 = 1.80)', 'FontSize', sty.fsTitle, 'FontWeight', 'bold');
    xlim(ax2, [0, 320]);
    ylim(ax2, [0, 9.6]);
    sty.style_ax(ax2, false);
    sty.style_legend(legend(ax2, 'Location', 'northeast'));

    % Inset zoom placed cleanly in open white space well below northeast legend and above curves
    drawnow;
    p1 = ax1.Position;
    axIn = axes(fig, 'Position', [p1(1) + 0.24*p1(3), p1(2) + 0.22*p1(4), 0.62*p1(3), 0.30*p1(4)]);
    hold(axIn, 'on');
    mz = (tH >= 700);
    plot(axIn, tH(mz), sHf.I(mz),   '-', 'Color', sty.col.blue,  'LineWidth', 1.8);
    plot(axIn, tH(mz), sHch0.I(mz), '-', 'Color', sty.col.green, 'LineWidth', 1.5);
    hold(axIn, 'off');
    xlim(axIn, [700, 1200]);
    xticks(axIn, [700, 850, 1000, 1150]);
    ylim(axIn, [min(sHf.I(mz))*0.82, max([sHf.I(mz); sHch0.I(mz)])*1.08]);
    yticks(axIn, [0.10, 0.16, 0.22]);
    title(axIn, 'Zoom: Full Hopf vs Chang (\eta=0)', 'FontSize', 8.5, 'FontWeight', 'normal');
    sty.style_ax(axIn, false);
    set(axIn, 'FontSize', 8.0, 'Color', [1 1 1], 'TickDir', 'in');

    sty.export_fig(fig, 'fig_baseline_comparison', false);
    close(fig);
end
