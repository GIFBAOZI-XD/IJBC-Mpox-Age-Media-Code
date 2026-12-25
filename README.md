# Age-Structured Mpox SEIQRM Model with Delay and Media Effect — Pure-MATLAB Reproduction Suite

This repository provides a self-contained, deterministic, non-interactive **pure MATLAB** reproduction package for the manuscript:

> **Stability and Hopf Bifurcation of an Age-structured Mpox model with Media Effect**  
> Zhipeng Deng, Hairong Lian, Zhaohai Ma\*, and Na Shi  
> *International Journal of Bifurcation and Chaos* (Manuscript ID: **IJBC-D-26-00572**)

---

## 1. Software & Environment Requirements

- **Tested MATLAB Version**: MATLAB R2023a (`9.14.0.2206163`) on Windows 11 (compatible with R2020b+ supporting `tiledlayout` and `exportgraphics`).
- **Required Toolboxes**: **None (Base MATLAB only)**. All numerical solvers (`ode45`, `dde23`, characteristic/upwind age-structured PDE), Latin Hypercube Sampling (LHS), empirical quantiles, and Partial Rank Correlation Coefficients (PRCC) are implemented strictly in Base MATLAB with zero external toolbox or third-party dependencies.
  - *Optional*: MATLAB Symbolic Math Toolbox is only required to re-run the two independent symbolic proof verification scripts under [`symbolic_checks/`](./symbolic_checks/).
- **Determinism**: All stochastic sensitivity and uncertainty ensembles fix `rng(2026, 'twister')`.
- **Portability**: Zero hardcoded paths; all outputs resolve relative to the repository root via `fileparts(mfilename('fullpath'))`.

---

## 2. One-Command Full Reproduction

From the repository root (non-interactive batch mode; no GUI windows):

```bash
matlab -batch "run_all"
```

This single command executes all core figure reproductions, automated verification assertions, mechanism ablation experiments, global sensitivity/PRCC analyses, and same-parameter baseline model comparisons, producing:
- **20 publication-grade figure pairs** (vector `.eps` + 600 dpi `.png`) in `results/figures/`
- **Complete auto-generated quantitative summary** in [`results/metrics_summary.md`](./results/metrics_summary.md)

To optionally re-run the independent symbolic proof verification checks (requires Symbolic Math Toolbox):

```bash
matlab -batch "run('symbolic_checks/verify_sm_decouple.m'); run('symbolic_checks/verify_hopf_transversality.m')"
```

---

## 3. Repository Structure

```text
.
├── run_all.m                    # One-command non-interactive entry point executing all simulations & assertions
├── config_params.m              # Parameter definitions for all manuscript regimes + exact analytical helpers
├── plot_cfg.m                   # Unified publication figure styling (Times New Roman, colorblind-safe palette)
├── solve_age_pde.m              # Characteristic/upwind age-PDE solver + exact reduced-DDE cross-verification
├── reproduce_core_figs.m        # Reproduces Figs. 2–6 (DFE, T0/T1 switch map, media k-scan, stable & Hopf EE)
├── exp_ablation.m               # Mechanism ablation with LHS +/-1*sigma bands (Fig. 7)
├── exp_sensitivity.m            # OAT +/-10%/20%, LHS (N=500) 95% CI & global PRCC ranking (Fig. 8)
├── exp_baseline.m               # Same-parameter baseline comparison vs Cao et al. (2021) & Chang et al. (2020) (Fig. 9)
├── symbolic_checks/
│   ├── verify_sm_decouple.m     # Symbolic verification of S_m(t)/Q(t) decoupling invariance
│   └── verify_hopf_transversality.m # Symbolic verification of Lemmas 4–5 (Beretta–Kuang transversality)
├── results/
│   └── metrics_summary.md       # Auto-generated quantitative metrics ledger
├── LICENSE                      # MIT License
└── README.md
```

---

## 4. Figure-to-Script Traceability

| Manuscript Figure | Output Files (`results/figures/`) | Generating Script | Scientific Purpose |
| :--- | :--- | :--- | :--- |
| **Fig. 2** (DFE stability, $\mathcal{R}_0=0.107240$) | `S`, `I`, `Q`, `M`, `E` `.{eps,png}` | `reproduce_core_figs.m` | Global stability of $E^0 = (S^0, 0, I^0, Q^0, M^0)$ |
| **Fig. 3** (Stability switch map) | `T0.{eps,png}` | `reproduce_core_figs.m` | Both positive root branches $\varpi_\pm(\tau)$; first Hopf threshold $\tau_0 = 30.259262$ (`|h| < 1e-10`) and $2\pi$ phase jump |
| **Fig. 4** (Media coverage $k$-scan) | `media_coverage.{eps,png}` | `reproduce_core_figs.m` | Outbreak peak and endemic equilibrium suppression across $k \in [0, 0.8]$ |
| **Fig. 5** (Stable EE, $\tau=10 < \tau_0$) | `SE`, `IE`, `QE`, `ME`, `Es` `.{eps,png}` | `reproduce_core_figs.m` | Local asymptotic stability at $\tau = 10$ ($Q^* = 0.053651$) |
| **Fig. 6** (Hopf limit cycle, $\tau=32.5$) | `PS`, `PI`, `PQ`, `PM`, `PE` `.{eps,png}` | `reproduce_core_figs.m` | Sustained periodic oscillations around $E^*$ ($Q^* = 0.032551$, $T_{\mathrm{osc}} \approx 33.24$) |
| **Fig. 7** (Mechanism ablation) | `fig_ablation_combined.{eps,png}` | `exp_ablation.m` | 4-model ablation (Full / $\tau=0$ / $k=0$ / Mean-matched ODE) with LHS $\pm 1\sigma$ bands |
| **Fig. 8** (Sensitivity & PRCC) | `fig_sensitivity_prcc_tau0.{eps,png}` | `exp_sensitivity.m` | OAT $\pm 10\%/\pm 20\%$ tornado, global LHS ($N=500$) 95% CI of $\tau_0$, and global PRCC ranking |
| **Fig. 9** (Baseline comparisons) | `fig_baseline_comparison.{eps,png}` | `exp_baseline.m` | Same-parameter comparison vs Cao et al. (2021) ($k=0$) & Chang et al. (2020) ($\eta=0, 0.02, 0.05$) |

---

## 5. Automated Verification Assertions in `run_all.m`

1. Exact basic reproduction numbers: DFE $\mathcal{R}_0 = 0.107240$ and Endemic $\mathcal{R}_0(\tau=10) = 12.725370$.
2. Exact first Hopf threshold $\tau_0 = 30.259262$ on branch $\varpi_+$ with $|h(\mathrm{i}\varpi_+, \tau_0)| < 10^{-10}$, $F'(\varsigma_+) > 0$, and $\mathrm{d}T_0^+/\mathrm{d}\tau > 0$.
3. Decoupled quarantined equilibria $Q^*(\tau=10) = 0.053651$ and $Q^*(\tau=32.5) = 0.032551$, plus invariance of $\tau_0$ to $\gamma_2$ and $\nu_2$.
4. Automated cross-verification of the characteristic/upwind age-structured PDE solver (`solve_age_pde.m`) against the exact reduced DDE (`dde23`) across DFE, stable EE, and oscillatory Hopf regimes.
5. Non-empty export check for all 20 figure pairs (`.eps` and `.png`) and `results/metrics_summary.md`.
