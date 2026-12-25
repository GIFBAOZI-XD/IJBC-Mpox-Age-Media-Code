function cfg = config_params(scenario)
% CONFIG_PARAMS Single source of truth for all model parameters and analytical helpers.
%
% Notation strictly matches the submitted & revised IJBC-D-26-00572 manuscript
% (decoupled S-S_m-E-I-Q-R-M system with Assumption 5.1 step progression rate):
%   Upsilon : susceptible recruitment rate
%   d       : natural mortality rate
%   delta   : effective contact/transmission rate
%   k       : media-induced preventive protection rate (S -> S_m)
%   iota    : post-delay exposed-to-infectious progression rate for a >= tau
%   tau     : minimum incubation delay threshold (iota(a) = 0 for 0 <= a < tau)
%   gamma1  : recovery rate of infectious individuals I(t)
%   gamma2  : recovery rate of quarantined infected individuals Q(t)
%   nu1     : disease-induced mortality rate of infectious individuals I(t)
%   nu2     : disease-induced mortality rate of quarantined infected individuals Q(t)
%   q       : diagnosis/isolation rate of infectious individuals (I -> Q)
%   p       : media reporting intensity generated per infectious individual
%   rho     : media dissipation/waning rate
%   eta     : optional behavioral relapse rate (S_m -> S); 0 in decoupled main model
%
% Usage:
%   cfg = config_params();                 % returns all scenarios + helper handles cfg.fn
%   par = config_params('dfe');            % returns a single scenario struct
%   par = config_params('hopf_stable');    % tau = 10 < tau_0_true
%   par = config_params('hopf_osc');       % tau = 32.5 > tau_0_true
%   par = config_params('media_manuscript');
%   par = config_params('media_legacy');
%   par = config_params('clade2b');
%
% Literature citations anchored to primary published epidemiological and demographic sources.

if nargin < 1 || isempty(scenario)
    scenario = 'all';
end

%% 1) Scenario A: Disease-Free Equilibrium (DFE, Fig. 2, R0 = 0.107240 < 1)
% Dimensionless theoretical benchmark verifying Theorem 4 (global asymptotic stability of E^0).
dfe = struct();
dfe.name    = 'dfe';
dfe.label   = 'DFE Theoretical Benchmark (R_0 < 1)';
dfe.Upsilon = 0.30;   % Susceptible recruitment rate (dimensionless/unit time)
dfe.d       = 0.10;   % Natural mortality rate (1/unit time); S^0 = Upsilon/d = 3.0
dfe.delta   = 0.02;   % Effective transmission rate
dfe.k       = 0.05;   % Media-induced susceptible protection rate
dfe.iota    = 0.80;   % Post-delay progression rate E -> I for a >= tau
dfe.gamma1  = 0.20;   % Recovery rate of I
dfe.gamma2  = 0.15;   % Recovery rate of Q
dfe.nu1     = 0.05;   % Disease mortality rate of I
dfe.nu2     = 0.02;   % Disease mortality rate of Q
dfe.q       = 0.10;   % Isolation rate I -> Q
dfe.p       = 0.30;   % Media coverage generation intensity
dfe.rho     = 0.40;   % Media coverage dissipation rate
dfe.tau     = 1.0;    % Minimum incubation delay threshold
dfe.eta     = 0.0;    % No behavioral relapse in main decoupled model
dfe.Tend    = 150.0;  % Simulation horizon
dfe.Amax    = 30.0;   % Maximum infection-age truncation
dfe.ic      = struct('S0', 6.0, 'I0', 1.50, 'Q0', 0.50, 'M0', 0.30, 'Sm0', 0.0, 'R0_pop', 0.0, ...
                     'E0_fun', @(a) 0.5 * exp(-0.3 * a));

%% 2) Scenario B: Endemic Equilibrium & Hopf Bifurcation Benchmark (Figs. 3, 5, 6)
% Fast-turnover dimensionless theoretical parameter set illustrating delay-induced Hopf bifurcation
% (Theorem 8 / Beretta-Kuang stability switch at true threshold tau_0_true = 30.259262).
hopf = struct();
hopf.name    = 'hopf';
hopf.label   = 'Hopf Theoretical Benchmark (R_0 > 1)';
hopf.Upsilon = 1.00;  % Recruitment rate; S^0 = Upsilon/d = 50.0
hopf.d       = 0.02;  % Natural mortality rate (fast-turnover theoretical scale)
hopf.delta   = 0.26;  % Effective transmission rate
hopf.k       = 0.50;  % Media-induced susceptible protection rate
hopf.iota    = 1.00;  % Post-delay progression rate for a >= tau
hopf.gamma1  = 0.40;  % Recovery rate of I
hopf.gamma2  = 0.55;  % Recovery rate of Q
hopf.nu1     = 0.20;  % Disease mortality rate of I
hopf.nu2     = 0.05;  % Disease mortality rate of Q
hopf.q       = 0.20;  % Isolation rate I -> Q
hopf.p       = 0.23;  % Media reporting intensity
hopf.rho     = 0.10;  % Media dissipation rate
hopf.tau     = 10.0;  % Default delay (overridden in hopf_stable / hopf_osc)
hopf.eta     = 0.0;   % No behavioral relapse in main decoupled model
hopf.Tend    = 1500.0;
hopf.Amax    = 100.0;
hopf.pert    = 0.02;  % Standard 2% equilibrium perturbation for Figs. 5 & 6

hopf_stable       = hopf;
hopf_stable.name  = 'hopf_stable';
hopf_stable.label = 'Hopf Benchmark Stable Regime (tau = 10 < tau_0)';
hopf_stable.tau   = 10.0;

hopf_osc       = hopf;
hopf_osc.name  = 'hopf_osc';
hopf_osc.label = 'Hopf Benchmark Periodic Regime (tau = 32.5 > tau_0)';
hopf_osc.tau   = 32.5;

%% 3) Scenario C: Media Intensity k-Scan (Fig. 4 — Dual Audit of Manuscript vs Legacy Script)
% Manuscript Section 7 prints nu1 = 0.02, q = 0.10; legacy peak_I_k.m coded nu1 = 0.20, q = 0.20.
% Primary figures use the manuscript parameter set; both are audited in metrics_summary.md.
media_ms = struct();
media_ms.name    = 'media_manuscript';
media_ms.label   = 'Media Scan — Manuscript Text Parameters (nu_1=0.02, q=0.10)';
media_ms.Upsilon = 1.00;
media_ms.d       = 0.02;
media_ms.delta   = 0.50;
media_ms.k       = 0.50;   % Swept across k in [0, 0.8]
media_ms.iota    = 1.00;
media_ms.gamma1  = 0.50;
media_ms.gamma2  = 0.15;
media_ms.nu1     = 0.02;   % Manuscript Section 7 text value
media_ms.nu2     = 0.02;
media_ms.q       = 0.10;   % Manuscript Section 7 text value
media_ms.p       = 0.20;
media_ms.rho     = 0.02;
media_ms.tau     = 6.0;
media_ms.eta     = 0.0;
media_ms.k_grid  = linspace(0, 0.8, 81);
media_ms.Tend    = 1500.0;
media_ms.Amax    = 60.0;

media_leg       = media_ms;
media_leg.name  = 'media_legacy';
media_leg.label = 'Media Scan — Legacy peak_I_k.m Audit (nu_1=0.20, q=0.20)';
media_leg.nu1   = 0.20;    % Legacy peak_I_k.m line 19 value (discrepancy audit)
media_leg.q     = 0.20;    % Legacy peak_I_k.m line 20 value (discrepancy audit)

%% 4) Scenario D: Literature-Anchored Clade IIb Mpox Acute Outbreak (Dual-Scale Validation)
% Normalized at-risk population fraction (S^0 = 1.0, time unit = days).
% Every biological constant lies strictly within the OpenAlex-verified ranges in
% Primary literature-anchored parameter ranges:
%   - d       : 1/(77.5*365.25) = 3.5327e-5 /day (Arias et al. 2025, DOI: 10.15620/cdc/174575)
%   - tau     : 5.0 day step floor (Miura et al. 2022, DOI: 10.2807/1560-7917.ES.2022.27.24.2200448)
%   - iota    : 1/3.5 = 0.2857 /day => mean incubation tau + 1/iota = 8.5 days
%               (Diaz Brochero et al. 2025 [7.60 d], Ponce et al. 2024 [8.1 d], Wu et al. 2025 [9.21 d])
%   - gamma1  : 1/21 = 0.04762 /day (WHO 2-4 wk clinical duration; Thornhill et al. 2022 NEJM; Adler et al. 2022)
%   - gamma2  : 1/14 = 0.07143 /day (residual quarantined recovery; Omame et al. 2024 IDM)
%   - nu1,nu2 : 9.066e-5 /day (Americas pooled CFR = 0.19%, Diaz Brochero et al. 2025; Laurenson-Schafer et al. 2023)
%   - q       : 0.05 /day (diagnosis/isolation rate, within [0.05, 0.15]; effective infectious period 1/mu_I = 10.23 d)
%   - rho     : 0.06 /day (media waning half-life 11.6 d; Collinson et al. 2015 PLoS ONE ~0.0469 /day)
%   - R0      : 1.80 (within 2022 Clade IIb range [1.1, 2.5]; Du et al. 2022; Guzzetta et al. 2022)
%   - k, p    : moderate behavioral response yielding ~50% protective adoption (Delaney et al. 2022 MMWR)
clade2b = struct();
clade2b.name    = 'clade2b';
clade2b.label   = 'Clade IIb Literature-Anchored Acute Outbreak (R_0 = 1.80, days)';
clade2b.d       = 1.0 / (77.5 * 365.25);      % 3.5327e-5 /day (US life expectancy 77.5 yr)
clade2b.Upsilon = clade2b.d * 1.0;            % Normalized population fraction S^0 = 1.0
clade2b.tau     = 5.0;                        % Minimum incubation delay floor (days)
clade2b.iota    = 1.0 / 3.5;                  % Post-delay progression rate => mean incubation 8.5 days
clade2b.gamma1  = 1.0 / 21.0;                 % Unquarantined recovery rate (21-day clinical period)
clade2b.gamma2  = 1.0 / 14.0;                 % Quarantined recovery rate (14-day residual period)
cfr_clade2b     = 0.0019;                     % Americas Clade IIb pooled CFR = 0.19%
clade2b.nu1     = (cfr_clade2b / (1.0 - cfr_clade2b)) * (clade2b.gamma1 + clade2b.d);
clade2b.nu2     = clade2b.nu1;                % Quarantined infected disease mortality rate
clade2b.q       = 0.05;                       % Isolation rate (effective community infectious period 10.23 d)
clade2b.rho     = 0.06;                       % Media waning rate (half-life 11.55 days)
clade2b.p       = 0.06;                       % Media reporting scale (dimensionless media unit / day)
clade2b.k       = 0.30;                       % Media-induced protection rate (~53% peak reduction)
clade2b.R0_target = 1.80;                     % Target 2022 Clade IIb basic reproduction number
muI_c           = clade2b.d + clade2b.gamma1 + clade2b.nu1 + clade2b.q;
K0_c            = (clade2b.iota / (clade2b.iota + clade2b.d)) * exp(-clade2b.d * clade2b.tau);
clade2b.delta   = clade2b.R0_target * muI_c / K0_c; % Effective transmission rate yielding exact R0 = 1.80
clade2b.eta     = 0.0;
clade2b.Tend    = 360.0;                      % 360-day acute epidemic wave horizon
clade2b.Amax    = 40.0;                       % Max exposed age truncation (days)
clade2b.ic      = struct('S0', 1.0 - 1e-3, 'I0', 1e-3, 'Q0', 0.0, 'M0', 0.0, 'Sm0', 0.0, 'R0_pop', 0.0, ...
                         'E0_fun', @(a) zeros(size(a)));

%% 5) Assemble Output & Attach Shared Analytical Helper Functions
fn = struct();
fn.eval_R0            = @eval_R0;
fn.eval_EE            = @eval_EE;
fn.eval_Estar_profile = @eval_Estar_profile;
fn.make_ee_perturbed_ic = @make_ee_perturbed_ic;
fn.eval_KL            = @eval_KL;
fn.eval_RH_tau0       = @eval_RH_tau0;
fn.eval_hopf_branch   = @eval_hopf_branch;
fn.find_hopf_all      = @find_hopf_all;
fn.find_hopf_tau0_true = @find_hopf_tau0_true;

switch lower(scenario)
    case 'all'
        cfg = struct();
        cfg.dfe              = dfe;
        cfg.hopf             = hopf;
        cfg.hopf_stable      = hopf_stable;
        cfg.hopf_osc         = hopf_osc;
        cfg.media_manuscript = media_ms;
        cfg.media_legacy     = media_leg;
        cfg.clade2b          = clade2b;
        cfg.fn               = fn;
    case 'dfe'
        cfg = dfe;
    case 'hopf'
        cfg = hopf;
    case 'hopf_stable'
        cfg = hopf_stable;
    case 'hopf_osc'
        cfg = hopf_osc;
    case 'media_manuscript'
        cfg = media_ms;
    case 'media_legacy'
        cfg = media_leg;
    case 'clade2b'
        cfg = clade2b;
    otherwise
        error('config_params:UnknownScenario', 'Unknown scenario name: %s', scenario);
end

end

%% ===================== Shared Analytical Helpers =====================

function [R0, K0, S0, muI] = eval_R0(par, tau_val)
    if nargin < 2 || isempty(tau_val)
        tau_val = par.tau;
    end
    S0  = par.Upsilon / par.d;
    muI = par.d + par.gamma1 + par.nu1 + par.q;
    K0  = (par.iota / (par.iota + par.d)) * exp(-par.d * tau_val);
    R0  = S0 * par.delta * K0 / muI;
end

function ee = eval_EE(par, tau_val)
% EVAL_EE Exact endemic equilibrium of the decoupled S-S_m-E-I-Q-R-M system.
    if nargin < 2 || isempty(tau_val)
        tau_val = par.tau;
    end
    d = par.d; delta = par.delta; k = par.k; p = par.p; rho = par.rho; iota = par.iota;
    [R0, K0, S0, muI] = eval_R0(par, tau_val);
    muQ = d + par.gamma2 + par.nu2;

    ee = struct();
    ee.R0 = R0;
    ee.S0 = S0;
    ee.K0 = K0;
    ee.exists = (R0 > 1.0);

    if ~ee.exists
        ee.S = S0; ee.I = 0; ee.M = 0; ee.Q = 0; ee.Sm = 0; ee.R = 0;
        ee.Q_legacy = 0; ee.E0 = 0; ee.Ebar = 0; ee.E2 = 0;
        return;
    end

    ee.S = muI / (delta * K0);
    if isfield(par, 'eta') && par.eta > 0
        % Exact equilibrium when behavioral relapse eta*S_m -> S is active:
        % S_m* = k*S*M / (d + eta), so net susceptible loss is d*k/(d+eta)*S*M
        zeta = delta + (d / (d + par.eta)) * (k * p / rho);
        ee.I = (par.Upsilon - d * ee.S) / (zeta * ee.S);
        ee.M = (p / rho) * ee.I;
        ee.Sm = (k * ee.S * ee.M) / (d + par.eta);
    else
        zeta = delta + k * p / rho;
        ee.I = (par.Upsilon - d * ee.S) / (zeta * ee.S);
        ee.M = (p / rho) * ee.I;
        ee.Sm = (k * ee.S * ee.M) / d;
    end
    ee.Q        = (par.q * ee.I) / muQ;                            % Decoupled pure infected Q*
    ee.Q_legacy = (par.q * ee.I + k * ee.S * ee.M) / muQ;          % Pre-decoupling legacy Q* (audit only)
    ee.R        = (par.gamma1 * ee.I + par.gamma2 * ee.Q) / d;
    ee.E0       = delta * ee.S * ee.I;
    ee.E2       = ee.E0 * exp(-d * tau_val) / (d + iota);
    ee.Ebar     = ee.E0 * ((1.0 - exp(-d * tau_val)) / d + exp(-d * tau_val) / (d + iota));
end

function E_prof = eval_Estar_profile(par, a, tau_val)
    if nargin < 3 || isempty(tau_val)
        tau_val = par.tau;
    end
    ee = eval_EE(par, tau_val);
    E_prof = zeros(size(a));
    if ~ee.exists
        return;
    end
    mask_pre = (a <= tau_val);
    E_prof(mask_pre)  = ee.E0 * exp(-par.d * a(mask_pre));
    E_prof(~mask_pre) = ee.E0 * exp(-par.d * tau_val) .* exp(-(par.d + par.iota) * (a(~mask_pre) - tau_val));
end

function ic = make_ee_perturbed_ic(par, tau_val, pert)
% MAKE_EE_PERTURBED_IC Standard manuscript Section 7 initial perturbation around E*(tau).
    if nargin < 2 || isempty(tau_val), tau_val = par.tau; end
    if nargin < 3 || isempty(pert),    pert = 0.02;       end
    ee = eval_EE(par, tau_val);
    ic = struct();
    ic.S0     = ee.S  * (1.0 - pert);
    ic.I0     = ee.I  * (1.0 - pert);
    ic.Q0     = ee.Q  * (1.0 - pert);
    ic.M0     = ee.M  * (1.0 - pert);
    ic.Sm0    = ee.Sm * (1.0 - pert);
    ic.R0_pop = ee.R  * (1.0 - pert);
    ic.E0_fun = @(a) eval_Estar_profile(par, a, tau_val) .* (1.0 + 0.30 * exp(-0.05 * a));
end

function [K3, K2, K1, K0, L2, L1, L0] = eval_KL(par, tau_val)
% EVAL_KL Exact coefficients of h(lambda,tau) = Q1(lambda,tau) + Q2(lambda,tau)*exp(-lambda*tau).
    if nargin < 2 || isempty(tau_val), tau_val = par.tau; end
    ee   = eval_EE(par, tau_val);
    d    = par.d;
    iota = par.iota;
    rho  = par.rho;
    muI  = d + par.gamma1 + par.nu1 + par.q;
    U    = par.delta * ee.I + par.k * ee.M;
    P    = conv(conv([1, d + U], [1, rho]), conv([1, d + iota], [1, muI]));
    K3   = P(2); K2 = P(3); K1 = P(4); K0 = P(5);
    cL   = -ee.S * iota * par.delta * exp(-d * tau_val);
    L2   = cL;
    L1   = cL * (d + rho + par.k * ee.M);
    L0   = cL * d * rho;
end

function info = eval_RH_tau0(par)
% EVAL_RH_TAU0 Routh-Hurwitz stability check of E* at tau = 0.
    info = struct('ok', false, 'R0', eval_R0(par, 0.0));
    if info.R0 <= 1.0
        return;
    end
    [K3, K2, K1, K0, L2, L1, L0] = eval_KL(par, 0.0);
    C3 = K3; C2 = K2 + L2; C1 = K1 + L1; C0 = K0 + L0;
    Delta2 = C3 * C2 - C1;
    Delta3 = C1 * Delta2 - (C3^2) * C0;
    info.C3 = C3; info.C2 = C2; info.C1 = C1; info.C0 = C0;
    info.Delta2 = Delta2; info.Delta3 = Delta3;
    info.ok = (C3 > 0) && (C2 > 0) && (C1 > 0) && (C0 > 0) && (Delta2 > 0) && (Delta3 > 0);
end

function diag = eval_hopf_branch(par, tau_val, rIdx, n_idx)
% EVAL_HOPF_BRANCH Evaluate Beretta-Kuang Hopf quantities on positive root branch rIdx (1=varpi_-, 2=varpi_+).
    if nargin < 3 || isempty(rIdx),  rIdx = 2;  end
    if nargin < 4 || isempty(n_idx), n_idx = 0; end

    diag = struct('ok', false, 'tau', tau_val, 'rIdx', rIdx, 'n', n_idx, ...
                  'R0', NaN, 's3', NaN, 's2', NaN, 's1', NaN, 's0', NaN, ...
                  'varsigma_crit', NaN, 'F_crit', NaN, 'vPos', [], ...
                  'varsigma', NaN, 'varpi', NaN, 'Fprime', NaN, ...
                  'theta', NaN, 'Tn', NaN, 'res_h', NaN);

    if ~isfinite(tau_val) || tau_val <= 0
        return;
    end
    R0 = eval_R0(par, tau_val);
    diag.R0 = R0;
    if R0 <= 1.0
        return;
    end

    [K3, K2, K1, K0, L2, L1, L0] = eval_KL(par, tau_val);
    s3 = K3^2 - 2*K2;
    s2 = K2^2 - L2^2 + 2*K0 - 2*K1*K3;
    s1 = K1^2 - L1^2 - 2*K0*K2 + 2*L0*L2;
    s0 = K0^2 - L0^2;
    diag.s3 = s3; diag.s2 = s2; diag.s1 = s1; diag.s0 = s0;

    rc = roots([4, 3*s3, 2*s2, s1]);
    rc = real(rc(abs(imag(rc)) < 1e-10 & real(rc) > 1e-12));
    if ~isempty(rc)
        Fv = rc.^4 + s3*rc.^3 + s2*rc.^2 + s1*rc + s0;
        [diag.F_crit, idx] = min(Fv);
        diag.varsigma_crit = rc(idx);
    end

    rF = roots([1, s3, s2, s1, s0]);
    vPos = sort(real(rF(abs(imag(rF)) < 1e-10 & real(rF) > 1e-12)));
    diag.vPos = vPos(:).';

    if numel(vPos) < rIdx
        return;
    end

    v = vPos(rIdx);
    w = sqrt(v);
    iw = 1i * w;
    Q1 = iw^4 + K3*iw^3 + K2*iw^2 + K1*iw + K0;
    Q2 = L2*iw^2 + L1*iw + L0;
    theta = mod(angle(-Q2 / Q1), 2*pi);

    diag.ok       = true;
    diag.varsigma = v;
    diag.varpi    = w;
    diag.Fprime   = 4*v^3 + 3*s3*v^2 + 2*s2*v + s1;
    diag.theta    = theta;
    diag.Tn       = tau_val - (theta + 2*pi*n_idx) / w;
    diag.res_h    = abs(Q1 + Q2 * exp(-iw * tau_val));
end

function out = find_hopf_all(par, tau_max, n_grid)
% FIND_HOPF_ALL Scan BOTH positive root branches (varpi_- and varpi_+) for n = 0, 1
% and distinguish genuine zeros of h(i*varpi, tau) = 0 from 2*pi phase-wrap discontinuities.
    if nargin < 2 || isempty(tau_max), tau_max = 100.0; end
    if nargin < 3 || isempty(n_grid),  n_grid  = 2400;  end

    % Cap scan at upper bound where R0(tau) > 1
    R0_0 = eval_R0(par, 0.0);
    if R0_0 <= 1.0
        out = struct('genuine', [], 'jumps', [], 'tau_0_true', NaN, 'tau_jump_legacy', NaN, ...
                     'taus', [], 'T0_plus', [], 'T1_plus', [], 'T0_minus', [], 'T1_minus', []);
        return;
    end
    tau_R0_1 = log(R0_0) / par.d;
    tau_hi   = min(tau_max, max(0.05, 0.999 * tau_R0_1));
    taus     = linspace(0.05, tau_hi, n_grid);

    T0_plus  = nan(size(taus));
    T1_plus  = nan(size(taus));
    T0_minus = nan(size(taus));
    T1_minus = nan(size(taus));

    for i = 1:numel(taus)
        tt = taus(i);
        dm0 = eval_hopf_branch(par, tt, 1, 0);
        if dm0.ok
            T0_minus(i) = dm0.Tn;
            T1_minus(i) = tt - (dm0.theta + 2*pi) / dm0.varpi;
        end
        dp0 = eval_hopf_branch(par, tt, 2, 0);
        if dp0.ok
            T0_plus(i) = dp0.Tn;
            T1_plus(i) = tt - (dp0.theta + 2*pi) / dp0.varpi;
        end
    end

    genuine = struct('tau', {}, 'rIdx', {}, 'n', {}, 'varpi', {}, 'varsigma', {}, ...
                     'Fprime', {}, 'dTn_dtau', {}, 'sign_cross', {}, 'res_h', {}, ...
                     's1', {}, 'varsigma_crit', {}, 'F_crit', {});
    jumps   = struct('tau', {}, 'rIdx', {}, 'n', {}, 'varpi', {}, 'T_left', {}, ...
                     'T_right', {}, 'res_h', {}, 's1', {}, 'varsigma_crit', {}, 'F_crit', {});

    branches = { {2, 0, T0_plus}, {2, 1, T1_plus}, {1, 0, T0_minus}, {1, 1, T1_minus} };
    for b = 1:numel(branches)
        rIdx = branches{b}{1};
        nIdx = branches{b}{2};
        Tvec = branches{b}{3};
        for i = 1:numel(taus)-1
            if isfinite(Tvec(i)) && isfinite(Tvec(i+1)) && Tvec(i) * Tvec(i+1) < 0
                f_sc = @(tt) get_Tn_scalar(par, tt, rIdx, nIdx);
                try
                    cand = fzero(f_sc, [taus(i), taus(i+1)], optimset('TolX', 1e-13));
                catch
                    continue;
                end
                dc = eval_hopf_branch(par, cand, rIdx, nIdx);
                if ~dc.ok, continue; end
                if dc.res_h < 1e-7
                    hstep = 1e-5;
                    dTp = (get_Tn_scalar(par, cand + hstep, rIdx, nIdx) ...
                         - get_Tn_scalar(par, cand - hstep, rIdx, nIdx)) / (2 * hstep);
                    row = struct('tau', cand, 'rIdx', rIdx, 'n', nIdx, 'varpi', dc.varpi, ...
                                 'varsigma', dc.varsigma, 'Fprime', dc.Fprime, 'dTn_dtau', dTp, ...
                                 'sign_cross', sign(dc.Fprime) * sign(dTp), 'res_h', dc.res_h, ...
                                 's1', dc.s1, 'varsigma_crit', dc.varsigma_crit, 'F_crit', dc.F_crit);
                    genuine(end+1) = row; %#ok<AGROW>
                else
                    jrow = struct('tau', cand, 'rIdx', rIdx, 'n', nIdx, 'varpi', dc.varpi, ...
                                  'T_left', Tvec(i), 'T_right', Tvec(i+1), 'res_h', dc.res_h, ...
                                  's1', dc.s1, 'varsigma_crit', dc.varsigma_crit, 'F_crit', dc.F_crit);
                    jumps(end+1) = jrow; %#ok<AGROW>
                end
            end
        end
    end

    if ~isempty(genuine)
        [~, ord] = sort([genuine.tau]);
        genuine = genuine(ord);
        tau_0_true = genuine(1).tau;
    else
        tau_0_true = NaN;
    end

    tau_jump_legacy = NaN;
    for j = 1:numel(jumps)
        if jumps(j).rIdx == 1 && jumps(j).n == 0
            tau_jump_legacy = jumps(j).tau;
            break;
        end
    end

    out = struct('genuine', genuine, 'jumps', jumps, ...
                 'tau_0_true', tau_0_true, 'tau_jump_legacy', tau_jump_legacy, ...
                 'taus', taus, 'T0_plus', T0_plus, 'T1_plus', T1_plus, ...
                 'T0_minus', T0_minus, 'T1_minus', T1_minus);
end

function [tau_0, diag_0] = find_hopf_tau0_true(par, tau_max, n_grid)
% FIND_HOPF_TAU0_TRUE Fast locator for the genuine first destabilizing Hopf threshold tau_0_true.
% Returns tau_0 = NaN if R0(0) <= 1, if E* is already unstable at tau = 0 (diag_0.unstable_tau0 = true),
% or if no destabilizing Hopf crossing exists in (0, min(tau_max, tau_R0_1)).
    if nargin < 2 || isempty(tau_max), tau_max = 100.0; end
    if nargin < 3 || isempty(n_grid),  n_grid  = 600;   end

    tau_0 = NaN;
    diag_0 = struct('ok', false, 'unstable_tau0', false, 'R0_0', NaN);
    R0_0 = eval_R0(par, 0.0);
    diag_0.R0_0 = R0_0;
    if R0_0 <= 1.0
        return;
    end
    rh0 = eval_RH_tau0(par);
    if ~rh0.ok
        diag_0.unstable_tau0 = true;
        return;
    end

    tau_hi = min(tau_max, max(0.05, 0.999 * log(R0_0) / par.d));
    taus   = linspace(0.05, tau_hi, n_grid);

    % Check rIdx = 2 (varpi_+ destabilizing branch) first, then rIdx = 1 for completeness
    best_tau = Inf;
    best_diag = struct('ok', false, 'unstable_tau0', false, 'R0_0', R0_0);
    for rIdx = [2, 1]
        Tvals = nan(size(taus));
        for i = 1:numel(taus)
            d_i = eval_hopf_branch(par, taus(i), rIdx, 0);
            if d_i.ok
                Tvals(i) = d_i.Tn;
            end
        end
        for i = 1:numel(taus)-1
            if isfinite(Tvals(i)) && isfinite(Tvals(i+1)) && Tvals(i) * Tvals(i+1) < 0
                f_sc = @(tt) get_Tn_scalar(par, tt, rIdx, 0);
                try
                    cand = fzero(f_sc, [taus(i), taus(i+1)], optimset('TolX', 1e-12));
                    dc = eval_hopf_branch(par, cand, rIdx, 0);
                    if dc.ok && dc.res_h < 1e-7
                        hstep = 1e-5;
                        dTp = (get_Tn_scalar(par, cand + hstep, rIdx, 0) ...
                             - get_Tn_scalar(par, cand - hstep, rIdx, 0)) / (2 * hstep);
                        if dc.Fprime * dTp > 0 && cand < best_tau
                            dc.unstable_tau0 = false;
                            dc.R0_0 = R0_0;
                            dc.dTn_dtau = dTp;
                            best_tau = cand;
                            best_diag = dc;
                            break;
                        end
                    end
                catch
                end
            end
        end
    end

    if isfinite(best_tau)
        tau_0 = best_tau;
        diag_0 = best_diag;
    end
end

function val = get_Tn_scalar(par, tt, rIdx, nIdx)
    d = eval_hopf_branch(par, tt, rIdx, nIdx);
    val = d.Tn;
end
