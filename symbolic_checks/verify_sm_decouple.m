%% verify_sm_decouple.m
% Symbolic & Numerical Zero-Diff Verification of S_m(t)/Q(t) Decoupling
% IJBC-D-26-00572: Stability and Hopf Bifurcation of an Age-structured Mpox model with Media Effect
%
% Purpose:
%   Rigorously verify using MATLAB Symbolic Math Toolbox that splitting the
%   media-induced preventive quarantine outflow k*S(t)*M(t) from Q(t) into a
%   decoupled susceptible-protected compartment S_m(t) governed by
%       dS_m/dt = k*S(t)*M(t) - d*S_m(t)
%   while restricting Q(t) to purely infected quarantined individuals
%       dQ/dt   = q*I(t) - (d + gamma2 + nu2)*Q(t)
%   leaves ALL upstream epidemiological thresholds, endemic equilibria
%   (S*, E*(a), I*, M*), linearized characteristic equations X(lambda) and
%   h(lambda, tau), coefficients K0..K3, L0..L2, Hopf polynomials Q1, Q2,
%   H(varpi, tau), F(varsigma), s0..s3, and the critical Hopf threshold
%   tau_0 = 30.511589 IDENTICALLY UNCHANGED (exact symbolic difference = 0).
%
%   Also verifies:
%   - Full 4x4 reduced-system and 6x6 full-system linearized characteristic
%     determinants (confirming Q, S_m, R contribute only isolated strictly
%     negative real eigenvalues -(d+gamma2+nu2) and -d).
%   - Exact numerical values of the updated Q* (and Q(0), S_m*) at tau=10
%     and tau=32.5 compared against the submitted manuscript values.
%   - Diagnostic cross-check of submitted Eq. (21) K1(tau) typo (read-only info).
%
% Usage:
%   matlab -batch "run('symbolic_checks/verify_sm_decouple.m')"

clear; clc;
fprintf('========================================================================\n');
fprintf('  SYMBOLIC & NUMERICAL ZERO-DIFF VERIFICATION (S_m / Q DECOUPLING)\n');
fprintf('  Model: Age-structured Mpox SEIQRM -> S-S_m-E-I-Q-R-M Decoupling\n');
fprintf('========================================================================\n\n');

all_pass = true;

%% 1. Symbolic Variables (Submitted Manuscript Notation: Mpox.pdf / Mpox_submitted.tex)
syms Upsilon d delta k iota gamma1 gamma2 nu1 nu2 q p rho tau positive
syms a positive
syms varpi varsigma positive
syms lambda

g = gamma1 + nu1 + q;
muI = d + g;                  % d + gamma1 + nu1 + q
muQ = d + gamma2 + nu2;       % d + gamma2 + nu2

%% 2. Verify Age-Structured Kernel Integral under Assumption 5.1
% varrho(a) = d for 0 <= a < tau, and d + iota for a >= tau.
% Integral: int_0^inf iota(a) * exp(-int_0^a (lambda + varrho(phi)) dphi) da
syms s_re positive
int_kernel_direct = int(iota * exp(-((s_re + d)*a + iota*(a - tau))), a, tau, inf);
int_kernel_formula = (iota / (s_re + d + iota)) * exp(-(s_re + d)*tau);
diff_kernel = simplify(int_kernel_direct - int_kernel_formula);
all_pass = report_symbolic_check('Assumption 5.1 kernel integral K(lambda)', diff_kernel, all_pass);

% Define symbolic Laplace kernel K_lap(lambda) and static kernel K0_int = K_lap(0)
K_lap = (iota / (lambda + d + iota)) * exp(-(lambda + d)*tau);
K0_int = subs(K_lap, lambda, 0);   % (iota / (d + iota)) * exp(-d*tau)

%% 3. Symbolic Equilibria: Solve OLD (5-state) vs NEW (7-state) from First Principles
syms S_sym I_sym Q_sym M_sym Sm_sym R_sym

% --- OLD reduced system (2): (S, E, I, Q_old, M) ---
% Substituting E*(a) = delta*S*I*exp(-int_0^a varrho) into I-equation gives:
%   delta*S*I*K0_int - muI*I = 0
eq_old_S = Upsilon - d*S_sym - delta*S_sym*I_sym - k*S_sym*M_sym == 0;
eq_old_I = delta*S_sym*K0_int - muI == 0; % nonzero branch I* > 0
eq_old_Q = q*I_sym + k*S_sym*M_sym - muQ*Q_sym == 0;
eq_old_M = p*I_sym - rho*M_sym == 0;

sol_old = solve([eq_old_S, eq_old_I, eq_old_Q, eq_old_M], [S_sym, I_sym, Q_sym, M_sym]);

Sstar_old = simplify(sol_old.S_sym);
Istar_old = simplify(sol_old.I_sym);
Qstar_old = simplify(sol_old.Q_sym);
Mstar_old = simplify(sol_old.M_sym);
Estar_pre_old  = simplify(delta * Sstar_old * Istar_old * exp(-d*a));
Estar_post_old = simplify(delta * Sstar_old * Istar_old * exp(-d*tau) * exp(-(d+iota)*(a-tau)));

% --- NEW full system (1): (S, S_m, E, I, Q_new, R, M) ---
eq_new_S  = Upsilon - d*S_sym - delta*S_sym*I_sym - k*S_sym*M_sym == 0;
eq_new_Sm = k*S_sym*M_sym - d*Sm_sym == 0;
eq_new_I  = delta*S_sym*K0_int - muI == 0;
eq_new_Q  = q*I_sym - muQ*Q_sym == 0;
eq_new_R  = gamma1*I_sym + gamma2*Q_sym - d*R_sym == 0;
eq_new_M  = p*I_sym - rho*M_sym == 0;

sol_new = solve([eq_new_S, eq_new_Sm, eq_new_I, eq_new_Q, eq_new_R, eq_new_M], ...
                [S_sym, Sm_sym, I_sym, Q_sym, R_sym, M_sym]);

Sstar_new  = simplify(sol_new.S_sym);
Smstar_new = simplify(sol_new.Sm_sym);
Istar_new  = simplify(sol_new.I_sym);
Qstar_new  = simplify(sol_new.Q_sym);
Rstar_new  = simplify(sol_new.R_sym);
Mstar_new  = simplify(sol_new.M_sym);
Estar_pre_new  = simplify(delta * Sstar_new * Istar_new * exp(-d*a));
Estar_post_new = simplify(delta * Sstar_new * Istar_new * exp(-d*tau) * exp(-(d+iota)*(a-tau)));

% DFE & R0
S0_old = Upsilon / d;
S0_new = Upsilon / d;
R0_old = S0_old * delta * K0_int / muI;
R0_new = S0_new * delta * K0_int / muI;

fprintf('--- [Check Group A] Threshold & Equilibrium Symbolic Zero-Diff ---\n');
all_pass = report_symbolic_check('S^0 (DFE susceptible)',         simplify(S0_new - S0_old), all_pass);
all_pass = report_symbolic_check('R_0 (basic reproduction no.)',  simplify(R0_new - R0_old), all_pass);
all_pass = report_symbolic_check('S* (EE susceptible)',           simplify(Sstar_new - Sstar_old), all_pass);
all_pass = report_symbolic_check('I* (EE infectious)',            simplify(Istar_new - Istar_old), all_pass);
all_pass = report_symbolic_check('M* (EE media intensity)',       simplify(Mstar_new - Mstar_old), all_pass);
all_pass = report_symbolic_check('E*(a) for 0 <= a < tau',        simplify(Estar_pre_new - Estar_pre_old), all_pass);
all_pass = report_symbolic_check('E*(a) for a >= tau',            simplify(Estar_post_new - Estar_post_old), all_pass);

% Verify expected formula for Q* difference and S_m*
diff_Qstar_expected = k * Sstar_new * Mstar_new / muQ;
all_pass = report_symbolic_check('Q*_old - Q*_new == k*S*M*/(d+g2+nu2)', ...
    simplify((Qstar_old - Qstar_new) - diff_Qstar_expected), all_pass);
all_pass = report_symbolic_check('Q*_new == q*I*/(d+g2+nu2)', ...
    simplify(Qstar_new - q*Istar_new/muQ), all_pass);
all_pass = report_symbolic_check('S_m* == k*S*M*/d', ...
    simplify(Smstar_new - k*Sstar_new*Mstar_new/d), all_pass);
fprintf('\n');

%% 4. Linearized System at DFE E^0: Full Matrix Characteristic Equation
% Substituting c_E(a) = delta*S0*c_I*exp(-int_0^a (lambda+varrho)) into I-eqn
% yields the exact frequency-domain linear system (lambda*I - J_dfe(lambda))*c = 0.
% State ordering (reduced 4-ODE + PDE-eliminated): [c_S, c_I, c_Q, c_M]
syms K_gen  % General Laplace integral K(lambda) (before Assumption 5.1)

J_dfe_old = [ -d,           -delta*S0_old,   0,    -k*S0_old;
               0,   delta*S0_old*K_gen - muI, 0,     0;
               0,            q,             -muQ,   k*S0_old;
               0,            p,              0,    -rho ];

J_dfe_new = [ -d,           -delta*S0_new,   0,    -k*S0_new;
               0,   delta*S0_new*K_gen - muI, 0,     0;
               0,            q,             -muQ,   0;
               0,            p,              0,    -rho ];

% Full 6-ODE (+ PDE-eliminated) system ordering: [c_S, c_Sm, c_I, c_Q, c_R, c_M]
J_dfe_full6 = [ -d,   0,  -delta*S0_new,          0,     0,  -k*S0_new;
                 0,  -d,   0,                     0,     0,   k*S0_new;
                 0,   0,   delta*S0_new*K_gen-muI, 0,    0,   0;
                 0,   0,   q,                    -muQ,   0,   0;
                 0,   0,   gamma1,                gamma2,-d,  0;
                 0,   0,   p,                     0,     0,  -rho ];

det_dfe_old   = det(lambda*eye(4) - J_dfe_old);
det_dfe_new   = det(lambda*eye(4) - J_dfe_new);
det_dfe_full6 = det(lambda*eye(6) - J_dfe_full6);

X_old = simplify(-det_dfe_old / ((lambda + d)*(lambda + rho)*(lambda + muQ)*(lambda + muI)));
X_new = simplify(-det_dfe_new / ((lambda + d)*(lambda + rho)*(lambda + muQ)*(lambda + muI)));
X_ref = (delta*S0_old*K_gen)/(lambda + muI) - 1;

fprintf('--- [Check Group B] DFE Linearization & Characteristic Function X(lambda) ---\n');
all_pass = report_symbolic_check('det(DFE_new) - det(DFE_old) [4x4]', simplify(det_dfe_new - det_dfe_old), all_pass);
all_pass = report_symbolic_check('det(DFE_full6) == (lambda+d)^2 * det(DFE_new)', ...
    simplify(det_dfe_full6 - (lambda + d)^2 * det_dfe_new), all_pass);
all_pass = report_symbolic_check('X_new(lambda) - X_old(lambda)', simplify(X_new - X_old), all_pass);
all_pass = report_symbolic_check('X_new(lambda) matches Eq.(12)', simplify(X_new - X_ref), all_pass);
fprintf('\n');

%% 5. Linearized System at EE E*: Full Matrix Characteristic Equation & h(lambda, tau)
% Keep equilibrium placeholders (S_e, I_e, M_e) first for general algebraic identity,
% then impose M_e = (p/rho)*I_e and Assumption 5.1.
syms S_e I_e M_e positive

% Reduced 4x4 state ordering: [c_S, c_I, c_Q, c_M]
% Recall c_E(0) = delta*(I_e*c_S + S_e*c_I), so integral in I-eqn is
%   delta*K_gen*(I_e*c_S + S_e*c_I).
J_ee_old = [ -(d + delta*I_e + k*M_e),  -delta*S_e,              0,   -k*S_e;
              delta*I_e*K_gen,           delta*S_e*K_gen - muI,  0,    0;
              k*M_e,                     q,                     -muQ,  k*S_e;
              0,                         p,                      0,   -rho ];

J_ee_new = [ -(d + delta*I_e + k*M_e),  -delta*S_e,              0,   -k*S_e;
              delta*I_e*K_gen,           delta*S_e*K_gen - muI,  0,    0;
              0,                         q,                     -muQ,  0;
              0,                         p,                      0,   -rho ];

% Full 6x6 system ordering: [c_S, c_Sm, c_I, c_Q, c_R, c_M]
J_ee_full6 = [ -(d + delta*I_e + k*M_e),  0, -delta*S_e,              0,      0,  -k*S_e;
                k*M_e,                   -d,  0,                      0,      0,   k*S_e;
                delta*I_e*K_gen,          0,  delta*S_e*K_gen - muI,  0,      0,   0;
                0,                        0,  q,                     -muQ,    0,   0;
                0,                        0,  gamma1,                 gamma2, -d,  0;
                0,                        0,  p,                      0,      0,  -rho ];

det_ee_old   = det(lambda*eye(4) - J_ee_old);
det_ee_new   = det(lambda*eye(4) - J_ee_new);
det_ee_full6 = det(lambda*eye(6) - J_ee_full6);

fprintf('--- [Check Group C] EE Linearization, Decoupled Eigenvalues & h(lambda,tau) ---\n');
all_pass = report_symbolic_check('det(EE_new) - det(EE_old) [4x4, general K(lambda)]', ...
    simplify(det_ee_new - det_ee_old), all_pass);
all_pass = report_symbolic_check('det(EE_full6) == (lambda+d)^2 * det(EE_new)', ...
    simplify(det_ee_full6 - (lambda + d)^2 * det_ee_new), all_pass);

% Verify isolated negative eigenvalue factorization (lambda + d + gamma2 + nu2)
core_ee_old = simplify(det_ee_old / (lambda + muQ));
core_ee_new = simplify(det_ee_new / (lambda + muQ));
all_pass = report_symbolic_check('Core (S,E,I,M) factor after dividing by (lambda+mu_Q)', ...
    simplify(core_ee_new - core_ee_old), all_pass);

% Substitute Assumption 5.1 kernel K_lap and M_e = (p/rho)*I_e -> p*I_e = rho*M_e
syms E_delay  % E_delay represents exp(-lambda*tau)
K_lap_sep = (iota / (lambda + d + iota)) * exp(-d*tau) * E_delay;

h_old_raw = simplify(subs(core_ee_old, [K_gen, p*I_e], [K_lap_sep, rho*M_e]) * (lambda + d + iota));
h_new_raw = simplify(subs(core_ee_new, [K_gen, p*I_e], [K_lap_sep, rho*M_e]) * (lambda + d + iota));
% Also eliminate p via M_e = p*I_e/rho cleanly:
h_old = collect(expand(subs(subs(core_ee_old, K_gen, K_lap_sep) * (lambda + d + iota), p, rho*M_e/I_e)), [E_delay, lambda]);
h_new = collect(expand(subs(subs(core_ee_new, K_gen, K_lap_sep) * (lambda + d + iota), p, rho*M_e/I_e)), [E_delay, lambda]);

all_pass = report_symbolic_check('h_new(lambda,tau) - h_old(lambda,tau)', simplify(h_new - h_old), all_pass);

%% 6. Extract Q1, Q2, K0..K3, L0..L2, H(varpi,tau), F(varsigma), s0..s3
Q1_old = subs(h_old, E_delay, 0);
Q2_old = simplify((h_old - Q1_old) / E_delay);
Q1_new = subs(h_new, E_delay, 0);
Q2_new = simplify((h_new - Q1_new) / E_delay);

% Polynomial coefficients in lambda: Q1 = lambda^4 + K3*lambda^3 + K2*lambda^2 + K1*lambda + K0
cQ1_old = coeffs(Q1_old, lambda, 'All'); % [1, K3, K2, K1, K0]
cQ1_new = coeffs(Q1_new, lambda, 'All');
cQ2_old = coeffs(Q2_old, lambda, 'All'); % [L2, L1, L0]
cQ2_new = coeffs(Q2_new, lambda, 'All');

K3_old = cQ1_old(2); K2_old = cQ1_old(3); K1_old = cQ1_old(4); K0_old = cQ1_old(5);
K3_new = cQ1_new(2); K2_new = cQ1_new(3); K1_new = cQ1_new(4); K0_new = cQ1_new(5);
L2_old = cQ2_old(1); L1_old = cQ2_old(2); L0_old = cQ2_old(3);
L2_new = cQ2_new(1); L1_new = cQ2_new(2); L0_new = cQ2_new(3);

fprintf('\n--- [Check Group D] Characteristic Coefficients K0..K3, L0..L2 ---\n');
all_pass = report_symbolic_check('Q1_new - Q1_old', simplify(Q1_new - Q1_old), all_pass);
all_pass = report_symbolic_check('Q2_new - Q2_old', simplify(Q2_new - Q2_old), all_pass);
all_pass = report_symbolic_check('K3_new - K3_old', simplify(K3_new - K3_old), all_pass);
all_pass = report_symbolic_check('K2_new - K2_old', simplify(K2_new - K2_old), all_pass);
all_pass = report_symbolic_check('K1_new - K1_old', simplify(K1_new - K1_old), all_pass);
all_pass = report_symbolic_check('K0_new - K0_old', simplify(K0_new - K0_old), all_pass);
all_pass = report_symbolic_check('L2_new - L2_old', simplify(L2_new - L2_old), all_pass);
all_pass = report_symbolic_check('L1_new - L1_old', simplify(L1_new - L1_old), all_pass);
all_pass = report_symbolic_check('L0_new - L0_old', simplify(L0_new - L0_old), all_pass);

% Verify closed-form expressions against manuscript Eq.(21)
U_sym = delta*I_e + k*M_e;
K3_ms = iota + 3*d + g + rho + U_sym;
K2_ms = U_sym*(2*d + rho + iota + g) + d*(3*d + 3*rho + 2*iota + 2*g) + rho*(iota + g) + iota*g;
K1_ms_printed = d^3 + 3*d^2 + iota*d^2*rho + d^2*g + U_sym*d*(d+rho+iota+g) ...
    + U_sym*(rho*iota + rho*g + iota*g) + d*(2*rho*iota + 2*rho*g + iota*g + U_sym*rho) + rho*iota*g;
K1_true_expanded = d^3 + 3*d^2*rho + d^2*iota + d^2*g + U_sym*d*(d+rho+iota+g) ...
    + U_sym*(rho*iota + rho*g + iota*g) + d*(2*rho*iota + 2*rho*g + iota*g + U_sym*rho) + rho*iota*g;
K0_ms = rho*(iota + d)*(d + U_sym)*(d + g);
L2_ms = -S_e*iota*delta*exp(-d*tau);
L1_ms = -S_e*iota*delta*(d + rho + k*M_e)*exp(-d*tau);
L0_ms = -S_e*iota*delta*d*rho*exp(-d*tau);

all_pass = report_symbolic_check('K3 matches Eq.(21)', simplify(K3_new - K3_ms), all_pass);
all_pass = report_symbolic_check('K2 matches Eq.(21)', simplify(K2_new - K2_ms), all_pass);
all_pass = report_symbolic_check('K1 matches exact expansion (legacy code)', simplify(K1_new - K1_true_expanded), all_pass);
all_pass = report_symbolic_check('K0 matches Eq.(21)', simplify(K0_new - K0_ms), all_pass);
all_pass = report_symbolic_check('L2 matches Eq.(21)', simplify(L2_new - L2_ms), all_pass);
all_pass = report_symbolic_check('L1 matches Eq.(21)', simplify(L1_new - L1_ms), all_pass);
all_pass = report_symbolic_check('L0 matches Eq.(21)', simplify(L0_new - L0_ms), all_pass);

% Diagnostic cross-check for Eq. (21) expansion:
diff_K1_typo = simplify(K1_ms_printed - K1_true_expanded);
fprintf('  [INFO - Out-of-scope Eq.(21) typo diagnostic] Printed K1 - True K1 = %s\n', char(diff_K1_typo));

% Hopf modulus polynomial H(varpi, tau) = |Q1(i*varpi)|^2 - |Q2(i*varpi)|^2 and F(varsigma)
H_old = expand((varpi^4 - K2_old*varpi^2 + K0_old)^2 + (-K3_old*varpi^3 + K1_old*varpi)^2 ...
             - ((-L2_old*varpi^2 + L0_old)^2 + (L1_old*varpi)^2));
H_new = expand((varpi^4 - K2_new*varpi^2 + K0_new)^2 + (-K3_new*varpi^3 + K1_new*varpi)^2 ...
             - ((-L2_new*varpi^2 + L0_new)^2 + (L1_new*varpi)^2));

s3_old = K3_old^2 - 2*K2_old;
s2_old = K2_old^2 - L2_old^2 + 2*K0_old - 2*K1_old*K3_old;
s1_old = K1_old^2 - L1_old^2 - 2*K0_old*K2_old + 2*L0_old*L2_old;
s0_old = K0_old^2 - L0_old^2;

s3_new = K3_new^2 - 2*K2_new;
s2_new = K2_new^2 - L2_new^2 + 2*K0_new - 2*K1_new*K3_new;
s1_new = K1_new^2 - L1_new^2 - 2*K0_new*K2_new + 2*L0_new*L2_new;
s0_new = K0_new^2 - L0_new^2;

F_old = varsigma^4 + s3_old*varsigma^3 + s2_old*varsigma^2 + s1_old*varsigma + s0_old;
F_new = varsigma^4 + s3_new*varsigma^3 + s2_new*varsigma^2 + s1_new*varsigma + s0_new;

fprintf('\n--- [Check Group E] Hopf Modulus H(varpi,tau), Quartic F(varsigma), s0..s3 ---\n');
all_pass = report_symbolic_check('H_new(varpi,tau) - H_old(varpi,tau)', simplify(H_new - H_old), all_pass);
all_pass = report_symbolic_check('F_new(varsigma)  - F_old(varsigma)',  simplify(F_new - F_old), all_pass);
all_pass = report_symbolic_check('s3_new - s3_old', simplify(s3_new - s3_old), all_pass);
all_pass = report_symbolic_check('s2_new - s2_old', simplify(s2_new - s2_old), all_pass);
all_pass = report_symbolic_check('s1_new - s1_old', simplify(s1_new - s1_old), all_pass);
all_pass = report_symbolic_check('s0_new - s0_old', simplify(s0_new - s0_old), all_pass);
% Also verify H(varpi, tau) == F(varpi^2)
all_pass = report_symbolic_check('H_new(varpi,tau) == F_new(varpi^2)', ...
    simplify(H_new - subs(F_new, varsigma, varpi^2)), all_pass);

% Full substitution of S*(tau), I*(tau), M*(tau) into s0..s3 to verify tau-dependent zero-diff
sub_old = [S_e, I_e, M_e];
val_old = [Sstar_old, Istar_old, Mstar_old];
val_new = [Sstar_new, Istar_new, Mstar_new];
all_pass = report_symbolic_check('F_new(varsigma; E*_new(tau)) - F_old(varsigma; E*_old(tau))', ...
    simplify(subs(F_new, sub_old, val_new) - subs(F_old, sub_old, val_old)), all_pass);

%% 7. Numerical Verification at Manuscript Benchmark Parameters (Section 7)
fprintf('\n========================================================================\n');
fprintf('  NUMERICAL BENCHMARK VERIFICATION (Section 7 Parameter Sets)\n');
fprintf('========================================================================\n');

% --- 7.1 DFE Parameter Set ---
pDFE = struct('Upsilon',0.30, 'd',0.10, 'iota',0.80, 'delta',0.02, ...
              'gamma1',0.20, 'gamma2',0.15, 'nu1',0.05, 'nu2',0.02, ...
              'q',0.10, 'rho',0.40, 'k',0.05, 'p',0.30, 'tau',1.0);
R0_dfe_old = eval_R0(pDFE, pDFE.tau);
R0_dfe_new = eval_R0(pDFE, pDFE.tau);
fprintf('\n[DFE Set, tau = 1.0]\n');
fprintf('  R0_old = %.12f | R0_new = %.12f | |diff| = %.3e (Manuscript: 0.107240)\n', ...
    R0_dfe_old, R0_dfe_new, abs(R0_dfe_new - R0_dfe_old));

% --- 7.2 EE & Hopf Parameter Set ---
pEE = struct('Upsilon',1.0, 'd',0.02, 'iota',1.0, 'delta',0.26, ...
             'gamma1',0.40, 'gamma2',0.55, 'nu1',0.20, 'nu2',0.05, ...
             'q',0.20, 'rho',0.10, 'k',0.50, 'p',0.23);

R0_ee_tau10 = eval_R0(pEE, 10.0);
R0_ee_tau325 = eval_R0(pEE, 32.5);
fprintf('\n[EE / Hopf Set]\n');
fprintf('  R0(tau=10.0) = %.12f (Manuscript: 12.725370)\n', R0_ee_tau10);
fprintf('  R0(tau=32.5) = %.12f\n', R0_ee_tau325);

% Solve T_0(tau) = 0 across BOTH positive roots rIdx=1 (varpi_-) and rIdx=2 (varpi_+)
% for OLD and NEW models to verify exact zero-diff on both the true Hopf root and legacy value
[tau_true_old, tau_jump_old] = find_hopf_tau0_both(pEE, 'old');
[tau_true_new, tau_jump_new] = find_hopf_tau0_both(pEE, 'new');

diff_tau_true = abs(tau_true_new - tau_true_old);
diff_tau_jump = abs(tau_jump_new - tau_jump_old);

fprintf('\n[Critical Hopf Delay tau_0 — OLD vs NEW Comparison]\n');
fprintf('  (1) TRUE Hopf root (branch rIdx=2, varpi_+, genuine zero of h(i*w,tau)=0):\n');
fprintf('      tau_0_true (OLD) = %.12f\n', tau_true_old);
fprintf('      tau_0_true (NEW) = %.12f\n', tau_true_new);
fprintf('      |diff|           = %.3e\n', diff_tau_true);
diag_true = eval_hopf_diag_branch(pEE, tau_true_new, 'new', 2);
fprintf('      At tau_0_true: varpi_+ = %.10f | varsigma_+ = %.10f | F''(varsigma_+) = %.6e\n', ...
    diag_true.varpi, diag_true.varpi^2, diag_true.Fprime);
fprintf('                     s1 = %.10f | varsigma* = %.10f | F(varsigma*) = %.11f\n', ...
    diag_true.s1, diag_true.varsigma_crit, diag_true.F_crit);
fprintf('                     T0(tau_0_true) = %.3e | |h(i*varpi_+, tau_0_true)| = %.3e\n', ...
    diag_true.T0, diag_true.res_h);
% Finite-difference check of dT0/dtau at tau_0_true
dT0_dtau = (eval_hopf_diag_branch(pEE, tau_true_new + 1e-6, 'new', 2).T0 ...
          - eval_hopf_diag_branch(pEE, tau_true_new - 1e-6, 'new', 2).T0) / 2e-6;
fprintf('                     dT0/dtau = %.6f | sign(F''(v+))*sign(dT0/dtau) = %+d (>0 => destabilizing Hopf!)\n', ...
    dT0_dtau, sign(diag_true.Fprime)*sign(dT0_dtau));

if ~isfinite(tau_true_old) || ~isfinite(tau_true_new) || diff_tau_true > 1e-14 || diag_true.res_h > 1e-10
    all_pass = false;
    fprintf('  [FAIL] True Hopf threshold tau_0_true verification failed!\n');
else
    fprintf('  [PASS] True Hopf threshold tau_0_true = %.6f identically preserved (diff == 0, |h| < 1e-10).\n', tau_true_new);
end

fprintf('\n  (2) LEGACY script value (branch rIdx=1, varpi_-, check_routh2_fixed_tau_2.m):\n');
fprintf('      tau_jump (OLD)   = %.12f\n', tau_jump_old);
fprintf('      tau_jump (NEW)   = %.12f\n', tau_jump_new);
fprintf('      |diff|           = %.3e  (Submitted manuscript reports: 30.511589)\n', diff_tau_jump);
diag_jump = eval_hopf_diag_branch(pEE, tau_jump_new, 'new', 1);
fprintf('      At tau_jump = %.6f: s1 = %.10f (MS: -0.0105407), varsigma* = %.10f (MS: 0.03361039),\n', ...
    tau_jump_new, diag_jump.s1, diag_jump.varsigma_crit);
fprintf('        F(varsigma*) = %.11f (MS: -0.00001497696), |h(i*varpi_-, tau_jump)| = %.3e\n', ...
    diag_jump.F_crit, diag_jump.res_h);
fprintf('      [CRITICAL OUT-OF-SCOPE BUG ALERT FOR PMO / R1-10 / Sec 7]:\n');
fprintf('        In submitted legacy code check_routh2_fixed_tau_2.m (maxRoots=1), 30.511589 is a\n');
fprintf('        2*pi phase-wrap discontinuity on branch varpi_- (T0 jumps -8.74 -> +30.54, |h|=4.88e-2 != 0),\n');
fprintf('        NOT a root of h(i*w,tau)=0! The genuine first Hopf point is tau_0 = %.6f on branch varpi_+!\n', tau_true_new);
fprintf('        BOTH quantities have exact 0 difference between OLD and NEW (R1-1 decoupling leaves them 100%% invariant).\n');

if ~isfinite(tau_jump_old) || ~isfinite(tau_jump_new) || diff_tau_jump > 1e-14 || abs(tau_jump_new - 30.511589) > 1e-5
    all_pass = false;
    fprintf('  [FAIL] Legacy benchmark reproduction mismatch!\n');
else
    fprintf('  [PASS] Legacy value 30.511589 also identically invariant under decoupling (diff == 0).\n');
end

% Evaluate Endemic Equilibria at tau = 10 and tau = 32.5 (OLD vs NEW)
for tau_val = [10.0, 32.5]
    eq_old = eval_EE(pEE, tau_val, 'old');
    eq_new = eval_EE(pEE, tau_val, 'new');
    fprintf('\n[Endemic Equilibrium at tau = %.1f]\n', tau_val);
    fprintf('  S*        : OLD = %.10f | NEW = %.10f | diff = %.3e\n', eq_old.S, eq_new.S, abs(eq_new.S - eq_old.S));
    fprintf('  E*(0)     : OLD = %.10f | NEW = %.10f | diff = %.3e\n', eq_old.E0, eq_new.E0, abs(eq_new.E0 - eq_old.E0));
    fprintf('  Ebar*     : OLD = %.10f | NEW = %.10f | diff = %.3e\n', eq_old.Ebar, eq_new.Ebar, abs(eq_new.Ebar - eq_old.Ebar));
    fprintf('  I*        : OLD = %.10f | NEW = %.10f | diff = %.3e\n', eq_old.I, eq_new.I, abs(eq_new.I - eq_old.I));
    fprintf('  M*        : OLD = %.10f | NEW = %.10f | diff = %.3e\n', eq_old.M, eq_new.M, abs(eq_new.M - eq_old.M));
    fprintf('  Q* (OLD)  : %.10f  (rounded 6dp: %.6f)\n', eq_old.Q, eq_old.Q);
    fprintf('  Q* (NEW)  : %.10f  (rounded 6dp: %.6f)  [purely infected quarantined]\n', eq_new.Q, eq_new.Q);
    fprintf('  Q(0) 0.98*: OLD = %.6f | NEW = %.6f\n', 0.98*eq_old.Q, 0.98*eq_new.Q);
    fprintf('  S_m*(NEW) : %.10f  (rounded 6dp: %.6f)  [decoupled protected susceptibles]\n', eq_new.Sm, eq_new.Sm);
    fprintf('  R* (OLD)  : %.6f | R* (NEW) : %.6f\n', eq_old.R, eq_new.R);
    N_old = eq_old.S + eq_old.Ebar + eq_old.I + eq_old.Q + eq_old.R;
    N_new = eq_new.S + eq_new.Sm + eq_new.Ebar + eq_new.I + eq_new.Q + eq_new.R;
    fprintf('  Total human N* (OLD) = %.6f | N* (NEW) = %.6f (vs S^0 = Upsilon/d = %.6f)\n', ...
        N_old, N_new, pEE.Upsilon/pEE.d);
    fprintf('  Share S_m*/N*_new = %.2f%% | Disease deaths avoided in S_m = %.6f / unit time\n', ...
        100*eq_new.Sm/N_new, pEE.nu2 * (eq_old.Q - eq_new.Q));
end

fprintf('\n========================================================================\n');
if all_pass
    fprintf('  OVERALL VERDICT: ALL SYMBOLIC & NUMERICAL ZERO-DIFF CHECKS PASSED!\n');
else
    fprintf('  OVERALL VERDICT: ONE OR MORE CHECKS FAILED!\n');
end
fprintf('========================================================================\n');

if ~all_pass
    error('verify_sm_decouple:VerificationFailed', 'One or more symbolic/numerical checks failed.');
end

%% ======================== Helper Functions ========================
function ok = report_symbolic_check(label, expr_diff, ok_in)
    is_zero = isAlways(expr_diff == 0, 'Unknown', 'false');
    if ~is_zero
        % Fallback check using simplify to literal sym(0)
        is_zero = isequal(simplify(expr_diff), sym(0));
    end
    if is_zero
        fprintf('  [PASS] %-55s : diff == 0\n', label);
        ok = ok_in;
    else
        fprintf('  [FAIL] %-55s : diff = %s\n', label, char(simplify(expr_diff)));
        ok = false;
    end
end

function R0 = eval_R0(par, tau_val)
    S0 = par.Upsilon / par.d;
    muI = par.d + par.gamma1 + par.nu1 + par.q;
    K0 = (par.iota / (par.iota + par.d)) * exp(-par.d * tau_val);
    R0 = S0 * par.delta * K0 / muI;
end

function eq = eval_EE(par, tau_val, mode)
    d = par.d; delta = par.delta; k = par.k; p = par.p; rho = par.rho; iota = par.iota;
    muI = d + par.gamma1 + par.nu1 + par.q;
    muQ = d + par.gamma2 + par.nu2;
    K0 = (iota / (iota + d)) * exp(-d * tau_val);
    eq.S = muI / (delta * K0);
    zeta = delta + k*p/rho;
    eq.I = (par.Upsilon - d*eq.S) / (zeta * eq.S);
    eq.M = (p / rho) * eq.I;
    eq.E0 = delta * eq.S * eq.I;
    % Integral of E*(a) over [0, inf):
    % int_0^tau E0*exp(-d*a) da + int_tau^inf E0*exp(-d*tau)*exp(-(d+iota)*(a-tau)) da
    eq.Ebar = eq.E0 * ((1 - exp(-d*tau_val))/d + exp(-d*tau_val)/(d + iota));
    if strcmp(mode, 'old')
        eq.Q  = (par.q*eq.I + k*eq.S*eq.M) / muQ;
        eq.Sm = 0;
    else
        eq.Q  = (par.q*eq.I) / muQ;
        eq.Sm = (k*eq.S*eq.M) / d;
    end
    eq.R = (par.gamma1*eq.I + par.gamma2*eq.Q) / d;
end

function [K3,K2,K1,K0,L2,L1,L0] = eval_KL(par, tau_val, mode)
    eq = eval_EE(par, tau_val, mode);
    d = par.d; iota = par.iota; rho = par.rho;
    g = par.gamma1 + par.nu1 + par.q;
    U = par.delta*eq.I + par.k*eq.M;
    p1 = [1, d+U]; p2 = [1, rho]; p3 = [1, d+iota]; p4 = [1, d+g];
    P = conv(conv(p1,p2), conv(p3,p4));
    K3 = P(2); K2 = P(3); K1 = P(4); K0 = P(5);
    cL = -eq.S * iota * par.delta * exp(-d*tau_val);
    L2 = cL;
    L1 = cL * (d + rho + par.k*eq.M);
    L0 = cL * d * rho;
end

function diag = eval_hopf_diag_branch(par, tau_val, mode, rIdx)
    if nargin < 3, mode = 'new'; end
    if nargin < 4, rIdx = 2; end
    if ~isfinite(tau_val)
        diag = struct('ok',false,'s3',NaN,'s2',NaN,'s1',NaN,'s0',NaN, ...
                      'varsigma_crit',NaN,'F_crit',NaN,'varpi',NaN,'Fprime',NaN,'theta',NaN,'T0',NaN,'res_h',NaN);
        return;
    end
    [K3,K2,K1,K0,L2,L1,L0] = eval_KL(par, tau_val, mode);
    s3 = K3^2 - 2*K2;
    s2 = K2^2 - L2^2 + 2*K0 - 2*K1*K3;
    s1 = K1^2 - L1^2 - 2*K0*K2 + 2*L0*L2;
    s0 = K0^2 - L0^2;

    r_crit = roots([4, 3*s3, 2*s2, s1]);
    r_crit = real(r_crit(abs(imag(r_crit)) < 1e-10 & real(r_crit) > 1e-12));
    if isempty(r_crit)
        diag.varsigma_crit = NaN; diag.F_crit = NaN;
    else
        Fvals = r_crit.^4 + s3*r_crit.^3 + s2*r_crit.^2 + s1*r_crit + s0;
        [diag.F_crit, idx] = min(Fvals);
        diag.varsigma_crit = r_crit(idx);
    end

    rF = roots([1, s3, s2, s1, s0]);
    vPos = sort(real(rF(abs(imag(rF)) < 1e-10 & real(rF) > 1e-12)));
    diag.s3 = s3; diag.s2 = s2; diag.s1 = s1; diag.s0 = s0;
    if numel(vPos) < rIdx
        diag.ok = false; diag.varpi = NaN; diag.Fprime = NaN; diag.theta = NaN; diag.T0 = NaN; diag.res_h = NaN;
        return;
    end
    diag.ok = true;
    v = vPos(rIdx);
    diag.varpi = sqrt(v);
    diag.Fprime = 4*v^3 + 3*s3*v^2 + 2*s2*v + s1;
    iw = 1i * diag.varpi;
    Q1 = iw^4 + K3*iw^3 + K2*iw^2 + K1*iw + K0;
    Q2 = L2*iw^2 + L1*iw + L0;
    % Characteristic equation: Q1 + Q2*exp(-i*varpi*tau) = 0 <=> exp(i*varpi*tau) = -Q2/Q1
    theta_correct = mod(angle(-Q2 / Q1), 2*pi);
    diag.theta = theta_correct;
    diag.T0 = tau_val - theta_correct / diag.varpi;
    diag.res_h = abs(Q1 + Q2 * exp(-iw * tau_val));
end

function [tau_true, tau_jump] = find_hopf_tau0_both(par, mode)
    taus = linspace(0.05, 100, 2400);
    % (1) True root on branch rIdx=2 (varpi_+, F'(v+)>0)
    T0_r2 = @(tt) get_T0_branch(par, tt, mode, 2);
    vals2 = arrayfun(T0_r2, taus);
    tau_true = NaN;
    for ii = 1:numel(taus)-1
        if isfinite(vals2(ii)) && isfinite(vals2(ii+1)) && vals2(ii)*vals2(ii+1) < 0
            cand = fzero(T0_r2, [taus(ii), taus(ii+1)], optimset('TolX', 1e-14));
            d_cand = eval_hopf_diag_branch(par, cand, mode, 2);
            if d_cand.ok && d_cand.res_h < 1e-8 && ~isfinite(tau_true)
                tau_true = cand;
            end
        end
    end
    % (2) Legacy script sign-change on branch rIdx=1 (reproduces check_routh2_fixed_tau_2.m)
    T0_r1 = @(tt) get_T0_branch(par, tt, mode, 1);
    vals1 = arrayfun(T0_r1, taus);
    tau_jump = NaN;
    for ii = 1:numel(taus)-1
        if isfinite(vals1(ii)) && isfinite(vals1(ii+1)) && vals1(ii)*vals1(ii+1) < 0
            tau_jump = fzero(T0_r1, [taus(ii), taus(ii+1)], optimset('TolX', 1e-14));
            break;
        end
    end
end

function val = get_T0_branch(par, tt, mode, rIdx)
    d_out = eval_hopf_diag_branch(par, tt, mode, rIdx);
    val = d_out.T0;
end
