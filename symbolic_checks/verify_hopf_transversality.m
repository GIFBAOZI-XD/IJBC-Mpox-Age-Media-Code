%% verify_hopf_transversality.m
% Symbolic & Numerical Verification of Eq.(21), Q1+Q2, Lemma 4, Lemma 5, and true tau_0
% IJBC-D-26-00572: Stability and Hopf Bifurcation of an Age-structured Mpox model with Media Effect
%
% Purpose:
%   1. Symbolically derive Q1(lambda,tau), Q2(lambda,tau), K0..K3(tau), L0..L2(tau) from the
%      linearized EE characteristic equation under Assumption 5.1, confirming:
%      - Eq.(21) K1(tau) typo: Printed - True = d^2*(iota - 3)*(rho - 1).
%      - Exact tau-dependence: S*(tau)*iota*delta*exp(-d*tau) = (iota+d)*(d+g) is CONSTANT in tau,
%        so L2'(tau) === 0 and L0'(tau) === 0, whereas K0..K3(tau) and L1(tau) depend explicitly
%        on tau through U(tau) = d*(R0(tau)-1) and M*(tau) = (p/(rho*zeta))*U(tau).
%      - Exact Q1(0,tau)+Q2(0,tau) = K0(tau)+L0(tau) = rho*(iota+d)*U(tau)*(d+g) > 0 (exposing
%        the submitted manuscript's false L0(tau) = L0(0)*exp(-d*tau) claim).
%      - Exact Q1(i*varpi,tau)+Q2(i*varpi,tau) imaginary part = -varpi*(K3*varpi^2 - (K1+L1))
%        (exposing missing varpi^3 and varpi powers) and zero locus Delta_3(tau) = 0.
%      - Exposing why the submitted Lemma 4 & Lemma 5 shortcut (Q1_tau = 0, Q2_tau = -d*Q2)
%        and Eq.(32) Theta_2 term (2*L0*L1 vs 2*L0*L2) are mathematically invalid.
%   2. Symbolically prove ALL identities in the rewritten Lemma 4 and Lemma 5 (Beretta & Kuang 2002,
%      Theorem 2.2) with full tau-dependent coefficients:
%      - Im(h_lambda(i*varpi,tau)/Q1(i*varpi,tau)) = -varpi*F'(varpi^2)/V0 (Lemma 4 simplicity).
%      - Re(h_tau(i*varpi,tau)/Q1(i*varpi,tau))    = H_tau(varpi,tau)/(2*V0).
%      - Master identity: i*varpi'*h_lambda + h_tau = i*varpi_* * T_n'(tau_k) * Q1.
%      - Exact transversality equalities:
%          dRe(lambda)/dtau|_{tau_k}  = varpi_*^2 * F'(varsigma_*) * T_n'(tau_k) / |h_lambda|^2,
%          Re(dtau/dlambda|_{i*varpi_*}) = varpi_*^2 * F'(varsigma_*) * T_n'(tau_k) / |h_tau|^2,
%        yielding sign(dRe(lambda)/dtau) = sign(Re(dtau/dlambda)) = sign(F'(varsigma_*))*sign(T_n'(tau_k)).
%   3. High-precision numerical verification at:
%      - True first Hopf threshold tau_0_true = 30.259262... (varpi_+ branch), cross-checked via
%        (a) exact implicit derivative -h_tau/h_lambda, (b) Beretta-Kuang closed form, and
%        (c) direct complex root tracking of h(lambda, tau_0 +/- eps) = 0; plus confirmation that
%        no crossing occurs on (0, tau_0_true) across all branches and n >= 0.
%      - Comparison point tau_jump = 30.511589... (varpi_- branch), proving it is the exact root of
%        Delta_3(tau) = 0 where Q1(i*varpi_-,tau)+Q2(i*varpi_-,tau) = 0 causes a 2*pi phase wrap
%        jump in T_0(tau) while |h(i*varpi_-, tau_jump)| > 0.
%
% Usage:
%   matlab -batch "run('symbolic_checks/verify_hopf_transversality.m')"

clear; clc;
fprintf('========================================================================\n');
fprintf('  SYMBOLIC & NUMERICAL HOPF TRANSVERSALITY VERIFICATION (LEMMAS 4-5)\n');
fprintf('  Model: Age-structured Mpox Model (IJBC-D-26-00572)\n');
fprintf('========================================================================\n\n');

all_pass = true;

%% 1. Symbolic Setup (Submitted Manuscript Notation)
syms Upsilon d delta k iota gamma1 gamma2 nu1 nu2 q p rho tau positive
syms varpi varsigma positive
syms lambda

g    = gamma1 + nu1 + q;
muI  = d + g;
zeta = delta + k*p/rho;

% Exact tau-dependent endemic equilibrium under Assumption 5.1
K0_int = (iota / (iota + d)) * exp(-d*tau);
R0_tau = (Upsilon / d) * delta * K0_int / muI;
S_star = muI / (delta * K0_int);                     % = (iota+d)*(d+g)/(delta*iota) * exp(d*tau)
I_star = (Upsilon - d*S_star) / (zeta * S_star);     % = (d/zeta)*(R0(tau) - 1)
M_star = (p / rho) * I_star;
U_tau  = simplify(delta*I_star + k*M_star);          % = d*(R0(tau) - 1)

%% 2. Group A: Characteristic Coefficients, Eq.(21) K1 Typo & Exact tau-Dependence
fprintf('--- [Group A] Exact Coefficients, Eq.(21) K1 Typo & tau-Derivatives ---\n');

% Exact Q1(lambda,tau) and Q2(lambda,tau) from linearized EE determinant
Q1_sym = expand((lambda + d + U_tau) * (lambda + rho) * (lambda + d + iota) * (lambda + d + g));
cL_sym = simplify(-S_star * iota * delta * exp(-d*tau));
Q2_sym = expand(cL_sym * (lambda^2 + (d + rho + k*M_star)*lambda + d*rho));

cQ1 = coeffs(Q1_sym, lambda, 'All'); % [1, K3, K2, K1, K0]
cQ2 = coeffs(Q2_sym, lambda, 'All'); % [L2, L1, L0]
K3 = simplify(cQ1(2)); K2 = simplify(cQ1(3)); K1 = simplify(cQ1(4)); K0 = simplify(cQ1(5));
L2 = simplify(cQ2(1)); L1 = simplify(cQ2(2)); L0 = simplify(cQ2(3));

% A1. Crucial cancellation: S*(tau)*iota*delta*exp(-d*tau) == (iota+d)*(d+g) = const
all_pass = report_sym('S*(tau)*iota*delta*exp(-d*tau) == (iota+d)*(d+g)', ...
    simplify(S_star*iota*delta*exp(-d*tau) - (iota+d)*(d+g)), all_pass);
all_pass = report_sym('L2''(tau) === 0 (constant in tau)', simplify(diff(L2, tau)), all_pass);
all_pass = report_sym('L0''(tau) === 0 (constant in tau)', simplify(diff(L0, tau)), all_pass);

% A2. Exact derivatives U'(tau), M*'(tau), Q1_tau, Q2_tau
U_prime_expected = -d * (d + U_tau);
M_prime_expected = (p / (rho * zeta)) * U_prime_expected;
L1_prime_expected = -((iota + d) * (d + g)) * k * M_prime_expected;

all_pass = report_sym('U''(tau) == -d*(d + U(tau))', simplify(diff(U_tau, tau) - U_prime_expected), all_pass);
all_pass = report_sym('M*''(tau) == (p/(rho*zeta))*U''(tau)', simplify(diff(M_star, tau) - M_prime_expected), all_pass);
all_pass = report_sym('L1''(tau) == -(iota+d)*(d+g)*k*M*''(tau) > 0', simplify(diff(L1, tau) - L1_prime_expected), all_pass);

Q1_tau_exact = diff(Q1_sym, tau);
Q2_tau_exact = diff(Q2_sym, tau);
Q1_tau_factored = U_prime_expected * (lambda + rho) * (lambda + d + iota) * (lambda + d + g);
Q2_tau_factored = L1_prime_expected * lambda;

all_pass = report_sym('Q1_tau == U''(tau)*(l+rho)*(l+d+iota)*(l+d+g)', ...
    simplify(Q1_tau_exact - Q1_tau_factored), all_pass);
all_pass = report_sym('Q2_tau == L1''(tau)*lambda', ...
    simplify(Q2_tau_exact - Q2_tau_factored), all_pass);

% Individual K_i'(tau) closed-form formulas for manuscript Lemma 4/5
K3p_f = U_prime_expected;
K2p_f = U_prime_expected * (2*d + rho + iota + g);
K1p_f = U_prime_expected * (d*(d + 2*rho + iota + g) + rho*iota + rho*g + iota*g);
K0p_f = U_prime_expected * rho * (iota + d) * (d + g);
all_pass = report_sym('K3''(tau) closed form', simplify(diff(K3, tau) - K3p_f), all_pass);
all_pass = report_sym('K2''(tau) closed form', simplify(diff(K2, tau) - K2p_f), all_pass);
all_pass = report_sym('K1''(tau) closed form', simplify(diff(K1, tau) - K1p_f), all_pass);
all_pass = report_sym('K0''(tau) closed form', simplify(diff(K0, tau) - K0p_f), all_pass);

% A3. Eq.(21) K1(tau) printed typo check (with symbolic U_s placeholder)
syms U_s positive
K1_printed = d^3 + 3*d^2 + iota*d^2*rho + d^2*g + U_s*d*(d + rho + iota + g) ...
    + U_s*(rho*iota + rho*g + iota*g) + d*(2*rho*iota + 2*rho*g + iota*g + U_s*rho) + rho*iota*g;
K1_true = d^3 + 3*d^2*rho + d^2*iota + d^2*g + U_s*d*(d + rho + iota + g) ...
    + U_s*(rho*iota + rho*g + iota*g) + d*(2*rho*iota + 2*rho*g + iota*g + U_s*rho) + rho*iota*g;
K1_from_prod = coeffs(expand((lambda + d + U_s)*(lambda + rho)*(lambda + d + iota)*(lambda + d + g)), lambda, 'All');
K1_from_prod = K1_from_prod(4);
all_pass = report_sym('K1_true matches exact polynomial expansion', simplify(K1_true - K1_from_prod), all_pass);
all_pass = report_sym('K1_printed - K1_true == d^2*(iota-3)*(rho-1)', ...
    simplify((K1_printed - K1_true) - d^2*(iota - 3)*(rho - 1)), all_pass);

% A4. Exact Q1(0,tau) + Q2(0,tau) and Q1(i*varpi,tau) + Q2(i*varpi,tau)
all_pass = report_sym('K0(tau)+L0(tau) == rho*(iota+d)*U(tau)*(d+g)', ...
    simplify((K0 + L0) - rho*(iota + d)*U_tau*(d + g)), all_pass);

syms K3s K2s K1s K0s L2s L1s L0s real
Q1_gen = lambda^4 + K3s*lambda^3 + K2s*lambda^2 + K1s*lambda + K0s;
Q2_gen = L2s*lambda^2 + L1s*lambda + L0s;
sum_iw = expand(subs(Q1_gen + Q2_gen, lambda, 1i*varpi));
re_sum_expected = varpi^4 - (K2s + L2s)*varpi^2 + (K0s + L0s);
im_sum_expected = -varpi*(K3s*varpi^2 - (K1s + L1s));
all_pass = report_sym('Re[Q1(i*w)+Q2(i*w)] exact formula', simplify(real(sum_iw) - re_sum_expected), all_pass);
all_pass = report_sym('Im[Q1(i*w)+Q2(i*w)] == -w*(K3*w^2-(K1+L1))', simplify(imag(sum_iw) - im_sum_expected), all_pass);

% Confirm zero of Q1(i*w)+Q2(i*w) for w>0 iff w^2=(K1+L1)/K3 and Delta_3 == 0
Delta3_gen = K3s*(K2s + L2s)*(K1s + L1s) - (K1s + L1s)^2 - K3s^2*(K0s + L0s);
re_at_im_zero = simplify(subs(re_sum_expected, varpi^2, (K1s + L1s)/K3s));
all_pass = report_sym('Re[Q1+Q2]|_{Im=0} == -Delta_3 / K3^2', ...
    simplify(re_at_im_zero + Delta3_gen / K3s^2), all_pass);

% A5. Diagnostic on old submitted Eq.(32) Theta_2 typo (even under old shortcut Q2_tau = -d*Q2)
% Under the bogus shortcut, Term2 = Re((2*L2*i*w + L1) / ((i*w + d)*(L0 - L2*w^2 + i*L1*w)))
term2_old_shortcut = (2*L2s*1i*varpi + L1s) / ((1i*varpi + d)*(L0s - L2s*varpi^2 + 1i*L1s*varpi));
num_term2_exact = simplify(real(term2_old_shortcut) * (d^2 + varpi^2) * (L1s^2*varpi^2 + (L0s - L2s*varpi^2)^2));
Theta2_corrected_old = -2*L2s^2*varpi^4 + (-L1s^2 + 2*L0s*L2s + d*L1s*L2s)*varpi^2 + d*L0s*L1s;
Theta2_printed_old   = -2*L2s^2*varpi^4 + (-L1s^2 + 2*L0s*L1s + d*L1s*L2s)*varpi^2 + d*L0s*L1s;
all_pass = report_sym('Old Eq.(32) shortcut Theta_2 has 2*L0*L2 (not 2*L0*L1)', ...
    simplify(num_term2_exact - Theta2_corrected_old), all_pass);
fprintf('  [INFO] Old printed Theta_2 - shortcut-exact Theta_2 = %s (plus shortcut itself omits Q1_tau & L1_tau!)\n\n', ...
    char(simplify(Theta2_printed_old - Theta2_corrected_old)));

%% 3. Group B: Symbolic Proof of Rewritten Lemma 4 & Lemma 5 (Beretta-Kuang Theorem 2.2)
fprintf('--- [Group B] Symbolic Proof of Lemma 4 & Lemma 5 (Beretta-Kuang Thm 2.2) ---\n');

% Use smooth symbolic functions of tau (arbitrary C^1 K_i(tau), L_j(tau) with L2'=L0'=0)
syms K3p K2p K1p K0p L1p real
syms w_p theta_p real  % w_p = d(varpi)/dtau, theta_p = d(theta)/dtau
syms tau_k positive

% Real/imaginary decompositions of Q1(i*w,tau) and Q2(i*w,tau)
U1 = varpi^4 - K2s*varpi^2 + K0s;
U2 = -K3s*varpi^3 + K1s*varpi;
V1 = -L2s*varpi^2 + L0s;
V2 = L1s*varpi;

Q1_iw = U1 + 1i*U2;
Q2_iw = V1 + 1i*V2;

% Partial derivatives wrt lambda evaluated at lambda = i*varpi
Q1_l = subs(diff(Q1_gen, lambda), lambda, 1i*varpi);
Q2_l = subs(diff(Q2_gen, lambda), lambda, 1i*varpi);

% Partial derivatives wrt tau evaluated at lambda = i*varpi (with L2'=L0'=0)
Q1_t = subs(K3p*lambda^3 + K2p*lambda^2 + K1p*lambda + K0p, lambda, 1i*varpi);
Q2_t = subs(L1p*lambda, lambda, 1i*varpi);

% Modulus function H(varpi,tau) = |Q1|^2 - |Q2|^2 and quartic F(varsigma)
s3_g = K3s^2 - 2*K2s;
s2_g = K2s^2 - L2s^2 + 2*K0s - 2*K1s*K3s;
s1_g = K1s^2 - L1s^2 - 2*K0s*K2s + 2*L0s*L2s;
s0_g = K0s^2 - L0s^2;
H_gen = expand((U1^2 + U2^2) - (V1^2 + V2^2));
F_gen = varsigma^4 + s3_g*varsigma^3 + s2_g*varsigma^2 + s1_g*varsigma + s0_g;
Fp_at_w2 = subs(diff(F_gen, varsigma), varsigma, varpi^2);

% Check H_w == 2*varpi*F'(varpi^2)
H_w = diff(H_gen, varpi);
all_pass = report_sym('H_varpi == 2*varpi*F''(varpi^2)', simplify(H_w - 2*varpi*Fp_at_w2), all_pass);

% Partial derivative H_tau (using chain rule with L2'=L0'=0)
H_t = diff(H_gen, K3s)*K3p + diff(H_gen, K2s)*K2p + diff(H_gen, K1s)*K1p ...
    + diff(H_gen, K0s)*K0p + diff(H_gen, L1s)*L1p;

% At a purely imaginary root h(i*varpi, tau_k) = 0, e^{-i*varpi*tau_k} = -Q1/Q2,
% and |Q1|^2 = |Q2|^2 = V0 := V1^2 + V2^2.
% Compute D := h_lambda / Q1 = Q1_l/Q1 - Q2_l/Q2 + tau_k
% and     N := h_tau    / Q1 = Q1_t/Q1 - Q2_t/Q2 + i*varpi.
D_sym = Q1_l/Q1_iw - Q2_l/Q2_iw + tau_k;
N_sym = Q1_t/Q1_iw - Q2_t/Q2_iw + 1i*varpi;

% Note: on the modulus manifold U1^2 + U2^2 = V1^2 + V2^2 = V0, replace |Q1|^2 by |Q2|^2
V0_sym = V1^2 + V2^2;
Q1_abs2 = U1^2 + U2^2;

% B1. Lemma 4 core identity:
%   Im(D) = Im(Q1_l*conj(Q1)/|Q1|^2 - Q2_l*conj(Q2)/|Q2|^2)
%   On |Q1|^2 = |Q2|^2 = V0, Im(D)*V0 == -varpi*F'(varpi^2)!
Im_D_num_on_manifold = simplify(imag(Q1_l*conj(Q1_iw)) - imag(Q2_l*conj(Q2_iw)));
all_pass = report_sym('Lemma 4: Im(h_lambda/Q1)*V0 == -varpi*F''(varpi^2)', ...
    simplify(Im_D_num_on_manifold + varpi*Fp_at_w2), all_pass);

% B2. Re(N) identity on |Q1|^2 = |Q2|^2 = V0:
%   Re(N)*V0 == H_tau / 2
Re_N_num_on_manifold = simplify(real(Q1_t*conj(Q1_iw)) - real(Q2_t*conj(Q2_iw)));
all_pass = report_sym('Re(h_tau/Q1)*V0 == H_tau / 2', ...
    simplify(Re_N_num_on_manifold - H_t/2), all_pass);

% B3. Phase partial derivatives theta_varpi and theta_tau from exp(-i*theta) = -Q1/Q2
%   Recall: -i*theta_w = i*(Q1_l/Q1 - Q2_l/Q2) => theta_w = -Re(Q1_l/Q1 - Q2_l/Q2)
%           -i*theta_t =   (Q1_t/Q1 - Q2_t/Q2) => theta_t = -Im(Q1_t/Q1 - Q2_t/Q2)
% Verify directly from tan(theta) = sin(theta)/cos(theta) = Im(Q1/Q2)/(-Re(Q1/Q2)):
%   d/dx [atan2(Im(Q1*conj(Q2)), -Re(Q1*conj(Q2)))] = (Re*dIm - Im*dRe)/(Re^2+Im^2)
%   where Z = -Q2/Q1 = exp(i*theta), so dZ/Z = i*dtheta => dtheta = Im(dZ/Z) = Im(dQ2/Q2 - dQ1/Q1)
%   Wait: since d(Q1(i*w))/dw = i*Q1_l, Im(i*Q2_l/Q2 - i*Q1_l/Q1) = Re(Q2_l/Q2 - Q1_l/Q1)!
theta_w_on_manifold = (real(Q2_l*conj(Q2_iw)) - real(Q1_l*conj(Q1_iw))) / V0_sym;
theta_t_on_manifold = (imag(Q2_t*conj(Q2_iw)) - imag(Q1_t*conj(Q1_iw))) / V0_sym;

% Verify Re(D) == tau_k - theta_varpi and Im(N) == varpi - theta_tau on |Q1|^2 = |Q2|^2 = V0
Re_D_on_manifold = (real(Q1_l*conj(Q1_iw)) - real(Q2_l*conj(Q2_iw))) / V0_sym + tau_k;
Im_N_on_manifold = (imag(Q1_t*conj(Q1_iw)) - imag(Q2_t*conj(Q2_iw))) / V0_sym + varpi;
all_pass = report_sym('Re(h_lambda/Q1) == tau_k - theta_varpi (on |Q1|=|Q2|)', ...
    simplify(Re_D_on_manifold - (tau_k - theta_w_on_manifold)), all_pass);
all_pass = report_sym('Im(h_tau/Q1) == varpi - theta_tau (on |Q1|=|Q2|)', ...
    simplify(Im_N_on_manifold - (varpi - theta_t_on_manifold)), all_pass);

% B4. Master Identity and Exact Transversality Formula (Beretta-Kuang Theorem 2.2)
% Along H(varpi(tau), tau) = 0, varpi'(tau_k) = -H_tau / H_varpi.
% Total derivative dtheta/dtau = theta_tau + theta_varpi * varpi'(tau_k).
% And T_n'(tau_k) = 1 - (dtheta/dtau - tau_k * varpi'(tau_k)) / varpi.
w_prime_sym     = -H_t / H_w;
theta_prime_sym = theta_t_on_manifold + theta_w_on_manifold * w_prime_sym;
Tn_prime_sym    = 1 - (theta_prime_sym - tau_k * w_prime_sym) / varpi;

% Construct D_m and N_m on the modulus manifold (where |Q1|^2 = |Q2|^2 = V0)
D_m = Re_D_on_manifold + 1i * (Im_D_num_on_manifold / V0_sym);
N_m = (Re_N_num_on_manifold / V0_sym) + 1i * Im_N_on_manifold;

% Check Master Identity: i*varpi'*D_m + N_m == i*varpi*T_n'(tau_k)
all_pass = report_sym('Master Identity: i*w''*(h_l/Q1) + (h_t/Q1) == i*w*T_n''', ...
    simplify(1i*w_prime_sym*D_m + N_m - 1i*varpi*Tn_prime_sym), all_pass);

% Check Exact Transversality Numerator:
%   -Re(N_m * conj(D_m)) * V0 == varpi^2 * F'(varpi^2) * T_n'(tau_k)
% Since dRe(lambda)/dtau = Re(-N_m/D_m) = -Re(N_m*conj(D_m))/|D_m|^2
% and |D_m|^2 = |h_lambda|^2 / V0, this proves:
%   dRe(lambda)/dtau = varpi^2 * F'(varsigma_*) * T_n'(tau_k) / |h_lambda|^2
% and simultaneously:
%   Re(dtau/dlambda) = Re(-D_m/N_m) = -Re(N_m*conj(D_m))/|N_m|^2
%                    = varpi^2 * F'(varsigma_*) * T_n'(tau_k) / |h_tau|^2.
neg_Re_NDbar = -(real(N_m)*real(D_m) + imag(N_m)*imag(D_m));
all_pass = report_sym('Lemma 5: -Re((h_t/Q1)*conj(h_l/Q1))*V0 == w^2*F''(w^2)*T_n''', ...
    simplify(neg_Re_NDbar * V0_sym - varpi^2 * Fp_at_w2 * Tn_prime_sym), all_pass);

% Verify directly that theta_w and theta_t match derivatives of atan2(sin(theta), cos(theta))!
sin_th_expr = ((K3s*L2s - L1s)*varpi^5 + (K2s*L1s - K3s*L0s - K1s*L2s)*varpi^3 + (K1s*L0s - K0s*L1s)*varpi) / V0_sym;
cos_th_expr = (L2s*varpi^6 + (K3s*L1s - K2s*L2s - L0s)*varpi^4 + (K0s*L2s + K2s*L0s - K1s*L1s)*varpi^2 - K0s*L0s) / V0_sym;
% Check sin_th == Im(Q1/Q2) and cos_th == -Re(Q1/Q2)
all_pass = report_sym('Eq.(26) sin(theta) == Im(Q1(i*w)/Q2(i*w))', ...
    simplify(sin_th_expr - imag(Q1_iw*conj(Q2_iw))/V0_sym), all_pass);
all_pass = report_sym('Eq.(26) cos(theta) == -Re(Q1(i*w)/Q2(i*w))', ...
    simplify(cos_th_expr + real(Q1_iw*conj(Q2_iw))/V0_sym), all_pass);
% Check exp(i*theta) == -Q2/Q1 on |Q1|=|Q2| (i.e. cos_th + i*sin_th == -Q2*conj(Q1)/V0)
all_pass = report_sym('exp(i*theta) == -Q2(i*w)/Q1(i*w) (fixes arg sign!)', ...
    simplify((cos_th_expr + 1i*sin_th_expr)*V0_sym + Q2_iw*conj(Q1_iw)), all_pass);
fprintf('\n');

%% 4. Group C: High-Precision Numerical Verification (Section 7 EE/Hopf Parameter Set)
fprintf('========================================================================\n');
fprintf('  [Group C] NUMERICAL VERIFICATION AT SECTION 7 EE/HOPF PARAMETERS\n');
fprintf('========================================================================\n');

par = struct('Upsilon',1.0, 'd',0.02, 'iota',1.0, 'delta',0.26, ...
             'gamma1',0.40, 'gamma2',0.55, 'nu1',0.20, 'nu2',0.05, ...
             'q',0.20, 'rho',0.10, 'k',0.50, 'p',0.23);

tau_max = (1/par.d) * log((par.Upsilon/par.d) * par.delta * (par.iota/(par.iota+par.d)) / (par.d+par.gamma1+par.nu1+par.q));
fprintf('  Endemic delay domain: tau in [0, tau_max), with tau_max = %.6f\n', tau_max);

% Scan globally on (0, 60) across BOTH positive root branches (varpi_-, varpi_+) and n = 0,1,2
% to verify tau_0_true is the unique minimum first stability-switch threshold!
taus_scan = linspace(0.05, 60.0, 6000);
crossings = [];
for rIdx = 1:2
    for nIdx = 0:2
        vals = arrayfun(@(tt) eval_Tn(par, tt, rIdx, nIdx), taus_scan);
        for ii = 1:numel(taus_scan)-1
            if isfinite(vals(ii)) && isfinite(vals(ii+1)) && vals(ii)*vals(ii+1) < 0
                % Distinguish smooth zero from 2*pi jump (jump magnitude ~ 2*pi/varpi > 10)
                if abs(vals(ii+1) - vals(ii)) < 5.0
                    tc = fzero(@(tt) eval_Tn(par, tt, rIdx, nIdx), [taus_scan(ii), taus_scan(ii+1)], ...
                        optimset('TolX', 1e-14));
                    st = eval_full_state(par, tc, rIdx, nIdx);
                    if st.res_h < 1e-10
                        crossings = [crossings; tc, rIdx, nIdx, st.varpi, st.Fprime, st.Tn_prime_exact, st.dRe_exact]; %#ok<AGROW>
                    end
                end
            end
        end
    end
end
crossings = sortrows(crossings, 1);

fprintf('\n[1] Genuine Hopf Crossings Found on tau in (0, 60] (n = 0, 1, 2; both branches):\n');
fprintf('    %-12s %-8s %-4s %-12s %-14s %-12s %-14s\n', ...
    'tau_k', 'branch', 'n', 'varpi_*', 'F''(varsigma)', 'T_n''(tau_k)', 'dRe(l)/dtau');
for ii = 1:size(crossings, 1)
    brName = 'varpi_-'; if crossings(ii,2) == 2, brName = 'varpi_+'; end
    fprintf('    %-12.6f %-8s %-4d %-12.8f %-+14.6e %-+12.6f %-+14.6e\n', ...
        crossings(ii,1), brName, crossings(ii,3), crossings(ii,4), crossings(ii,5), crossings(ii,6), crossings(ii,7));
end

tau_0_true = crossings(1, 1);
if abs(tau_0_true - 30.259262) > 1e-5 || crossings(1,2) ~= 2 || crossings(1,3) ~= 0
    all_pass = false;
    fprintf('  [FAIL] Minimum first Hopf crossing mismatch!\n');
else
    fprintf('  [PASS] Confirmed tau_0_true = %.6f (branch varpi_+, n = 0) is the MINIMUM first Hopf threshold!\n', tau_0_true);
end

% Detailed audit at tau_0_true (branch varpi_+, n=0)
st0 = eval_full_state(par, tau_0_true, 2, 0);

% Independent check 1: central finite difference for T_0'(tau_0_true) and varpi'(tau_0_true)
eps_fd = 1e-6;
st_p = eval_full_state(par, tau_0_true + eps_fd, 2, 0);
st_m = eval_full_state(par, tau_0_true - eps_fd, 2, 0);
Tn_prime_fd = (st_p.Tn - st_m.Tn) / (2*eps_fd);
w_prime_fd  = (st_p.varpi - st_m.varpi) / (2*eps_fd);

% Independent check 2: direct complex root tracking of h(lambda, tau_0_true +/- eps) = 0 via Newton
lam_p = newton_h(par, tau_0_true + eps_fd, 1i*st0.varpi);
lam_m = newton_h(par, tau_0_true - eps_fd, 1i*st0.varpi);
dlam_dtau_fd = (lam_p - lam_m) / (2*eps_fd);
dRe_fd = real(dlam_dtau_fd);

% Compare against the OLD erroneous shortcut (Q1_tau = 0, Q2_tau = -d*Q2)
dlam_old_shortcut = (1i*st0.varpi + par.d) * st0.Q2 * exp(-1i*st0.varpi*tau_0_true) / st0.h_lambda;
dRe_old_shortcut  = real(dlam_old_shortcut);

fprintf('\n[2] Detailed Exact Audit at TRUE First Hopf Threshold tau_0 = %.12f (varpi_+):\n', tau_0_true);
fprintf('    R_0(tau_0)                 = %.10f\n', st0.R0);
fprintf('    varpi_+                    = %.10f\n', st0.varpi);
fprintf('    varsigma_+ = varpi_+^2     = %.10f\n', st0.varsigma);
fprintf('    s3(tau_0)                  = %.10f\n', st0.s3);
fprintf('    s2(tau_0)                  = %.10f\n', st0.s2);
fprintf('    s1(tau_0)                  = %.10f\n', st0.s1);
fprintf('    s0(tau_0)                  = %.10f\n', st0.s0);
fprintf('    varsigma* (F''(v*)=0 min)   = %.10f\n', st0.varsigma_crit);
fprintf('    F(varsigma*)               = %.11f\n', st0.F_crit);
fprintf('    Delta_3(tau_0)             = %.10e  (> 0 => Q1+Q2 != 0)\n', st0.Delta3);
fprintf('    |h(i*varpi_+, tau_0)|      = %.3e\n', st0.res_h);
fprintf('    theta(tau_0) [rad]         = %.10f  (in (0, 2*pi))\n', st0.theta);
fprintf('    T_0(tau_0)                 = %.3e\n', st0.Tn);
fprintf('    F''(varsigma_+)             = %+.10e\n', st0.Fprime);
fprintf('    |dh/dlambda|_{i*varpi_+}   = %.10f  (> 0 => SIMPLE root, Lemma 4)\n', abs(st0.h_lambda));
fprintf('    |dh/dtau|_{i*varpi_+}      = %.10f\n', abs(st0.h_tau));
fprintf('    varpi''(tau_0)  exact / FD  = %+.10e / %+.10e (rel err = %.2e)\n', ...
    st0.w_prime_exact, w_prime_fd, abs(st0.w_prime_exact - w_prime_fd)/abs(st0.w_prime_exact));
fprintf('    T_0''(tau_0)    exact / FD  = %+.10f / %+.10f (rel err = %.2e)\n', ...
    st0.Tn_prime_exact, Tn_prime_fd, abs(st0.Tn_prime_exact - Tn_prime_fd)/abs(st0.Tn_prime_exact));
fprintf('    dRe(l)/dtau [direct -ht/hl]= %+.12e\n', st0.dRe_exact);
fprintf('    dRe(l)/dtau [Beretta-Kuang]= %+.12e  (diff = %.2e)\n', ...
    st0.dRe_BK, abs(st0.dRe_exact - st0.dRe_BK));
fprintf('    dRe(l)/dtau [root-track FD]= %+.12e  (rel err = %.2e)\n', ...
    dRe_fd, abs(st0.dRe_exact - dRe_fd)/abs(st0.dRe_exact));
fprintf('    Re(dtau/dl) [direct -hl/ht]= %+.12e\n', st0.Re_dtau_dl_exact);
fprintf('    Re(dtau/dl) [Beretta-Kuang]= %+.12e  (diff = %.2e)\n', ...
    st0.Re_dtau_dl_BK, abs(st0.Re_dtau_dl_exact - st0.Re_dtau_dl_BK));
fprintf('    sign(F''(v+))*sign(T_0''(t0))= %+d  (== sign(dRe(l)/dtau) == %+d)\n', ...
    sign(st0.Fprime)*sign(st0.Tn_prime_exact), sign(st0.dRe_exact));
fprintf('    [Compare OLD wrong shortcut]: dRe_old = %+.12e (relative error = %.2f%%!)\n', ...
    dRe_old_shortcut, 100*abs(dRe_old_shortcut - st0.dRe_exact)/abs(st0.dRe_exact));

% Assertions at tau_0_true
ok_num = true;
ok_num = ok_num && (st0.res_h < 1e-11);
ok_num = ok_num && (abs(st0.Tn) < 1e-11);
ok_num = ok_num && (abs(st0.h_lambda) > 1e-3);
ok_num = ok_num && (abs(st0.dRe_exact - st0.dRe_BK) < 1e-14);
ok_num = ok_num && (abs(st0.Re_dtau_dl_exact - st0.Re_dtau_dl_BK) < 1e-10);
ok_num = ok_num && (abs(st0.dRe_exact - dRe_fd)/abs(st0.dRe_exact) < 1e-7);
ok_num = ok_num && (abs(st0.Tn_prime_exact - Tn_prime_fd)/abs(st0.Tn_prime_exact) < 1e-7);
ok_num = ok_num && (st0.dRe_exact > 0) && (st0.Fprime > 0) && (st0.Tn_prime_exact > 0);
if ok_num
    fprintf('  [PASS] All exact, Beretta-Kuang, and root-tracking numerical assertions PASSED at tau_0_true!\n');
else
    all_pass = false;
    fprintf('  [FAIL] Numerical assertions failed at tau_0_true!\n');
end

% Detailed audit at the legacy phase-wrap discontinuity tau_jump = 30.511589 (branch varpi_-)
tau_jump = fzero(@(tt) eval_Delta3(par, tt), [30.4, 30.6], optimset('TolX', 1e-14));
st_j  = eval_full_state(par, tau_jump, 1, 0);
st_jm = eval_full_state(par, tau_jump - 1e-6, 1, 0);
st_jp = eval_full_state(par, tau_jump + 1e-6, 1, 0);

fprintf('\n[3] Comparison Point: Legacy 2*pi Phase-Wrap Discontinuity tau_jump = %.12f (varpi_-):\n', tau_jump);
fprintf('    Delta_3(tau_jump)          = %.3e  (EXACT zero of Delta_3(tau)!)\n', st_j.Delta3);
fprintf('    varpi_-                    = %.10f | varsigma_- = %.10f\n', st_j.varpi, st_j.varsigma);
fprintf('    |Q1(i*w_-) + Q2(i*w_-)|    = %.3e  (=> -Q2/Q1 = +1, theta wraps 2*pi -> 0)\n', abs(st_j.Q1 + st_j.Q2));
fprintf('    T_0(tau_jump - 1e-6)       = %+.6f  (theta = %.6f rad)\n', st_jm.Tn, st_jm.theta);
fprintf('    T_0(tau_jump + 1e-6)       = %+.6f  (theta = %.6f rad)\n', st_jp.Tn, st_jp.theta);
fprintf('    |h(i*varpi_-, tau_jump)|   = %.6e  (!= 0 => NOT a Hopf root!)\n', st_j.res_h);
fprintf('    s1(tau_jump)               = %.10f (Submitted MS: -0.0105407)\n', st_j.s1);
fprintf('    varsigma*(tau_jump)        = %.10f (Submitted MS:  0.03361039)\n', st_j.varsigma_crit);
fprintf('    F(varsigma*(tau_jump))     = %.11f (Submitted MS: -0.00001497696)\n', st_j.F_crit);

if abs(tau_jump - 30.511589) < 1e-5 && abs(st_j.Q1 + st_j.Q2) < 1e-10 && st_j.res_h > 1e-2
    fprintf('  [PASS] Confirmed 30.511589 is the Delta_3=0 phase-wrap jump on varpi_- (|h| = %.4e != 0).\n', st_j.res_h);
else
    all_pass = false;
    fprintf('  [FAIL] Comparison point verification failed!\n');
end

fprintf('\n========================================================================\n');
if all_pass
    fprintf('  OVERALL VERDICT: ALL SYMBOLIC & NUMERICAL CHECKS PASSED!\n');
else
    fprintf('  OVERALL VERDICT: ONE OR MORE CHECKS FAILED!\n');
end
fprintf('========================================================================\n');

if ~all_pass
    error('verify_hopf_transversality:Failed', 'One or more verification checks failed.');
end

%% ======================== Helper Functions ========================
function ok = report_sym(label, expr_diff, ok_in)
    is_z = isAlways(expr_diff == 0, 'Unknown', 'false');
    if ~is_z
        is_z = isequal(simplify(expr_diff), sym(0));
    end
    if is_z
        fprintf('  [PASS] %-58s : diff == 0\n', label);
        ok = ok_in;
    else
        fprintf('  [FAIL] %-58s : diff = %s\n', label, char(simplify(expr_diff)));
        ok = false;
    end
end

function [K3,K2,K1,K0,L2,L1,L0,K3p,K2p,K1p,K0p,L1p,R0] = eval_KL_and_derivs(par, tau_val)
    d = par.d; iota = par.iota; rho = par.rho; delta = par.delta; k = par.k; p = par.p;
    g = par.gamma1 + par.nu1 + par.q;
    muI = d + g;
    zeta = delta + k*p/rho;
    K0i = (iota / (iota + d)) * exp(-d*tau_val);
    R0 = (par.Upsilon / d) * delta * K0i / muI;
    S = muI / (delta * K0i);
    I = (par.Upsilon - d*S) / (zeta * S);
    M = (p / rho) * I;
    U = delta*I + k*M;
    Up = -d * (d + U);
    Mp = (p / (rho * zeta)) * Up;

    P = conv(conv([1, d+U], [1, rho]), conv([1, d+iota], [1, d+g]));
    K3 = P(2); K2 = P(3); K1 = P(4); K0 = P(5);
    cL = -(iota + d) * (d + g);
    L2 = cL;
    L1 = cL * (d + rho + k*M);
    L0 = cL * d * rho;

    K3p = Up;
    K2p = Up * (2*d + rho + iota + g);
    K1p = Up * (d*(d + 2*rho + iota + g) + rho*iota + rho*g + iota*g);
    K0p = Up * rho * (iota + d) * (d + g);
    L1p = cL * k * Mp;
end

function D3 = eval_Delta3(par, tau_val)
    [K3,K2,K1,K0,L2,L1,L0] = eval_KL_and_derivs(par, tau_val);
    D3 = K3*(K2+L2)*(K1+L1) - (K1+L1)^2 - K3^2*(K0+L0);
end

function val = eval_Tn(par, tau_val, rIdx, nIdx)
    st = eval_full_state(par, tau_val, rIdx, nIdx);
    val = st.Tn;
end

function st = eval_full_state(par, tau_val, rIdx, nIdx)
    [K3,K2,K1,K0,L2,L1,L0,K3p,K2p,K1p,K0p,L1p,R0] = eval_KL_and_derivs(par, tau_val);
    s3 = K3^2 - 2*K2;
    s2 = K2^2 - L2^2 + 2*K0 - 2*K1*K3;
    s1 = K1^2 - L1^2 - 2*K0*K2 + 2*L0*L2;
    s0 = K0^2 - L0^2;

    st.R0 = R0; st.s3 = s3; st.s2 = s2; st.s1 = s1; st.s0 = s0;
    st.Delta3 = K3*(K2+L2)*(K1+L1) - (K1+L1)^2 - K3^2*(K0+L0);

    r_crit = roots([4, 3*s3, 2*s2, s1]);
    r_crit = real(r_crit(abs(imag(r_crit)) < 1e-10 & real(r_crit) > 1e-12));
    if isempty(r_crit)
        st.varsigma_crit = NaN; st.F_crit = NaN;
    else
        Fvals = r_crit.^4 + s3*r_crit.^3 + s2*r_crit.^2 + s1*r_crit + s0;
        [st.F_crit, id] = min(Fvals);
        st.varsigma_crit = r_crit(id);
    end

    rF = roots([1, s3, s2, s1, s0]);
    vPos = sort(real(rF(abs(imag(rF)) < 1e-10 & real(rF) > 1e-12)));
    if numel(vPos) < rIdx
        st.Tn = NaN; st.varpi = NaN; st.varsigma = NaN; st.Fprime = NaN;
        st.theta = NaN; st.res_h = NaN; st.Tn_prime_exact = NaN; st.dRe_exact = NaN;
        return;
    end

    v = vPos(rIdx);
    w = sqrt(v);
    iw = 1i*w;
    Q1 = iw^4 + K3*iw^3 + K2*iw^2 + K1*iw + K0;
    Q2 = L2*iw^2 + L1*iw + L0;
    Q1_l = 4*iw^3 + 3*K3*iw^2 + 2*K2*iw + K1;
    Q2_l = 2*L2*iw + L1;
    Q1_t = K3p*iw^3 + K2p*iw^2 + K1p*iw + K0p;
    Q2_t = L1p*iw;

    theta = mod(angle(-Q2 / Q1), 2*pi);
    Tn = tau_val - (theta + 2*nIdx*pi) / w;
    Fp = 4*v^3 + 3*s3*v^2 + 2*s2*v + s1;

    % Partial derivatives of H(w, tau) = |Q1|^2 - |Q2|^2
    H_w = 2*w*Fp;
    H_t = 2*(real(Q1_t*conj(Q1)) - real(Q2_t*conj(Q2)));
    w_prime = -H_t / H_w;

    % Partial derivatives of theta = arg(-Q2/Q1)
    V0 = abs(Q2)^2;
    theta_w = (real(Q2_l*conj(Q2)) - real(Q1_l*conj(Q1))) / V0;
    theta_t = (imag(Q2_t*conj(Q2)) - imag(Q1_t*conj(Q1))) / V0;
    theta_prime = theta_t + theta_w * w_prime;
    Tn_prime = 1 - (theta_prime*w - (theta + 2*nIdx*pi)*w_prime) / w^2;

    % Exact h_lambda and h_tau at (i*w, tau)
    exp_m = exp(-iw * tau_val);
    h_l = Q1_l + (Q2_l - tau_val*Q2) * exp_m;
    h_t = Q1_t + (Q2_t - iw*Q2) * exp_m;

    st.varpi = w; st.varsigma = v; st.Fprime = Fp;
    st.Q1 = Q1; st.Q2 = Q2; st.theta = theta; st.Tn = Tn;
    st.res_h = abs(Q1 + Q2*exp_m);
    st.h_lambda = h_l; st.h_tau = h_t;
    st.w_prime_exact = w_prime;
    st.Tn_prime_exact = Tn_prime;
    st.dRe_exact = real(-h_t / h_l);
    st.dRe_BK    = (w^2 * Fp * Tn_prime) / abs(h_l)^2;
    st.Re_dtau_dl_exact = real(-h_l / h_t);
    st.Re_dtau_dl_BK    = (w^2 * Fp * Tn_prime) / abs(h_t)^2;
end

function lam = newton_h(par, tau_val, lam0)
    [K3,K2,K1,K0,L2,L1,L0] = eval_KL_and_derivs(par, tau_val);
    lam = lam0;
    for iter = 1:30
        Q1   = lam^4 + K3*lam^3 + K2*lam^2 + K1*lam + K0;
        Q2   = L2*lam^2 + L1*lam + L0;
        Q1_l = 4*lam^3 + 3*K3*lam^2 + 2*K2*lam + K1;
        Q2_l = 2*L2*lam + L1;
        em   = exp(-lam*tau_val);
        f    = Q1 + Q2*em;
        df   = Q1_l + (Q2_l - tau_val*Q2)*em;
        step = f / df;
        lam  = lam - step;
        if abs(step) < 1e-15, break; end
    end
end
