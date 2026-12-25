function sol = solve_age_pde(par, ic, opt)
% SOLVE_AGE_PDE Unified age-structured PDE solver with exact reduced DDE cross-verification.
%
% Consolidates legacy duplicate scripts (classical_PDE_form.m & compute_initial.m) into a
% single high-accuracy solver for the decoupled S-S_m-E-I-Q-R-M system:
%   dS/dt   = Upsilon - d*S - delta*S*I - k*S*M + eta*S_m
%   dS_m/dt = k*S*M - (d + eta)*S_m
%   dE/dt + dE/da = -(d + iota(a))*E,   E(t,0) = delta*S(t)*I(t)
%   dI/dt   = int_0^inf iota(a)*E(t,a) da - (d + gamma1 + nu1 + q)*I
%   dQ/dt   = q*I - (d + gamma2 + nu2)*Q         (decoupled pure infected quarantine)
%   dR/dt   = gamma1*I + gamma2*Q - d*R
%   dM/dt   = p*I - rho*M
%
% Solver modes (opt.solver):
%   'pde'         : Characteristic/upwind age-structured PDE solver (default CFL = ht/ha = 1,
%                   exact exponential hazard integration along characteristics, trapezoidal
%                   quadrature strictly on [tau, Amax], Heun RK2 ODE coupling).
%   'dde'         : Exact reduced DDE via dde23 tracking E2(t) = int_tau^inf E(t,a) da
%                   with exact initial-age characteristic inflow for 0 <= t < tau.
%   'ode_nodelay' : Memoryless ODE with tau = 0 (progression rate = par.iota).
%   'ode_mean'    : Memoryless ODE matching the mean incubation period tau + 1/iota
%                   via effective exponential progression rate iota_eff = iota / (1 + iota*tau).
%   'ode_sir_media': Immediate-infection media ODE (Chang et al. 2020 baseline, no E class).
%
% Verification option:
%   opt.verify_dde = true (default false): automatically runs the exact reduced DDE ('dde')
%   on identical parameters & initial data and returns relative L2 / Linf errors in sol.dde_check.

if nargin < 3 || isempty(opt)
    opt = struct();
end

%% 1) Parse Defaults
solver     = get_opt(opt, 'solver',      'pde');
Tend       = get_opt(opt, 'Tend',        get_opt(par, 'Tend', 150.0));
Amax       = get_opt(opt, 'Amax',        get_opt(par, 'Amax', 100.0));
ha         = get_opt(opt, 'ha',          0.025);
ht         = get_opt(opt, 'ht',          ha);        % Default CFL = ht/ha = 1 (zero upwind diffusion)
nSnapTgt   = get_opt(opt, 'nSnap',       600);
nAgePlot   = get_opt(opt, 'nAgePlot',    120);
saveSurf   = get_opt(opt, 'saveSurf',    true);
verifyDDE  = get_opt(opt, 'verify_dde',  false);
tEval      = get_opt(opt, 'tEval',       []);
relTol     = get_opt(opt, 'RelTol',      1e-7);
absTol     = get_opt(opt, 'AbsTol',      1e-9);
legacyQ    = get_opt(opt, 'legacy_Q',    false);

eta = get_opt(par, 'eta', 0.0);
muI = par.d + par.gamma1 + par.nu1 + par.q;
muQ = par.d + par.gamma2 + par.nu2;

% Initial conditions
S0_ic  = ic.S0;
I0_ic  = ic.I0;
Q0_ic  = ic.Q0;
M0_ic  = ic.M0;
Sm0_ic = get_opt(ic, 'Sm0',    0.0);
R0_ic  = get_opt(ic, 'R0_pop', 0.0);
E0_fun = ic.E0_fun;

%% 2) Dispatch by Solver Mode
switch lower(solver)
    case 'pde'
        sol = run_pde_solver(par, eta, muI, muQ, S0_ic, I0_ic, Q0_ic, M0_ic, Sm0_ic, R0_ic, E0_fun, ...
                             Tend, Amax, ht, ha, nSnapTgt, nAgePlot, saveSurf, legacyQ, tEval);
    case 'dde'
        sol = run_exact_dde(par, eta, muI, muQ, S0_ic, I0_ic, Q0_ic, M0_ic, Sm0_ic, R0_ic, E0_fun, ...
                            Tend, Amax, relTol, absTol, legacyQ, tEval);
    case 'ode_nodelay'
        sol = run_exp_ode(par, eta, muI, muQ, par.iota, S0_ic, I0_ic, Q0_ic, M0_ic, Sm0_ic, R0_ic, E0_fun, ...
                          Tend, Amax, relTol, absTol, legacyQ, tEval);
    case 'ode_mean'
        iota_eff = par.iota / (1.0 + par.iota * par.tau);
        sol = run_exp_ode(par, eta, muI, muQ, iota_eff, S0_ic, I0_ic, Q0_ic, M0_ic, Sm0_ic, R0_ic, E0_fun, ...
                          Tend, Amax, relTol, absTol, legacyQ, tEval);
    case 'ode_sir_media'
        sol = run_immediate_ode(par, eta, muI, muQ, S0_ic, I0_ic, Q0_ic, M0_ic, Sm0_ic, R0_ic, E0_fun, ...
                                Tend, Amax, relTol, absTol, legacyQ, tEval);
    otherwise
        error('solve_age_pde:UnknownSolver', 'Unknown solver mode: %s', solver);
end

%% 3) Optional PDE-vs-Exact-DDE Cross-Verification
if verifyDDE && strcmpi(solver, 'pde')
    t_chk = linspace(0, Tend, min(2001, numel(sol.t))).';
    sol_d = run_exact_dde(par, eta, muI, muQ, S0_ic, I0_ic, Q0_ic, M0_ic, Sm0_ic, R0_ic, E0_fun, ...
                          Tend, Amax, 1e-8, 1e-10, legacyQ, t_chk);
    S_p = interp1(sol.t, sol.S, t_chk, 'linear');
    I_p = interp1(sol.t, sol.I, t_chk, 'linear');
    Q_p = interp1(sol.t, sol.Q, t_chk, 'linear');
    M_p = interp1(sol.t, sol.M, t_chk, 'linear');

    chk = struct();
    chk.rel_L2_S   = norm(S_p - sol_d.S) / max(norm(sol_d.S), 1e-12);
    chk.rel_L2_I   = norm(I_p - sol_d.I) / max(norm(sol_d.I), 1e-12);
    chk.rel_L2_Q   = norm(Q_p - sol_d.Q) / max(norm(sol_d.Q), 1e-12);
    chk.rel_L2_M   = norm(M_p - sol_d.M) / max(norm(sol_d.M), 1e-12);
    chk.rel_Linf_I = max(abs(I_p - sol_d.I)) / max(max(abs(sol_d.I)), 1e-12);
    chk.max_rel_L2 = max([chk.rel_L2_S, chk.rel_L2_I, chk.rel_L2_Q, chk.rel_L2_M]);
    sol.dde_check  = chk;
end

end

%% ===================== 1) Characteristic / Upwind Age-PDE Solver =====================

function sol = run_pde_solver(par, eta, muI, muQ, S0, I0, Q0, M0, Sm0, R0_p, E0_fun, ...
                              Tend, Amax, ht, ha, nSnapTgt, nAgePlot, saveSurf, legacyQ, tEval)
    CFL = ht / ha;
    if CFL > 1.0 + 1e-12
        error('solve_age_pde:CFLViolation', 'CFL = ht/ha = %.4f exceeds 1.0.', CFL);
    end
    isExactChar = abs(CFL - 1.0) < 1e-12;

    Nt = round(Tend / ht) + 1;
    Na = round(Amax / ha) + 1;
    t  = (0:Nt-1).' * ht;
    a  = (0:Na-1).' * ha;

    % Precompute exact integrated hazard along each age cell [a_{j-1}, a_j]
    tau = par.tau;
    d   = par.d;
    iot = par.iota;

    if isExactChar
        % Cohort shifts exactly from a_{j-1} to a_j over dt = ha
        a_lo = a(1:end-1);
        a_hi = a(2:end);
        post_overlap = max(0.0, a_hi - max(a_lo, tau));
        hazard_step  = d * ha + iot * post_overlap;
        decay_step   = exp(-hazard_step);
    else
        % General CFL < 1 upwind with cell-averaged exit rate
        varrho_vec = d + iot * (a >= tau);
        decay_gen  = exp(-ht * varrho_vec(2:end));
    end

    % Precompute exact quadrature indices for G(t) = int_tau^Amax iota * E(t,a) da
    k_tau = find(a >= tau - 1e-12, 1, 'first');
    if isempty(k_tau)
        has_post = false;
        exact_node = true;
        w_straddle = 0.0;
    else
        has_post = true;
        exact_node = (k_tau == 1) || (abs(a(k_tau) - tau) < 1e-10);
        if ~exact_node
            w_straddle = (tau - a(k_tau - 1)) / ha; % in (0, 1)
            dx_part    = a(k_tau) - tau;
        end
    end

    % Allocate outputs
    S  = zeros(Nt, 1); I  = zeros(Nt, 1); Q  = zeros(Nt, 1);
    M  = zeros(Nt, 1); Sm = zeros(Nt, 1); R  = zeros(Nt, 1);
    Ebar = zeros(Nt, 1); inc_rate = zeros(Nt, 1);

    S(1) = S0; I(1) = I0; Q(1) = Q0; M(1) = M0; Sm(1) = Sm0; R(1) = R0_p;
    E_curr = max(E0_fun(a), 0.0);
    E_curr = E_curr(:);
    Ebar(1) = ha * (0.5*E_curr(1) + sum(E_curr(2:end-1)) + 0.5*E_curr(end));

    % Snapshot storage for 3D surface E(t,a)
    if saveSurf
        age_stride = max(1, floor(Na / nAgePlot));
        a_idx      = 1:age_stride:Na;
        if a_idx(end) ~= Na, a_idx(end+1) = Na; end
        a_snap     = a(a_idx);
        plotSkip   = max(1, floor((Nt - 1) / nSnapTgt));
        snapSteps  = [1:plotSkip:Nt];
        if snapSteps(end) ~= Nt, snapSteps(end+1) = Nt; end
        nSnap      = numel(snapSteps);
        E_snap     = zeros(nSnap, numel(a_idx));
        t_snap     = zeros(nSnap, 1);
        nextSnap   = 1;
        E_snap(1,:) = E_curr(a_idx).';
        t_snap(1)   = t(1);
        nextSnap    = 2;
    else
        a_snap = []; t_snap = []; E_snap = [];
    end

    % Helper to compute G = int_tau^Amax iota * E(t,a) da
    function Gval = compute_G(Evec)
        if ~has_post
            Gval = 0.0;
            return;
        end
        if k_tau < Na
            tail_int = ha * (0.5*Evec(k_tau) + sum(Evec(k_tau+1:Na-1)) + 0.5*Evec(Na));
        else
            tail_int = 0.0;
        end
        if ~exact_node
            E_at_tau = (1.0 - w_straddle) * Evec(k_tau - 1) + w_straddle * Evec(k_tau);
            part_int = 0.5 * dx_part * (E_at_tau + Evec(k_tau));
            Gval = iot * (part_int + tail_int);
        else
            Gval = iot * tail_int;
        end
    end

    G_curr = compute_G(E_curr);
    inc_rate(1) = G_curr;
    E_next = zeros(Na, 1);

    % Time-stepping loop (Heun RK2 for ODEs + exact characteristic/upwind transport for E)
    Ups = par.Upsilon; del = par.delta; kk = par.k; pp = par.p; rr = par.rho;
    qq = par.q; g1 = par.gamma1; g2 = par.gamma2;

    for n = 1:Nt-1
        Sn = S(n); In = I(n); Qn = Q(n); Mn = M(n); Smn = Sm(n); Rn = R(n);

        % Stage 1 derivatives at t_n
        dS1  = Ups - d*Sn - del*Sn*In - kk*Sn*Mn + eta*Smn;
        dSm1 = kk*Sn*Mn - (d + eta)*Smn;
        dI1  = G_curr - muI*In;
        if legacyQ
            dQ1 = qq*In + kk*Sn*Mn - muQ*Qn;
        else
            dQ1 = qq*In - muQ*Qn;
        end
        dR1  = g1*In + g2*Qn - d*Rn;
        dM1  = pp*In - rr*Mn;

        % Predictor state
        Sp  = max(Sn  + ht*dS1,  0.0);
        Smp = max(Smn + ht*dSm1, 0.0);
        Ip  = max(In  + ht*dI1,  0.0);
        Qp  = max(Qn  + ht*dQ1,  0.0);
        Rp  = max(Rn  + ht*dR1,  0.0);
        Mp  = max(Mn  + ht*dM1,  0.0);

        % Advance age-structured E to t_{n+1}
        if isExactChar
            E_next(2:end) = E_curr(1:end-1) .* decay_step;
        else
            transport     = E_curr(2:end) - CFL * (E_curr(2:end) - E_curr(1:end-1));
            E_next(2:end) = max(transport, 0.0) .* decay_gen;
        end
        E_next(1) = del * Sp * Ip;
        G_next = compute_G(E_next);

        % Stage 2 derivatives at t_{n+1}
        dS2  = Ups - d*Sp - del*Sp*Ip - kk*Sp*Mp + eta*Smp;
        dSm2 = kk*Sp*Mp - (d + eta)*Smp;
        dI2  = G_next - muI*Ip;
        if legacyQ
            dQ2 = qq*Ip + kk*Sp*Mp - muQ*Qp;
        else
            dQ2 = qq*Ip - muQ*Qp;
        end
        dR2  = g1*Ip + g2*Qp - d*Rp;
        dM2  = pp*Ip - rr*Mp;

        % Heun corrector update
        S(n+1)  = max(Sn  + 0.5*ht*(dS1  + dS2),  0.0);
        Sm(n+1) = max(Smn + 0.5*ht*(dSm1 + dSm2), 0.0);
        I(n+1)  = max(In  + 0.5*ht*(dI1  + dI2),  0.0);
        Q(n+1)  = max(Qn  + 0.5*ht*(dQ1  + dQ2),  0.0);
        R(n+1)  = max(Rn  + 0.5*ht*(dR1  + dR2),  0.0);
        M(n+1)  = max(Mn  + 0.5*ht*(dM1  + dM2),  0.0);

        % Consistent boundary value at corrected state
        E_next(1) = del * S(n+1) * I(n+1);
        if tau < ha
            G_next = compute_G(E_next);
        end

        E_curr = E_next;
        G_curr = G_next;
        inc_rate(n+1) = G_curr;
        Ebar(n+1)     = ha * (0.5*E_curr(1) + sum(E_curr(2:end-1)) + 0.5*E_curr(end));

        if saveSurf && nextSnap <= nSnap && (n + 1) == snapSteps(nextSnap)
            E_snap(nextSnap, :) = E_curr(a_idx).';
            t_snap(nextSnap)    = t(n+1);
            nextSnap = nextSnap + 1;
        end
    end

    cum_inc = cumtrapz(t, inc_rate);
    cum_iso = cumtrapz(t, qq * I);

    if ~isempty(tEval)
        tEval = tEval(:);
        S        = interp1(t, S, tEval, 'linear');
        I        = interp1(t, I, tEval, 'linear');
        Q        = interp1(t, Q, tEval, 'linear');
        M        = interp1(t, M, tEval, 'linear');
        Sm       = interp1(t, Sm, tEval, 'linear');
        R        = interp1(t, R, tEval, 'linear');
        Ebar     = interp1(t, Ebar, tEval, 'linear');
        inc_rate = interp1(t, inc_rate, tEval, 'linear');
        cum_inc  = interp1(t, cum_inc, tEval, 'linear');
        cum_iso  = interp1(t, cum_iso, tEval, 'linear');
        t        = tEval;
    end

    sol = struct('t', t, 'S', S, 'I', I, 'Q', Q, 'M', M, 'Sm', Sm, 'R', R, ...
                 'Ebar', Ebar, 'inc_rate', inc_rate, 'cum_inc', cum_inc, 'cum_iso', cum_iso, ...
                 'a_snap', a_snap, 't_snap', t_snap, 'E_snap', E_snap, ...
                 'CFL', CFL, 'ht', ht, 'ha', ha, 'solver', 'pde');
end

%% ===================== 2) Exact Reduced DDE Solver (E_2 reduction via dde23) =====================

function sol = run_exact_dde(par, eta, muI, muQ, S0, I0, Q0, M0, Sm0, R0_p, E0_fun, ...
                             Tend, Amax, relTol, absTol, legacyQ, tEval)
    tau = par.tau;
    if tau <= 1e-12
        sol = run_exp_ode(par, eta, muI, muQ, par.iota, S0, I0, Q0, M0, Sm0, R0_p, E0_fun, ...
                          Tend, Amax, relTol, absTol, legacyQ, tEval);
        sol.solver = 'dde';
        return;
    end

    % Initial post-delay exposed total E2(0) = int_tau^Amax E0(a) da
    a_fine = linspace(tau, Amax, 4001);
    E2_0   = trapz(a_fine, max(E0_fun(a_fine), 0.0));
    y0     = [S0; E2_0; I0; Q0; M0; Sm0; R0_p];
    hist_fn = @(~) y0;

    exp_dtau = exp(-par.d * tau);
    opts = ddeset('RelTol', relTol, 'AbsTol', absTol, 'Jumps', tau);

    function dy = dde_rhs(t, y, Z)
        Sv = y(1); E2v = y(2); Iv = y(3); Qv = y(4); Mv = y(5); Smv = y(6); Rv = y(7);
        if t < tau
            E_tau = max(E0_fun(tau - t), 0.0) * exp(-par.d * t);
        else
            E_tau = par.delta * exp_dtau * Z(1,1) * Z(3,1);
        end
        dS  = par.Upsilon - par.d*Sv - par.delta*Sv*Iv - par.k*Sv*Mv + eta*Smv;
        dE2 = E_tau - (par.d + par.iota)*E2v;
        dI  = par.iota*E2v - muI*Iv;
        if legacyQ
            dQ = par.q*Iv + par.k*Sv*Mv - muQ*Qv;
        else
            dQ = par.q*Iv - muQ*Qv;
        end
        dM  = par.p*Iv - par.rho*Mv;
        dSm = par.k*Sv*Mv - (par.d + eta)*Smv;
        dR  = par.gamma1*Iv + par.gamma2*Qv - par.d*Rv;
        dy  = [dS; dE2; dI; dQ; dM; dSm; dR];
    end

    dsol = dde23(@dde_rhs, tau, hist_fn, [0, Tend], opts);
    if isempty(tEval)
        t = linspace(0, Tend, 3001).';
    else
        t = tEval(:);
    end
    Y = deval(dsol, t).';
    Y = max(Y, 0.0);

    inc_rate = par.iota * Y(:,2);
    sol = struct('t', t, 'S', Y(:,1), 'E2', Y(:,2), 'I', Y(:,3), 'Q', Y(:,4), ...
                 'M', Y(:,5), 'Sm', Y(:,6), 'R', Y(:,7), ...
                 'inc_rate', inc_rate, 'cum_inc', cumtrapz(t, inc_rate), ...
                 'cum_iso', cumtrapz(t, par.q * Y(:,3)), 'solver', 'dde');
end

%% ===================== 3) Exponential-Residence ODE Solver (No-Delay / Mean-Matched) =====================

function sol = run_exp_ode(par, eta, muI, muQ, iota_use, S0, I0, Q0, M0, Sm0, R0_p, E0_fun, ...
                           Tend, Amax, relTol, absTol, legacyQ, tEval)
    a_fine = linspace(0, Amax, 4001);
    Ebar_0 = trapz(a_fine, max(E0_fun(a_fine), 0.0));
    y0     = [S0; Ebar_0; I0; Q0; M0; Sm0; R0_p];
    opts   = odeset('RelTol', relTol, 'AbsTol', absTol, 'NonNegative', 1:7);

    function dy = ode_rhs(~, y)
        Sv = y(1); Ev = y(2); Iv = y(3); Qv = y(4); Mv = y(5); Smv = y(6); Rv = y(7);
        dS  = par.Upsilon - par.d*Sv - par.delta*Sv*Iv - par.k*Sv*Mv + eta*Smv;
        dE  = par.delta*Sv*Iv - (par.d + iota_use)*Ev;
        dI  = iota_use*Ev - muI*Iv;
        if legacyQ
            dQ = par.q*Iv + par.k*Sv*Mv - muQ*Qv;
        else
            dQ = par.q*Iv - muQ*Qv;
        end
        dM  = par.p*Iv - par.rho*Mv;
        dSm = par.k*Sv*Mv - (par.d + eta)*Smv;
        dR  = par.gamma1*Iv + par.gamma2*Qv - par.d*Rv;
        dy  = [dS; dE; dI; dQ; dM; dSm; dR];
    end

    osol = ode45(@ode_rhs, [0, Tend], y0, opts);
    if isempty(tEval)
        t = linspace(0, Tend, 3001).';
    else
        t = tEval(:);
    end
    Y = deval(osol, t).';
    Y = max(Y, 0.0);

    inc_rate = iota_use * Y(:,2);
    sol = struct('t', t, 'S', Y(:,1), 'Ebar', Y(:,2), 'I', Y(:,3), 'Q', Y(:,4), ...
                 'M', Y(:,5), 'Sm', Y(:,6), 'R', Y(:,7), ...
                 'inc_rate', inc_rate, 'cum_inc', cumtrapz(t, inc_rate), ...
                 'cum_iso', cumtrapz(t, par.q * Y(:,3)), 'solver', 'ode_exp', ...
                 'iota_eff', iota_use);
end

%% ===================== 4) Immediate-Infection Media ODE (Chang et al. 2020 Baseline) =====================

function sol = run_immediate_ode(par, eta, muI, muQ, S0, I0, Q0, M0, Sm0, R0_p, E0_fun, ...
                                 Tend, Amax, relTol, absTol, legacyQ, tEval)
% Immediate S -> I transition without incubation delay (Chang et al. 2020 baseline structure).
% Any initial exposed mass Ebar(0) is added to initial I(0) or omitted per initial consistency;
% here we conserve total infected pool I_eff(0) = I0 + Ebar(0) when E0_fun > 0.
    a_fine = linspace(0, Amax, 2001);
    Ebar_0 = trapz(a_fine, max(E0_fun(a_fine), 0.0));
    y0     = [S0; I0 + Ebar_0; Q0; M0; Sm0; R0_p];
    opts   = odeset('RelTol', relTol, 'AbsTol', absTol, 'NonNegative', 1:6);

    function dy = sir_rhs(~, y)
        Sv = y(1); Iv = y(2); Qv = y(3); Mv = y(4); Smv = y(5); Rv = y(6);
        dS  = par.Upsilon - par.d*Sv - par.delta*Sv*Iv - par.k*Sv*Mv + eta*Smv;
        dI  = par.delta*Sv*Iv - muI*Iv;
        if legacyQ
            dQ = par.q*Iv + par.k*Sv*Mv - muQ*Qv;
        else
            dQ = par.q*Iv - muQ*Qv;
        end
        dM  = par.p*Iv - par.rho*Mv;
        dSm = par.k*Sv*Mv - (par.d + eta)*Smv;
        dR  = par.gamma1*Iv + par.gamma2*Qv - par.d*Rv;
        dy  = [dS; dI; dQ; dM; dSm; dR];
    end

    osol = ode45(@sir_rhs, [0, Tend], y0, opts);
    if isempty(tEval)
        t = linspace(0, Tend, 3001).';
    else
        t = tEval(:);
    end
    Y = deval(osol, t).';
    Y = max(Y, 0.0);

    inc_rate = par.delta * Y(:,1) .* Y(:,2);
    sol = struct('t', t, 'S', Y(:,1), 'I', Y(:,2), 'Q', Y(:,3), ...
                 'M', Y(:,4), 'Sm', Y(:,5), 'R', Y(:,6), ...
                 'inc_rate', inc_rate, 'cum_inc', cumtrapz(t, inc_rate), ...
                 'cum_iso', cumtrapz(t, par.q * Y(:,2)), 'solver', 'ode_sir_media');
end

function v = get_opt(s, field, defaultVal)
    if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
        v = s.(field);
    else
        v = defaultVal;
    end
end
