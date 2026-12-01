%% =======================================================================
%  Example 9 - Two-wire line with a varistor protecting a 230 V load
%
%  Chapter 8 of the notes, section "Protection of the load with a
%  varistor". The circuit of Example 8 (vs in series with Rs at the near
%  end, RL = 30 ohm in parallel with CL = 2 nF at the far end, 1 kV
%  double-exponential pulses). The load works on the 230 V a.c. mains
%  (EN 50160: 230 V +-10 %), and a metal-oxide varistor of the 275 V
%  class is put in parallel with it:
%
%    TDK (EPCOS) SIOV S14K275, B72214S0271K101: 275 V rms / 350 V dc,
%    V(1 mA) = 430 V +-10 %, max clamping voltage 710 V at 50 A (8/20 us),
%    i_max = 4.5 kA (8/20 us), W_max = 71 J (2 ms), C = 440 pF (1 kHz).
%
%  Two source resistances are compared: Rs = 2 ohm, the effective output
%  impedance of the combination-wave generator of IEC 61000-4-5 for
%  line-to-line surges, and Rs = 20 ohm, the value of Example 8.
%
%  The varistor is modelled as i = I1 (|v|/V1)^alpha sign(v) through the
%  two datasheet points (1 mA, 430 V) and (50 A, 710 V), with its
%  capacitance added to CL. The circuit is no longer linear: LSIM and the
%  FFT cannot be used. The MNA equations
%
%      E dx/dt + K x + d i_var(d.' x) = B vs
%
%  are integrated with the trapezoidal rule. At each step the linear part
%  is solved once and the varistor sees a scalar equation,
%
%      v + z i_var(v) = w ,   z = d.' M^(-1) d ,  M = 2E/dt + K
%
%  (the Thevenin equivalent of the discretized circuit seen by the
%  varistor), solved by Newton's method with bisection safeguard.
%  Checks: the same integrator without varistor against LSIM, and the
%  varistor case against ODE15S with mass matrix on part of the window.
%
%  The 50 Hz mains voltage is not included: the surge is applied at the
%  zero crossing of the mains voltage.
%
%  Uses TWO_WIRE_GEOMETRY, PARTIAL_INDUCTANCES, POTENTIAL_COEFFICIENTS,
%  MNA_TWO_WIRE, PAPERSTYLE, SAVE_FIG and the Control System Toolbox
%  (SS, LSIM). Runtime: a few minutes. Figures saved in ./figures.
% ========================================================================
clear; close all; clc;
paperStyle();

% line, load, source
l = 1;  r = 0.5e-3;  d = 5e-3;  sigma = 5.8e7;
RL = 30;  CL = 2e-9;  V0 = 1e3;
RsList = [2 20];                % source resistances to compare [ohm]

% varistor S14K275: power law through two datasheet points
V1 = 430;   I1 = 1e-3;          % varistor voltage at 1 mA
Vc = 710;   Ic = 50;            % max clamping voltage at 50 A
alpha = log(Ic/I1)/log(Vc/V1);  % about 21.6
Cv  = 440e-12;                  % capacitance of the varistor
imax = 4.5e3;  Wmax = 71;       % ratings: 8/20 us current, 2 ms energy
ivar  = @(v) sign(v).*I1.*(abs(v)/V1).^alpha;
divar = @(v) alpha*I1/V1*(abs(v)/V1).^(alpha - 1);
fprintf('varistor S14K275: alpha = %.2f\n', alpha);
fprintf('mains peak 230*sqrt(2)*1.1 = %.0f V, below V(1 mA) = %.0f V\n', ...
        230*sqrt(2)*1.1, V1);

cases(1) = struct('name', 'slow', 'tau1', 68.22e-6, 'tau2', 0.4050e-6, ...
                  'T', 4e-4, 'N', 2^18, 'tu', 1e-6, 'tlab', '$t$ [$\mu$s]', ...
                  'tshow', 100e-6, 'tchk', 20e-6, 'nx', 10);
cases(2) = struct('name', 'fast', 'tau1', 60e-9, 'tau2', 0.4e-9, ...
                  'T', 2e-6, 'N', 2^16, 'tu', 1e-9, 'tlab', '$t$ [ns]', ...
                  'tshow', 300e-9, 'tchk', 300e-9, 'nx', 34);

for c = 1:numel(cases)
    cs = cases(c);
    fprintf('\n===== %s pulse, nx = %d =====\n', cs.name, cs.nx);

    dt = cs.T/cs.N;
    t  = (0:cs.N-1)*dt;
    tp = log(cs.tau1/cs.tau2)*cs.tau1*cs.tau2/(cs.tau1 - cs.tau2);
    pk = exp(-tp/cs.tau1) - exp(-tp/cs.tau2);
    vsf = @(tt) V0*(exp(-tt/cs.tau1) - exp(-tt/cs.tau2))/pk;
    vs  = vsf(t);

    % static partial elements (as in Example 8)
    [xl, yl, cl, xc, yc, cc] = two_wire_geometry(cs.nx, l, d);
    Lp0 = partial_inductances(xl, yl, cl, r);
    P0  = potential_coefficients(xc, yc, cc, r);
    Rcell = (l/cs.nx)/(sigma*pi*r^2);

    vload = zeros(4, cs.N);  ivs = zeros(2, cs.N);
    for k = 1:numel(RsList)
        Rs = RsList(k);
        fprintf('--- Rs = %g ohm ---\n', Rs);

        % without varistor: trapezoidal rule, checked against LSIM
        M0 = mna_two_wire(cs.nx, Lp0, P0, Rcell, Rs, RL, CL);
        dv = zeros(size(M0.E, 1), 1);
        dv(M0.n4) = 1;  dv(M0.nR) = -1;   % varistor between n4 (+) and nR
        [Y0, ~] = trap_nonlinear(M0.E, M0.K, M0.B, dv, vs, dt, [], M0.Cout);
        y0 = Y0 + M0.Dout*vs;
        ys = lsim(ss(-M0.E\M0.K, M0.E\M0.B, M0.Cout, M0.Dout), ...
                  vs(:), t(:)).';
        fprintf('no varistor, trapezoidal rule against LSIM: %.1e\n', ...
                max(abs(y0(2,:) - ys(2,:)))/max(abs(ys(2,:))));

        % with varistor
        M1 = mna_two_wire(cs.nx, Lp0, P0, Rcell, Rs, RL, CL + Cv);
        [Y1, iv] = trap_nonlinear(M1.E, M1.K, M1.B, dv, vs, dt, ...
                                  struct('i', ivar, 'di', divar), M1.Cout);
        y1 = Y1 + M1.Dout*vs;

        % check against ODE15S with mass matrix
        m   = t <= cs.tchk;
        opt = odeset('Mass', M1.E, 'MassSingular', 'no', 'RelTol', 1e-7, ...
                     'AbsTol', 1e-9, 'Jacobian', ...
                     @(tt, x) -M1.K - dv*divar(dv.'*x)*dv.');
        [~, Xo] = ode15s(@(tt, x) -M1.K*x + M1.B*vsf(tt) ...
                         - dv*ivar(dv.'*x), t(m), zeros(size(dv)), opt);
        vo = (Xo*dv).';
        fprintf('with varistor, trapezoidal rule against ODE15S: %.1e\n', ...
                max(abs(vo - y1(2,m)))/max(abs(y1(2,m))));

        W = trapz(t, y1(2,:).*iv);
        fprintf('v_load peak: %.1f V without varistor, %.1f V with it\n', ...
                max(y0(2,:)), max(y1(2,:)));
        fprintf('v_in peak with varistor: %.1f V\n', max(y1(1,:)));
        fprintf(['varistor: peak current %.3g A (rating %.0f A), ' ...
                 'energy %.3g J (rating %.0f J)\n'], max(iv), imax, W, Wmax);

        vload(2*k-1,:) = y0(2,:);
        vload(2*k,:)   = y1(2,:);
        ivs(k,:)       = iv;
    end

    % ---- figure ----------------------------------------------------------
    fig = figure('Units', 'centimeters', 'Position', [2 2 16 14]);
    subplot(2, 1, 1);
    plot(t/cs.tu, vs, 'k:');  hold on;
    plot(t/cs.tu, vload(1,:), '--', t/cs.tu, vload(2,:), '-');
    plot(t/cs.tu, vload(3,:), '--', t/cs.tu, vload(4,:), '-');
    xlim([0 cs.tshow/cs.tu]);  grid on;  ylabel('[V]');
    legend('$v_s$', '$R_s=2~\Omega$, no varistor', ...
           '$R_s=2~\Omega$, varistor', '$R_s=20~\Omega$, no varistor', ...
           '$R_s=20~\Omega$, varistor', ...
           'Location', 'northeast');
    subplot(2, 1, 2);
    plot(t/cs.tu, ivs(1,:), '-', t/cs.tu, ivs(2,:), '--');
    xlim([0 cs.tshow/cs.tu]);  grid on;
    xlabel(cs.tlab);  ylabel('$i_{var}$ [A]');
    legend('$R_s=2~\Omega$', '$R_s=20~\Omega$', 'Location', 'northeast');
    save_fig(fig, ['two_wire_varistor_' cs.name]);
end


function [Y, iv] = trap_nonlinear(E, K, B, dv, u, dt, nl, Cout)
%TRAP_NONLINEAR  Trapezoidal rule for E dx/dt + K x + dv i(dv.' x) = B u.
%   NL is a structure with the handles nl.i (current) and nl.di (its
%   derivative) of the nonlinear element; NL = [] for a linear circuit.
%   Returns the outputs Y = Cout x and the current IV of the element.
%   With M = 2E/dt + K, each step is M x1 + dv i(v1) = rhs: the linear
%   part is solved once, x1 = q - y i(v1) with q = M\rhs and y = M\dv,
%   and the element sees v1 + z i(v1) = w, z = dv.' y, w = dv.' q.
    Nt = numel(u);
    n  = size(E, 1);
    [Lm, Um, Pm] = lu(2*E/dt + K);         % factorized once
    Nm = 2*E/dt - K;
    y  = Um\(Lm\(Pm*dv));
    z  = real(dv.'*y);
    Y  = zeros(size(Cout, 1), Nt);
    iv = zeros(1, Nt);
    x  = zeros(n, 1);  v = 0;  i0 = 0;
    for k = 1:Nt-1
        rhs = Nm*x + B*(u(k) + u(k+1)) - dv*i0;
        q   = Um\(Lm\(Pm*rhs));
        w   = dv.'*q;
        if isempty(nl)
            x = q;  i0 = 0;
        else
            % v + z i(v) = w is monotonic: the root lies between 0 and w
            lo = min(0, w);  hi = max(0, w);
            v  = min(max(v, lo), hi);
            for it = 1:80
                F = v + z*nl.i(v) - w;
                if F > 0, hi = v; else, lo = v; end
                vn = v - F/(1 + z*nl.di(v));
                if vn <= lo || vn >= hi, vn = (lo + hi)/2; end
                if abs(vn - v) < 1e-9*max(1, abs(v)), v = vn; break; end
                v = vn;
            end
            i0 = nl.i(v);
            x  = q - y*i0;
        end
        Y(:,k+1) = Cout*x;
        iv(k+1)  = i0;
    end
end
