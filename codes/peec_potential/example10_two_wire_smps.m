%% =======================================================================
%  Example 10 - Surge on the input of a switch-mode power supply fed by
%               the two-wire line
%
%  Chapter 8 of the notes, section "An electronic load: the input of a
%  switch-mode power supply". The two-wire line of Examples 5-9 (PEEC
%  model, nx = 10, static partial elements) feeds the input stage of a
%  switch-mode power supply on the 230 V ac line:
%
%    X capacitor CX = 2 nF across the input;
%    bridge rectifier, four diodes i = Is (exp(v/(n Vt)) - 1), Is = 1 nA,
%    n = 1.7, with junction capacitance Cj = 50 pF;
%    series resistance Rser between the bridge and the bulk capacitor
%    (0.1 ohm of wiring and ESR, or a 5 ohm resistor, or a hot NTC);
%    optional inductance Lf of the input filter (resistance 0.2 ohm)
%    between the line and the bridge, after the varistor;
%    bulk capacitor Cb = 100 uF (rated 450 V), and the converter as a
%    resistance Rdc = 680 ohm (about 150 W).
%
%  Source: the ac line, 230 V rms at its positive peak at t = 0, plus a
%  1.2/50 us, 1 kV surge starting at t0 = 20 us, through Rs = 2 ohm (the
%  combination-wave generator of IEC 61000-4-5, line to line).
%  Optional: the varistor S14K275 of Example 9 across the input.
%
%  With k non-linear elements the trapezoidal rule gives, at each step,
%      x = q - Y i(v),   v + Z i(v) = w,   Z = D.' M^(-1) D  (k x k)
%  the multiport Thevenin equivalent seen by the non-linear elements,
%  solved by Newton's method with junction-voltage limiting. The initial
%  state (bulk capacitor charged at the peak of the line voltage) is the steady
%  state reached by backward Euler with long steps.
%
%  Uses TWO_WIRE_GEOMETRY, PARTIAL_INDUCTANCES, POTENTIAL_COEFFICIENTS,
%  PAPERSTYLE, SAVE_FIG. Runtime: some minutes. Figure in ./figures.
% ========================================================================
clear; close all; clc;
paperStyle();

% line
l = 1;  r = 0.5e-3;  d = 5e-3;  sigma = 5.8e7;  nx = 10;
% source
Rs = 2;  Vm = 230*sqrt(2);  V0 = 1e3;  t0 = 20e-6;
tau1 = 0.4050e-6;  tau2 = 68.22e-6;
% power supply input
par.CX  = 2e-9;   par.Cj = 50e-12;  par.Rdc = 680;
par.Isd = 1e-9;   par.nd = 1.7;     par.Vt  = 0.025852;
% varistor S14K275 (as in Example 9)
par.V1 = 430;  par.I1 = 1e-3;  par.alpha = log(50/1e-3)/log(710/430);
par.Cv = 440e-12;

% cases: name, series resistance, varistor, bulk capacitance, inductance
cases = {'as built',                  0.1, false, 100e-6, 0;
         'varistor',                  0.1, true,  100e-6, 0;
         '$C_b=220~\mu$F',             0.1, false, 220e-6, 0;
         '$R=5~\Omega$',               5,   false, 100e-6, 0;
         '$R=5~\Omega$ + varistor',    5,   true,  100e-6, 0;
         'hot NTC + varistor',         0.5, true,  100e-6, 0;
         '$L=330~\mu$H',               0.1, false, 100e-6, 330e-6;
         '$L=100~\mu$H + varistor',    0.1, true,  100e-6, 100e-6;
         '$L=330~\mu$H + varistor',    0.1, true,  100e-6, 330e-6;
         '$L=1$~mH + varistor',        0.1, true,  100e-6, 1e-3};
par.Rf = 0.2;                         % resistance of the filter inductor

% time axis and source
T  = 1e-3;  N = 2^18;  dt = T/N;  t = (0:N-1)*dt;
tp = log(tau2/tau1)*tau2*tau1/(tau2 - tau1);
pk = exp(-tp/tau2) - exp(-tp/tau1);
ts = max(t - t0, 0);
surge = V0*(exp(-ts/tau2) - exp(-ts/tau1))/pk;
u  = Vm*cos(2*pi*50*t) + surge;

% PEEC model of the line, static
[xl, yl, cl, xc, yc, cc] = two_wire_geometry(nx, l, d);
Lp0 = partial_inductances(xl, yl, cl, r);
P0  = potential_coefficients(xc, yc, cc, r);
Rcell = (l/nx)/(sigma*pi*r^2);

nc  = size(cases, 1);
VC  = zeros(nc, N);  VIN = zeros(nc, N);
fprintf('%-28s %7s %8s %8s %8s %8s %7s\n', 'case', 'Vc(0)', 'Vc max', ...
        'vin max', 'i_D max', 'i_V max', 'W_V');
for c = 1:nc
    Rser = cases{c,2};  wv = cases{c,3};  Cb = cases{c,4};  Lf = cases{c,5};
    S  = build_smps(nx, Lp0, P0, Rcell, Rs, Rser, Cb, wv, Lf, par);
    x0 = dc_point(S, u(1), par);
    [vc, vin, inl_t] = trap_multi(S, u, dt, x0, par);
    VC(c,:) = vc;  VIN(c,:) = vin;
    iD = inl_t(1,:) + inl_t(2,:);          % current into the bridge
    if wv
        iV = inl_t(5,:);  WV = trapz(t, vin.*iV);
    else
        iV = 0*t;  WV = 0;
    end
    fprintf('%-28s %7.1f %8.1f %8.1f %8.1f %8.1f %7.2f\n', ...
            strrep(strrep(cases{c,1}, '$', ''), '~', ' '), vc(1), ...
            max(vc), max(vin), max(iD), max(iV), WV);
end
fprintf('(voltages in V, currents in A, energy in J)\n');

% figure
fig = figure('Units', 'centimeters', 'Position', [2 2 16 16]);
sel = [1 3 5 9 10];                    % curves of the bulk capacitor
subplot(2, 1, 1);
plot(t*1e6, VC(sel,:).');  grid on;  xlim([0 600]);
xlabel('$t$ [$\mu$s]');  ylabel('$v_{C_b}$ [V]');
hold on;  plot([0 600], [450 450], 'k:');
legend([cases(sel,1); {'rating'}], 'Location', 'southeast');
sel = [1 4 7 9];                       % curves of the input voltage
subplot(2, 1, 2);
plot(t*1e6, u, 'k:');  hold on;  plot(t*1e6, VIN(sel,:).');
xlim([15 60]);  grid on;
xlabel('$t$ [$\mu$s]');  ylabel('$v_{in}$ [V]');
legend([{'$v_s$'}; cases(sel,1)], 'Location', 'northeast');
save_fig(fig, 'two_wire_smps');


% ========================================================================
function S = build_smps(nx, Lp, P, Rcell, Rs, Rser, Cb, wv, Lf, par)
%BUILD_SMPS  MNA matrices of line + supply input. Nodes: the 2nx+2 PEEC
%   nodes, then p and m (bridge output), c (bulk capacitor) and, if
%   LF > 0, the input a of the bridge after the filter inductor, which
%   is one more branch. Columns of S.D: the four diodes (anode - cathode)
%   and, if WV, the varistor (at the end of the line, before LF).
    nbl = 2*nx;  nn = 2*nx + 2;  hasL = Lf > 0;
    p = nn + 1;  m = nn + 2;  c = nn + 3;  nv = nn + 3 + hasL;
    nb = nbl + hasL;
    n1 = 1;  n3 = nx + 2;  nR = nx + 1;  n4 = 2*nx + 2;

    A = zeros(nb, nv);
    for b = 1:nbl
        w = ceil(b/nx);  k = b - (w - 1)*nx;  from = (w - 1)*(nx + 1) + k;
        A(b, from) = -1;  A(b, from + 1) = 1;
    end
    nin = n4;                                   % input of the bridge
    if hasL
        nin = nn + 4;
        A(nb, n4) = -1;  A(nb, nin) = 1;        % filter inductor n4 -> a
    end
    st = @(a, b) sparse([a b a b], [a b b a], [1 1 -1 -1], nv, nv);

    Ce = zeros(nv);  Ce(1:nn, 1:nn) = P\eye(nn);
    Ce = Ce + (par.CX + wv*par.Cv)*st(n4, nR) + Cb*st(c, m);
    diodes = [nin p; nR p; m nin; m nR];        % anode, cathode
    for j = 1:4, Ce = Ce + par.Cj*st(diodes(j,1), diodes(j,2)); end
    G = full(st(n1, n3)/Rs + st(p, c)/Rser + st(c, m)/par.Rdc);

    bV = zeros(nv, 1);  bV(n3) = 1/Rs;  bV(n1) = -1/Rs;
    Lb = Lp;  Rb = Rcell*eye(nbl);
    if hasL
        Lb = blkdiag(Lp, Lf);  Rb = blkdiag(Rb, par.Rf);
    end
    S.E = [Ce, zeros(nv, nb); zeros(nb, nv), Lb];
    S.K = [G, -A.'; A, Rb];
    S.B = [bV; zeros(nb, 1)];

    nN = nv + nb;
    cols = diodes;  S.kinds = 'dddd';
    if wv, cols = [cols; n4 nR];  S.kinds = [S.kinds 'v']; end
    S.D = zeros(nN, size(cols, 1));
    for j = 1:size(cols, 1)
        S.D(cols(j,1), j) = 1;  S.D(cols(j,2), j) = -1;
    end
    S.c = c;  S.m = m;  S.n4 = n4;  S.nR = nR;
end


function [i, g] = inl(v, kinds, par)
%INL  Currents and conductances of the non-linear elements.
    i = zeros(size(v));  g = i;
    nVt = par.nd*par.Vt;
    for j = 1:numel(v)
        if kinds(j) == 'd'
            e = exp(min(v(j), 40*nVt)/nVt);
            i(j) = par.Isd*(e - 1);  g(j) = par.Isd*e/nVt;
        else
            a = abs(v(j))/par.V1;
            i(j) = sign(v(j))*par.I1*a^par.alpha;
            g(j) = par.alpha*par.I1/par.V1*a^(par.alpha - 1);
        end
    end
end


function [v, i] = newton_vec(Z, w, v, kinds, par)
%NEWTON_VEC  Solves v + Z i(v) = w with junction-voltage limiting.
    nVt   = par.nd*par.Vt;
    vcrit = nVt*log(nVt/(sqrt(2)*par.Isd));
    for it = 1:200
        [i, g] = inl(v, kinds, par);
        F = v + Z*i - w;
        if max(abs(F)) < 1e-12*(1 + max(abs(v)) + max(abs(w)) ...
                                + max(abs(Z*i)))
            return;
        end
        dv = -(eye(numel(v)) + Z.*g.')\F;
        if max(abs(dv)) < 1e-9*(1 + max(abs(v)))
            v = v + dv;  [i, ~] = inl(v, kinds, par);  return;
        end
        vn = v + dv;
        for j = 1:numel(v)
            if kinds(j) == 'd' && vn(j) > vcrit && abs(dv(j)) > 2*nVt
                if v(j) > 0
                    if dv(j) > 0, vn(j) = v(j) + nVt*log(1 + dv(j)/nVt); end
                else
                    vn(j) = nVt*log(vn(j)/nVt);
                end
            elseif kinds(j) == 'v' && abs(dv(j)) > 50
                vn(j) = v(j) + 50*sign(dv(j));
            end
        end
        v = vn;
    end
    error('newton_vec: no convergence');
end


function x = dc_point(S, u0, par)
%DC_POINT  Steady state with the source at u0: backward Euler with
%   increasing steps from the uncharged state.
    x = zeros(size(S.E, 1), 1);  v = zeros(numel(S.kinds), 1);
    for h = [1e-6*ones(1,20), 1e-4*ones(1,20), 1e-2*ones(1,30), ones(1,30)]
        M = S.E/h + S.K;
        Y = M\S.D;  Z = S.D.'*Y;
        q = M\(S.E*x/h + S.B*u0);
        [v, i] = newton_vec(Z, S.D.'*q, v, S.kinds, par);
        x = q - Y*i;
    end
end


function [vc, vin, I] = trap_multi(S, u, dt, x, par)
%TRAP_MULTI  Trapezoidal rule with k non-linear elements.
    N = numel(u);
    [Lm, Um, Pm] = lu(2*S.E/dt + S.K);
    N2 = 2*S.E/dt - S.K;
    Y  = Um\(Lm\(Pm*S.D));
    Z  = S.D.'*Y;
    v  = S.D.'*x;  [i0, ~] = inl(v, S.kinds, par);
    vc = zeros(1, N);  vin = vc;  I = zeros(numel(S.kinds), N);
    vc(1) = x(S.c) - x(S.m);  vin(1) = x(S.n4) - x(S.nR);  I(:,1) = i0;
    for k = 1:N-1
        rhs = N2*x + S.B*(u(k) + u(k+1)) - S.D*i0;
        q   = Um\(Lm\(Pm*rhs));
        [v, i0] = newton_vec(Z, S.D.'*q, v, S.kinds, par);
        x   = q - Y*i0;
        vc(k+1)  = x(S.c) - x(S.m);
        vin(k+1) = x(S.n4) - x(S.nR);
        I(:,k+1) = i0;
    end
end
