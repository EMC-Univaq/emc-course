% line_varistor_fast_transients.m
%
% Two-wire line of 1 m (copper wires of 3 mm radius,
% 2 cm apart) driven by a fast pulse through Rs and
% closed on RL // CL, without and with a zinc-oxide
% varistor across the load (worked exercise of the
% section on the choice among the three families of
% overvoltage protection devices).
%
% Source: one of the two double exponentials below,
% scaled to the peak Vpk: a pulse of the burst of
% IEC 61000-4-4 (5/50 ns) or the 0.4/60 ns pulse of
% the chapter on PEEC models. Rs = 10 ohm (the EFT
% generator of the standard has 50 ohm).
% Model: PEEC with static partial elements, unknowns
% x = [i; v]; cells no longer than lambda/10 at the
% frequency above which the spectrum of the source
% stays below 1e-3 of its peak, at least 10 a wire.
% Varistor S14K275: i = I0 (|v|/V0)^alpha sign(v),
% V0 = 430 V, I0 = 1 mA, alpha = 21.6; ODE23TB with
% the analytic Jacobian.
%
% Uses PARTIAL_INDUCTANCES, POTENTIAL_COEFFICIENTS
% (folder peec_potential), SS and LSIM. Prints the
% cells, the peaks of v_in and v_load without and
% with the varistor, the peak current and the energy
% of the varistor, and draws the figure.

clear;

% ---- data ----
sigma = 5.8e7;  rc = 3e-3;  l = 1;  d = 0.02;
Rs = 10;  RL = 30;  CL = 2e-9;  c0 = 3e8;
Vpk = 4000;                     % peak of the pulse
% choose one of the two pulses:
tau1 = 52.97e-9;  tau2 = 3.333e-9;   % EFT, 5/50 ns
% tau1 = 60e-9;     tau2 = 0.4e-9;   % 0.4/60 ns
V0 = 430;  I0 = 1e-3;  alpha = 21.6; % varistor

tp = log(tau1/tau2)*tau1*tau2/(tau1 - tau2);
eta = exp(-tp/tau1) - exp(-tp/tau2);
vsf = @(t) Vpk/eta*(exp(-t/tau1) - exp(-t/tau2));
tmax = 2e-6;  nt = 2^16;
t = linspace(0, tmax, nt);  dt = t(2) - t(1);
vs = vsf(t);

% ---- cells from the spectrum of the source ----
S = abs(fft(vs));  S = S(1:nt/2+1);
f = (0:nt/2)/(nt*dt);
fmax = f(find(S >= 1e-3*max(S), 1, 'last'));
nx = max(10, ceil(10*l*fmax/c0));  h = l/nx;
fprintf('f(1e-3) = %.0f MHz, nx = %d\n', ...
        fmax/1e6, nx);

% ---- geometry: inductive and capacitive cells ----
xn = linspace(0, l, nx+1).';
xl = [xn(1:nx) xn(2:nx+1); xn(1:nx) xn(2:nx+1)];
yl = [zeros(nx, 2); d*ones(nx, 2)];
cl = [ones(nx, 1); 2*ones(nx, 1)];
xc = [max(xn - h/2, 0) min(xn + h/2, l)];
xc = [xc; xc];
yc = [zeros(nx+1, 2); d*ones(nx+1, 2)];
cc = [ones(nx+1, 1); 2*ones(nx+1, 1)];
Lp = partial_inductances(xl, yl, cl, rc);
P  = potential_coefficients(xc, yc, cc, rc);
R  = h/(sigma*pi*rc^2)*eye(2*nx);

% ---- MNA: M dx/dt = N x + u, x = [i; v] ----
nb = 2*nx;  nn = 2*nx + 2;  ns = nb + nn;
A1 = zeros(nx, nx+1);
for m = 1:nx
    A1(m, m) = -1;  A1(m, m+1) = 1;
end
A = blkdiag(A1, A1);
S2 = [1 -1; -1 1];
G = zeros(nn);  C = zeros(nn);
G([1 nx+2], [1 nx+2]) = S2/Rs;      % source
G([nx+1 nn], [nx+1 nn]) = S2/RL;    % load
C([nx+1 nn], [nx+1 nn]) = S2*CL;
M = blkdiag(Lp, P\eye(nn) + C);
N = [-R -A; A.' -G];
As = M\N;  Bs = M\eye(ns);
% es: Norton current into node nx+2, out of node 1
% el: varistor and output, el.'*x = v(2nx+2)-v(nx+1)
% ei: input, ei.'*x = v(nx+2) - v(1)
es = zeros(ns, 1);  es(nb+nx+2) = 1;  es(nb+1) = -1;
el = zeros(ns, 1);  el(nb+nn) = 1;  el(nb+nx+1) = -1;
ei = es;
bs = Bs*es/Rs;  bl = Bs*el;

% ---- without the varistor: LSIM ----
sys = ss(As, bs, [ei el].', 0);
y = lsim(sys, vs(:), t(:));
[y1, k1] = max(y(:,1));  [y2, k2] = max(y(:,2));
fprintf('no varistor: v_in %.0f V at %.1f ns, ', ...
        y1, 1e9*t(k1));
fprintf('v_load %.0f V at %.1f ns\n', y2, 1e9*t(k2));

% ---- with the varistor: ODE23TB ----
iv = @(v) I0*(abs(v)/V0).^alpha.*sign(v);
gv = @(v) alpha*I0/V0*(abs(v)/V0).^(alpha - 1);
fx = @(tt, x) As*x + bs*vsf(tt) - bl*iv(el.'*x);
Jx = @(tt, x) As - bl*gv(el.'*x)*el.';
opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-6, ...
             'MaxStep', 1e-9, 'InitialStep', 1e-12, ...
             'Jacobian', Jx);
[~, x] = ode23tb(fx, t, zeros(ns, 1), opt);
vin = x*ei;  vl = x*el;  ivar = iv(vl);
W = trapz(t(:), vl.*ivar);
on = t(ivar > 1);
fprintf('varistor: v_in %.0f V, v_load %.0f V, ', ...
        max(vin), max(vl));
fprintf('i_var %.1f A, W = %.2f mJ\n', ...
        max(ivar), 1e3*W);
fprintf('i_var > 1 A from %.0f to %.0f ns\n', ...
        1e9*min(on), 1e9*max(on));

% ---- figure ----
k = t <= 300e-9;  tn = 1e9*t(k);
figure;
subplot(2, 1, 1);
plot(tn, vs(k), 'k:', tn, y(k,1), 'b', ...
     tn, y(k,2), 'b--', tn, vl(k), 'r');
grid on;
set(gca, 'TickLabelInterpreter', 'latex');
ylabel('[V]', 'Interpreter', 'latex');
legend({'$v_s$', '$v_{in}$', ...
        '$v_{load}$, no varistor', ...
        '$v_{load}$, varistor'}, ...
       'Interpreter', 'latex');
subplot(2, 1, 2);
plot(tn, ivar(k), 'r', tn, vl(k)/RL, 'b--');
grid on;
set(gca, 'TickLabelInterpreter', 'latex');
xlabel('$t$ [ns]', 'Interpreter', 'latex');
ylabel('[A]', 'Interpreter', 'latex');
legend({'$i_{var}$', '$i_{R_L}$'}, ...
       'Interpreter', 'latex');
