% shield_nonlinear_pi_cell.m
%
% Planar shield of saturable ferromagnetic material, studied in the time
% domain (chapter on shielding, Exercise "nonlinear planar shield").
%
% A uniform plane wave at 50 Hz impinges normally on an infinite plate of
% thickness d, conductivity gam and magnetization characteristic given by its
% differential permeability mu_d(H) (the law of dmul.m, chapter on harmonic
% analysis):
%
%     mu_d(H) = mu_min + (Bs/Hc) exp(-|H|/Hc),
%     B(H)    = mu_min H + Bs sign(H) (1 - exp(-|H|/Hc)).
%
% The plate is represented by ONE pi cell: series inductor of inductance
% d*mu_d(H_L), which carries the field H_L, and two shunt conductances gam*d/2
% (the shunt capacitances eps*d/2 are negligible in a metal and are kept only
% as an option).  The cell is fed on the left by the Thevenin equivalent of the
% incident wave, 2*Ei(t) behind eta0, and closed on the right on eta0.
%
% Unknowns  y = [E0; H0; HL; Et; Ht]
%   (1) node 0:  (eps d/2) dE0/dt              = H0 - HL - (gam d/2) E0
%   (2) mesh:    d mu_d(HL) dHL/dt             = E0 - Et
%   (3) node t:  (eps d/2) dEt/dt              = HL - Ht - (gam d/2) Et
%   (4) source:  0                             = 2 Ei(t) - E0 - eta0 H0
%   (5) load:    0                             = Et - eta0 Ht
%
% i.e.  M(y) dy/dt = N y + s Ei(t):  the right-hand side is LINEAR, the
% nonlinearity sits only in the mass matrix, which depends on the state through
% mu_d(HL), and is singular (rows 1, 3, 4, 5 are algebraic when eps = 0).
% The problem is an index-1 differential-algebraic system with a strongly
% state-dependent mass matrix: among the MATLAB solvers only ode15s and ode23t
% accept a singular mass matrix, and ode23s accepts only a constant one; ode15s
% is used, with
%     odeset('Mass',@(t,y) M(y), 'MStateDependence','strong', 'MassSingular','yes')
% (the Jacobian of the right-hand side is the constant matrix N, but it is not
% passed: with a state-dependent mass matrix the solver also needs the
% derivative of M(y)*v, which it approximates by itself)
%
% The script
%   (a) solves the one-cell model for a sweep of incident amplitudes and prints,
%       for each, the peak field in the inductor, the smallest differential
%       permeability met in a period, the shielding effectiveness on the
%       fundamental and on the peak, and the harmonics of the transmitted field;
%   (a2) solves the same cell with only the magnetic fields as unknowns,
%       x = [H0; HL; Ht], obtained by eliminating E0 and Et with the two
%       terminations (the form used in class):
%         M_H(x) dx/dt = N_H x + O Ei(t) + P dEi/dt,
%         M_H = diag(eta0 eps d/2, d mu_d(HL), eta0 eps d/2).
%       Since (1) and (3) contain dE0/dt and dEt/dt, the derivative of the
%       source enters the forcing terms.  With the capacitances kept M_H is
%       nonsingular and the problem is an ODE, but an extremely stiff one: the
%       shunt branches have the time constant eps/gam, about 4e-18 s, against a
%       period of 20 ms.  ode15s again, with 'MassSingular','no';
%   (b) checks the small-signal result against the phasor solution of the same
%       cell and against the exact formula of the transmission-line model, and
%       repeats (a) with nc cells in cascade to show what the single cell misses;
%   (c) draws the transmitted field over one period and the shielding
%       effectiveness against the incident amplitude.
%
% Requires: fig_style.m, save_fig.m (folder common)
%
% Runs under Matlab and Octave (Octave's ode15s needs the SUNDIALS/IDA
% interface; there the local functions at the end must be moved to the top of
% the file, after a line containing only 1;).

clear; close all;
addpath([fileparts(mfilename('fullpath')) filesep '..' filesep 'common']);
fig_style;

%% data
mu0  = 4*pi*1e-7;  eps0 = 8.854187817e-12;
eta0 = sqrt(mu0/eps0);               % intrinsic impedance of free space [ohm]
f    = 50;  w = 2*pi*f;  T = 1/f;    % frequency of the incident wave
d    = 2e-3;                         % thickness of the plate [m]
gam  = 2.2e6;                        % conductivity [S/m] (steel)
mumin = 1.67e-4;  Bs = 1.53;  Hc = 140;   % law of dmul.m
mud  = @(H) mumin + Bs/Hc*exp(-abs(H)/Hc);  % differential permeability [H/m]
Bfun = @(H) mumin*H + Bs*sign(H).*(1-exp(-abs(H)/Hc));  % B(H) [T]
keep_displacement = false;           % true: shunt capacitances eps0*d/2 kept

nper = 10;                           % periods simulated (the last is analyzed)
npts = 2000;                         % samples in the last period
Hamp = logspace(1, 4, 13);           % peak incident magnetic field [A/m]
Hwave = [100 1000 3000 10000];       % amplitudes whose waveforms are kept

fprintf('mu_d(0) = %.4g H/m (mu_r = %.0f),  mu_min/mu0 = %.0f\n', ...
        mud(0), mud(0)/mu0, mumin/mu0);
fprintf('penetration depth at 50 Hz: %.3f mm (mu_d(0)), %.3f mm (mu_min)\n', ...
        1e3/sqrt(pi*f*mud(0)*gam), 1e3/sqrt(pi*f*mumin*gam));
fprintf('d/delta = %.2f (mu_d(0)), %.2f (mu_min)\n\n', ...
        d*sqrt(pi*f*mud(0)*gam), d*sqrt(pi*f*mumin*gam));

%% (a) one pi cell: the five equations as written in the notes
G1 = gam*d/2;                        % shunt conductance of each half
C1 = keep_displacement*eps0*d/2;     % shunt capacitance of each half
%      E0     H0     HL     Et     Ht
N  = [ -G1    1     -1      0      0 ;     % (1) node 0
        1     0      0     -1      0 ;     % (2) mesh
        0     0      1    -G1     -1 ;     % (3) node t
       -1   -eta0    0      0      0 ;     % (4) source
        0     0      0      1    -eta0];   % (5) load
s  = [0; 0; 0; 2; 0];                      % 2*Ei(t) enters row (4)
M0 = zeros(5);  M0(1,1) = C1;  M0(3,4) = C1;
iE0 = 1;  iH0 = 2;  iHL = 3;  iEt = 4;  iHt = 5;
Mfun = @(t,y) M0 + sparse(2, iHL, d*mud(y(iHL)), 5, 5);

res1 = zeros(numel(Hamp), 8);  resB = zeros(numel(Hamp), 7);
wave1 = cell(numel(Hwave),1);
for k = 1:numel(Hamp)
  [tt, Y] = solve_cell(N, @(t) s*eta0*Hamp(k)*sin(w*t), Mfun, T, nper, npts, ...
                       C1 == 0, 1e-9*eta0*Hamp(k));
  res1(k,:) = postproc(Hamp(k), Y(:,iHL), Y(:,iHt), mud, mu0);
  resB(k,:) = hb_stats(Hamp(k), Y(:,iHL), Bfun);
  j = find(Hwave == round(Hamp(k)));
  if ~isempty(j), wave1{j} = [tt-tt(1), Y(:,iHt), Y(:,iHL)]; end
end
for j = 1:numel(Hwave)               % amplitudes not in the sweep
  if isempty(wave1{j})
    [tt, Y] = solve_cell(N, @(t) s*eta0*Hwave(j)*sin(w*t), Mfun, T, nper, npts, ...
                         C1 == 0, 1e-9*eta0*Hwave(j));
    wave1{j} = [tt-tt(1), Y(:,iHt), Y(:,iHL)];
  end
end
print_table('one pi cell', res1);
% H and B in the plate: the transmitted field (in vacuum B_t = mu0 H_t) has the
% waveform of H_L; which of H_L and B_L = B(H_L) is distorted depends on the regime
fprintf('\nfield and flux density in the plate, one cell\n');
fprintf('%9s | %8s %8s %8s | %8s %8s %8s\n', 'Hi [A/m]', 'H_L h3', 'THD', 'pk/fund', ...
        'B_L h3', 'THD', 'pk/fund');
fprintf('%9.4g | %7.1f%% %7.1f%% %8.3f | %7.1f%% %7.1f%% %8.3f\n', resB');

%% (a2) the same cell with the magnetic fields alone as unknowns
% E0 = 2 Ei - eta0 H0 and Et = eta0 Ht, from the terminations (4) and (5), are
% substituted into (1)-(3).  The capacitances are kept here (otherwise rows 1
% and 3 are algebraic and the derivative of the source disappears):
%   (1')  eta0 C dH0/dt = -(1 + G1 eta0) H0 + HL + 2 G1 Ei + 2 C dEi/dt
%   (2')  d mu_d(HL) dHL/dt = -eta0 H0 - eta0 Ht + 2 Ei
%   (3')  eta0 C dHt/dt = HL - (1 + G1 eta0) Ht
CH = eps0*d/2;                       % capacitance of each half, kept
a  = 1 + G1*eta0;
%      H0      HL     Ht
NH = [ -a      1      0   ;          % (1') node 0
       -eta0   0    -eta0 ;          % (2') mesh
        0      1     -a   ];         % (3') node t
O  = [2*G1; 2; 0];                   % multiplies Ei(t)
P  = [2*CH; 0; 0];                   % multiplies dEi/dt
MHfun = @(t,x) diag([eta0*CH, d*mud(x(2)), eta0*CH]);
fprintf('\nform with H0, HL, Ht: stiff eigenvalue of the shunt branches %.3g 1/s\n', ...
        -a/(eta0*CH));
res1H = zeros(numel(Hamp), 8);
for k = 1:numel(Hamp)
  Ei0 = eta0*Hamp(k);
  F   = @(t) O*Ei0*sin(w*t) + P*Ei0*w*cos(w*t);     % Ei and dEi/dt
  [~, X] = solve_cell(NH, F, MHfun, T, nper, npts, false, ...
                      1e-9*Hamp(k)*[1; 1; 1/a]);       % Ht ~ HL/a is small
  res1H(k,:) = postproc(Hamp(k), X(:,2), X(:,3), mud, mu0);
end
print_table('one pi cell, unknowns H0, HL, Ht (capacitances kept)', res1H);
fprintf('largest difference from the five-unknown form: SE1 %.3f dB, SEpk %.3f dB\n', ...
        max(abs(res1H(:,4)-res1(:,4))), max(abs(res1H(:,5)-res1(:,5))));

%% (b1) small signal: phasor solution of the same cell and exact line formula
mul = mud(0);
SEcell  = se_ladder(d, 1, mul, gam, w, eta0);
SEcellN = se_ladder(d, 32, mul, gam, w, eta0);
etaS = sqrt(1j*w*mul/gam);  mS = sqrt(1j*w*mul*gam);
SEex = (etaS+eta0)^2/(4*etaS*eta0)*exp(mS*d) ...
       *(1 - ((etaS-eta0)/(etaS+eta0))^2*exp(-2*mS*d));
etaS = sqrt(1j*w*mumin/gam);  mS = sqrt(1j*w*mumin*gam);
SEsat = (etaS+eta0)^2/(4*etaS*eta0)*exp(mS*d) ...
       *(1 - ((etaS-eta0)/(etaS+eta0))^2*exp(-2*mS*d));
fprintf('\nsmall signal, mu = mu_d(0):  one cell (phasors) %.2f dB, 32 cells %.2f dB,', ...
        20*log10(abs(SEcell)), 20*log10(abs(SEcellN)));
fprintf(' exact line formula %.2f dB\n', 20*log10(abs(SEex)));
fprintf('fully saturated, mu = mu_min:  exact line formula %.2f dB\n', 20*log10(abs(SEsat)));

%% (b2) nc pi cells in cascade, same equations written for every node and mesh
nc = 32;
nE = nc+1;  n = 2*nc+3;              % unknowns [E_0..E_nc, H_L1..H_Lnc, H0, Ht]
iE = 1:nE;  iL = nE+(1:nc);  i0 = n-1;  it = n;
G = gam*d/nc*ones(nE,1);  G([1 end]) = gam*d/(2*nc);
C = keep_displacement*eps0*d/nc*ones(nE,1);  C([1 end]) = C([1 end])/2;
NN = zeros(n);  sN = zeros(n,1);  MN = zeros(n);
for k = 1:nE                         % KCL at node k-1
  NN(k,iE(k)) = -G(k);  MN(k,iE(k)) = C(k);
  if k == 1,  NN(k,i0)     = 1; else NN(k,iL(k-1)) =  1; end
  if k == nE, NN(k,it)     = -1; else NN(k,iL(k))  = -1; end
end
for j = 1:nc                         % KVL on cell j
  NN(iL(j),iE(j)) = 1;  NN(iL(j),iE(j+1)) = -1;
end
NN(i0,iE(1)) = -1;  NN(i0,i0) = -eta0;  sN(i0) = 2;    % source
NN(it,iE(nE)) = 1;  NN(it,it) = -eta0;                 % load
MNfun = @(t,y) MN + sparse(iL, iL, d/nc*mud(y(iL)), n, n);

resN = zeros(numel(Hamp), 8);
for k = 1:numel(Hamp)
  [~, Y] = solve_cell(NN, @(t) sN*eta0*Hamp(k)*sin(w*t), MNfun, T, nper, npts, ...
                      all(C == 0), 1e-9*eta0*Hamp(k));
  resN(k,:) = postproc(Hamp(k), Y(:,iL), Y(:,it), mud, mu0);
end
print_table(sprintf('%d pi cells', nc), resN);

%% (c) figures
col = lines(3);  sty = {'-','--','-.'};
figure;
subplot(1,2,1); hold on;
for j = 1:3
  W = wave1{j};
  plot(W(:,1)*1e3, W(:,2)/max(abs(W(:,2))), sty{j}, 'Color', col(j,:));
end
tt = linspace(0, T, 400);
plot(tt*1e3, sin(w*tt), ':', 'Color', [0.5 0.5 0.5]);
xlabel('$t$ [ms]'); ylabel('$H_t/\max|H_t|$');
legend(arrayfun(@(a) sprintf('$H_i=%g$ A/m', a), Hwave(1:3), 'UniformOutput', false), ...
       'Location', 'southwest', 'Box', 'off');
grid on; box on; xlim([0 T*1e3]); ylim([-1.1 1.1]);
subplot(1,2,2);
semilogx(Hamp, res1(:,4), 'o-', Hamp, resN(:,4), 's--');
hold on;
semilogx(Hamp([1 end]), 20*log10(abs(SEex))*[1 1], ':k', ...
         Hamp([1 end]), 20*log10(abs(SEsat))*[1 1], '-.k');
xlabel('$H_i$ [A/m]'); ylabel('$SE_{dB}$ on the fundamental');
legend('one cell', sprintf('%d cells', nc), 'linear, $\mu_d(0)$', ...
       'saturated, $\mu_{\min}$', 'Location', 'southwest', 'Box', 'off');
grid on; box on;
save_fig('shield_nonlinear_pi_cell', 16, 7);

% second figure: H_L and B_L in the plate, and the magnetization curve
figure;
Hsel = [1000 10000];
for q = 1:2
  subplot(2,2,q); hold on;
  W  = wave1{Hwave == Hsel(q)};
  BL = Bfun(W(:,3));
  plot(W(:,1)*1e3, W(:,3)/max(abs(W(:,3))), '-', 'Color', col(1,:));
  plot(W(:,1)*1e3, BL/max(abs(BL)), '--', 'Color', col(2,:));
  plot(tt*1e3, sin(w*tt), ':', 'Color', [0.5 0.5 0.5]);
  xlabel('$t$ [ms]'); ylabel('normalized');
  title(sprintf('$H_i=%g$ A/m', Hsel(q)));
  legend('$H_L/\max|H_L|$', '$B_L/\max|B_L|$', '$H_i(t)$', ...
         'Location', 'southwest', 'Box', 'off');
  grid on; box on; xlim([0 T*1e3]); ylim([-1.1 1.1]);
end
subplot(2,2,[3 4]);
Hc_ = logspace(0, log10(1.2e4), 200);
semilogx(Hc_, Bfun(Hc_), 'k-'); hold on;
for q = 2:numel(Hwave)
  HLm = max(abs(wave1{q}(:,3)));
  semilogx([HLm HLm], [0 Bfun(HLm)], '--', 'Color', col(q-1,:));
end
xlabel('$H$ [A/m]'); ylabel('$B$ [T]');
lab = arrayfun(@(a) sprintf('peak $H_L$, $H_i=%g$ A/m', a), Hwave(2:end), ...
              'UniformOutput', false);
legend([{'$B(H)$'}, lab], 'Location', 'northwest', 'Box', 'off');
grid on; box on; xlim([1 1.2e4]);
save_fig('shield_nonlinear_HB', 16, 12);

%% ------------------------------------------------------------------------
function [tt, Y] = solve_cell(N, F, Mfun, T, nper, npts, singular, atol)
% Integrates M(y) y' = N y + F(t) from rest over nper periods and returns the
% samples of the last period.  y = 0 at t = 0 is consistent, because the
% source is zero there.  atol: absolute tolerance, scalar or one per unknown.
  if singular, ms = 'yes'; else, ms = 'no'; end
  opts = odeset('Mass', Mfun, 'MStateDependence', 'strong', ...
                'MassSingular', ms, ...
                'RelTol', 1e-7, 'AbsTol', atol, 'MaxStep', T/200);
  tl = linspace((nper-1)*T, nper*T, npts+1);  tl(end) = [];
  t0 = linspace(0, (nper-1)*T, 50*(nper-1)+1);  t0(end) = [];  % transient
  rhs = @(t,y) N*y + F(t);
  [tt, Y] = ode15s(rhs, [t0 tl], zeros(size(N,1),1), opts);
  tt = tt(end-npts+1:end);  Y = Y(end-npts+1:end,:);
end

function r = hb_stats(Hi, HL, Bfun)
% 3rd harmonic, THD (harmonics 2 to 11) and peak/fundamental of the field H_L
% and of the flux density B_L = B(H_L) in the plate
  r = Hi;
  for x = {HL, Bfun(HL)}
    X = abs(fft(x{1}))/numel(x{1})*2;  h = X(2:12);
    r = [r, 100*h(3)/h(1), 100*norm(h(2:end))/h(1), max(abs(x{1}))/h(1)];
  end
end

function r = postproc(Hi, HL, Ht, mud, mu0)
% peak field in the inductor(s), smallest mu_d/mu0, SE on the fundamental and
% on the peak, 3rd, 5th, 7th harmonic and THD of the transmitted field [%]
  X  = abs(fft(Ht))/numel(Ht)*2;  h = X(2:12);
  r  = [Hi, max(abs(HL(:))), min(mud(HL(:)))/mu0, 20*log10(Hi/h(1)), ...
        20*log10(Hi/max(abs(Ht))), 100*h([3 5])'/h(1), 100*norm(h(2:end))/h(1)];
end

function print_table(name, r)
  fprintf('\n%s\n', name);
  fprintf('%9s %10s %9s %9s %9s %7s %7s %7s\n', 'Hi [A/m]', 'max|HL|', ...
          'min mud/mu0', 'SE1 [dB]', 'SEpk [dB]', 'h3 [%]', 'h5 [%]', 'THD [%]');
  fprintf('%9.4g %10.4g %9.0f %9.2f %9.2f %7.1f %7.1f %7.1f\n', r');
end

function SE = se_ladder(d, N, mu, gam, w, eta0)
% Ei/Et of N pi cells in cascade, closed on eta0 and fed through eta0
  Y = gam*d/(2*N);  Z = 1j*w*mu*d/N;
  P = [1+Z*Y, Z; Y*(2+Z*Y), 1+Z*Y];  T = P^N;
  SE = (T(1,1) + T(1,2)/eta0 + eta0*T(2,1) + T(2,2))/2;
end
