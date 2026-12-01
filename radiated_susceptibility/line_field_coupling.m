% line_field_coupling.m
% Radiated susceptibility of a single-conductor line above a ground plane:
% distributed sources impressed by a plane wave, terminal voltages against
% frequency, comparison with a susceptibility threshold, and dependence on the
% direction of incidence and on the polarization, and what changes with the
% amplitude-modulated, stepped test signal of IEC 61000-4-3.
%
% The line of length L, at a height h above a perfectly conducting plane, is
% closed on Z1 at x = 0 and on Z2 at x = L.  The incident field is the sum of
% the primary plane wave and of the wave reflected by the plane; the two
% distributed sources Es(x) and Js(x) are those of the phase-voltage
% formulation, and the terminal voltages follow from the chain parameters of
% the excited line with the lumped sources Vs and Is.
%
% The script prints the numbers quoted in the exercise and redraws its figure.
%
% Requires: sources.m, terminals.m, kernel.m
%
% Runs under Octave and Matlab.

clear; close all;

c0   = 299792458;                 % speed of light [m/s]
mu0  = 4*pi*1e-7;                 % permeability of vacuum [H/m]
eps0 = 1/(mu0*c0^2);              % permittivity of vacuum [F/m]

rw  = 0.4e-3;                     % wire radius [m]
h   = 25e-3;                      % height above the plane [m]
L   = 3.0;                        % length of the line [m]
Z1  = 50;                         % termination at x = 0 [ohm]
Z2  = 1000;                       % termination at x = L [ohm]
E0  = 10;                         % amplitude of the primary wave [V/m]
Vth = 10e-3;                      % susceptibility threshold of the receiver [V]

lg = log(2*h/rw);
Lp = mu0/(2*pi)*lg;               % p.u.l. inductance [H/m]
Cp = 2*pi*eps0/lg;                % p.u.l. capacitance [F/m]
Zc = sqrt(Lp/Cp);                 % characteristic impedance [ohm]

% ---- distributed sources and terminal voltages --------------------------
% sources.m gives the amplitudes of the two distributed sources,
% Es(x) = AE*exp(-j kx x) [V/m] and Vi(x) = AV*exp(-j kx x) [V], with
% Js(x) = Y' Vi(x); pol = 'V' vertical (TM), pol = 'H' horizontal (TE).
% terminals.m gives the terminal voltages of the excited line, with the
% integrals int_0^Lx cosh/sinh(gam(Lx-x)) exp(-j kx x) dx of kernel.m.

fprintf('\np.u.l. parameters:  ln(2h/rw) = %.4f\n', lg);
fprintf('  L'' = %.4f uH/m   C'' = %.3f pF/m   Zc = %.1f ohm   v = %.4e m/s\n', ...
        Lp*1e6, Cp*1e12, Zc, 1/sqrt(Lp*Cp));
fprintf('  quarter-wave resonance c0/4L = %.1f MHz, then every %.1f MHz\n', ...
        c0/(4*L)/1e6, c0/(2*L)/1e6);

% ----- distributed sources at the declared direction ---------------------
th = pi/6;  ps = 0;                % theta = 30 deg, psi = 0, vertical pol.
fprintf('\ndistributed sources, vertical polarization, theta = 30 deg, psi = 0\n');
fprintf('   f [MHz]    |Es| [V/m]   2E0 b0 h    |Vi| [V]    |Js| [A/m]   kx L [rad]\n');
for f = [1e6 1e7 1e8]
  [AE, AV, kx] = sources(f, th, ps, 'V', E0, h, c0);
  fprintf('  %8.1f   %10.4e  %10.4e  %9.4f  %11.4e  %9.3f\n', ...
          f/1e6, abs(AE), 2*E0*(2*pi*f/c0)*h, abs(AV), abs(2*pi*f*Cp*AV), kx*L);
end

% ----- terminal voltages against frequency -------------------------------
fprintf('\nterminal voltages, same direction\n');
fprintf('   f [MHz]     |V1| [mV]    |V2| [mV]   short-line estimate [mV]\n');
for f = [1e5 1e6 1e7 25e6 50e6 80e6 125e6 374.8e6]
  [V1, V2] = terminals(f, th, ps, 'V', E0, h, L, Lp, Cp, Z1, Z2, c0);
  est = 2*E0*(2*pi*f/c0)*h*L*Z2/(Z1+Z2);
  fprintf('  %8.1f   %10.2f  %11.2f   %10.2f\n', f/1e6, 1e3*abs(V1), 1e3*abs(V2), 1e3*est);
end

f  = logspace(5, 9, 4001);
V1 = zeros(size(f));  V2 = zeros(size(f));
for k = 1:length(f)
  [a, b] = terminals(f(k), th, ps, 'V', E0, h, L, Lp, Cp, Z1, Z2, c0);
  V1(k) = abs(a);  V2(k) = abs(b);
end
k = find(V2 > Vth, 1);
fprintf('\nthe %.0f mV threshold is first exceeded at %.3f MHz\n', 1e3*Vth, f(k)/1e6);
kb = find(f >= 80e6);
[mx, i] = max(V2(kb));  i = kb(i);
fprintf('worst value in the 80 MHz - 1 GHz band: %.3f V at %.0f MHz, %.1f dB above threshold\n', ...
        mx, f(i)/1e6, 20*log10(mx/Vth));
fprintf('peaks of |V2| (L/lambda in brackets):\n');
for k = 2:length(f)-1
  if V2(k) > V2(k-1) && V2(k) > V2(k+1) && f(k) < 4e8
    fprintf('   %8.1f MHz   %7.3f V   (%.2f)\n', f(k)/1e6, V2(k), f(k)*L/c0);
  end
end

% ----- the electrically short regime does not depend on the elevation ----
fprintf('\nelectrically short line, f = 1 MHz, vertical polarization, psi = 0\n');
fprintf('   theta [deg]   |Es| [mV/m]   |Vi| [V]   |V2| [mV]\n');
for thd = [0 30 60 90]
  [AE, AV] = sources(1e6, thd*pi/180, 0, 'V', E0, h, c0);
  [~, V2s] = terminals(1e6, thd*pi/180, 0, 'V', E0, h, L, Lp, Cp, Z1, Z2, c0);
  fprintf('  %9d    %10.4f   %9.4f  %9.3f\n', thd, 1e3*abs(AE), abs(AV), 1e3*abs(V2s));
end
fprintf('  2 E0 beta0 h = %.4f mV/m,  2 E0 h = %.3f V\n', 1e3*2*E0*(2*pi*1e6/c0)*h, 2*E0*h);

% ----- direction of incidence at a resonance -----------------------------
f0 = 125e6;
fprintf('\n|V2| [V] at f = %.0f MHz against the direction of incidence\n', f0/1e6);
for pol = ['V' 'H']
  fprintf('  polarization %c      psi =     0     30     60     90 deg\n', pol);
  for thd = [0 30 60 90]
    fprintf('    theta = %2d deg   ', thd);
    for psd = [0 30 60 90]
      [~, V2s] = terminals(f0, thd*pi/180, psd*pi/180, pol, E0, h, L, Lp, Cp, Z1, Z2, c0);
      fprintf('%7.3f', abs(V2s));
    end
    fprintf('\n');
  end
end
best = 0;
for pol = ['V' 'H']
  for thd = 0:0.5:90
    for psd = 0:0.5:90
      [~, V2s] = terminals(f0, thd*pi/180, psd*pi/180, pol, E0, h, L, Lp, Cp, Z1, Z2, c0);
      if abs(V2s) > best, best = abs(V2s);  bp = pol;  bt = thd;  bs = psd; end
    end
  end
end
fprintf('  worst direction: %.3f V, polarization %c, theta = %.1f deg, psi = %.1f deg\n', best, bp, bt, bs);
[~, Vhead] = terminals(f0, pi/2, pi/2, 'H', E0, h, L, Lp, Cp, Z1, Z2, c0);
fprintf('  head-on wave with E along the line: %.3f V, that is %.1f dB less\n', ...
        abs(Vhead), 20*log10(best/abs(Vhead)));

% ----- worst value over the test band, for each direction ---------------
fb = logspace(log10(80e6), 9, 4000);
fprintf('\nworst |V2| over the 80 MHz - 1 GHz band, for some directions\n');
dirs = {'V', 0, 54; 'V', 0, 0; 'V', 90, 0; 'H', 90, 90; 'H', 30, 45; 'V', 75, 90; 'H', 90, 0; 'V', 90, 90};
for k = 1:size(dirs,1)
  v = 0;
  for x = fb
    [~, V2s] = terminals(x, dirs{k,2}*pi/180, dirs{k,3}*pi/180, dirs{k,1}, E0, h, L, Lp, Cp, Z1, Z2, c0);
    v = max(v, abs(V2s));
  end
  fprintf('  pol %c, theta = %2d deg, psi = %2d deg:  %9.4f V\n', dirs{k,1}, dirs{k,2}, dirs{k,3}, v);
end

% ----- (f) the test signal of IEC 61000-4-3 ------------------------------
% The standard applies, at each frequency fk, the carrier modulated in
% amplitude, e(t) = sqrt(2)*EL*(1 + m*cos(2*pi*fm*t))*cos(2*pi*fk*t), with EL
% the r.m.s. value of the unmodulated carrier, m = 0.8 and fm = 1 kHz; the
% frequency is stepped by 1 % of the preceding value.  The line is linear and
% the envelope is slow, so every voltage computed above with the amplitude E0
% is multiplied on the peaks of the envelope by (1 + m)*sqrt(2)*EL/E0.
EL = 10;  m = 0.8;  fm = 1e3;  dwell = 0.5;
kpk = (1 + m)*sqrt(2)*EL/E0;
fprintf('\n(f) IEC 61000-4-3: EL = %g V/m r.m.s., %g %% AM at %g kHz\n', EL, 100*m, fm/1e3);
fprintf('  envelope peak %.2f V/m: factor %.3f (%+.1f dB) on the amplitude E0 = %g V/m\n', ...
        (1 + m)*sqrt(2)*EL, kpk, 20*log10(kpk), E0);
fprintf('  r.m.s. value of the modulated carrier: %.3f EL\n', sqrt(1 + m^2/2));
nk = floor(log(1e9/80e6)/log(1.01));
fk = 80e6*1.01.^(0:nk);
fprintf('  frequencies in 1 %% steps from 80 MHz to 1 GHz: %d (last %.1f MHz)\n', numel(fk), fk(end)/1e6);
fprintf('  minimum duration: %d x %.1f s = %.0f s per side and polarization, %.1f min for 4 sides x 2 pol.\n', ...
        numel(fk), dwell, numel(fk)*dwell, 8*numel(fk)*dwell/60);
% width of the resonances: -3 dB band of the peak at 374.8 MHz
ff = 360e6:0.02e6:390e6;  v = zeros(size(ff));
for k = 1:numel(ff)
  [~, a] = terminals(ff(k), th, ps, 'V', E0, h, L, Lp, Cp, Z1, Z2, c0);  v(k) = abs(a);
end
w3 = ff(v >= max(v)/sqrt(2));
fprintf('  -3 dB width of the resonance at %.1f MHz: %.1f MHz, against fm = %g kHz\n', ...
        ff(v == max(v))/1e6, (w3(end) - w3(1))/1e6, fm/1e3);
% what the 1 %% steps miss, declared direction
vk = zeros(size(fk));
for k = 1:numel(fk)
  [~, a] = terminals(fk(k), th, ps, 'V', E0, h, L, Lp, Cp, Z1, Z2, c0);  vk(k) = abs(a);
end
fprintf('  theta = 30 deg, psi = 0: maximum on the steps %.3f V at %.1f MHz (swept %.3f V)\n', ...
        max(vk), fk(vk == max(vk))/1e6, mx);
worst = 0;
for n = 3:20                       % resonances inside the band, from 125 MHz
  f0 = (2*n - 1)*c0/(4*L);
  if f0 > 1e9, break; end
  ff = f0 - 6e6:0.02e6:f0 + 6e6;  v = zeros(size(ff));
  for k = 1:numel(ff)
    [~, a] = terminals(ff(k), th, ps, 'V', E0, h, L, Lp, Cp, Z1, Z2, c0);  v(k) = abs(a);
  end
  loss = 20*log10(max(v)/max(vk(abs(fk - f0) < 15e6)));
  if loss > worst, worst = loss;  fw = f0; end
end
fprintf('  largest loss on a single resonance: %.2f dB near %.0f MHz\n', worst, fw/1e6);
% the directions of the real test: wave from the horizon, four sides
fprintf('  wave from the horizon (theta = 0), on the 1 %% steps:\n');
fprintf('     pol   psi [deg]   max|V2| for E0 [V]   on the peaks [V]   above Vth [dB]\n');
for pol = ['V' 'H']
  for psd = [0 90 180 270]
    for k = 1:numel(fk)
      [~, a] = terminals(fk(k), 0, psd*pi/180, pol, E0, h, L, Lp, Cp, Z1, Z2, c0);  vk(k) = abs(a);
    end
    if max(vk) > 0
      fprintf('      %c     %5d       %9.3f            %9.3f         %7.1f\n', pol, psd, max(vk), ...
              kpk*max(vk), 20*log10(kpk*max(vk)/Vth));
    else
      fprintf('      %c     %5d           0                  0             (blind)\n', pol, psd);
    end
  end
end
fprintf('  declared direction on the peaks: %.2f V, %.1f dB above the threshold\n', ...
        kpk*mx, 20*log10(kpk*mx/Vth));
fprintf('  envelope swing at the worst point, m sqrt(2) EL |V2|/E0: %.2f V; 1 %% of it: %.1f mV\n', ...
        m*sqrt(2)*EL*mx/E0, 10*m*sqrt(2)*EL*mx/E0);

% ----- figure ------------------------------------------------------------
figure; loglog(f, V2, 'k-', 'linewidth', 1.5); hold on; grid on;
loglog(f, V1, 'k--', 'linewidth', 1.0);
loglog(f, 2*E0*(2*pi*f/c0)*h*L*Z2/(Z1+Z2), 'color', [.5 .5 .5], 'linestyle', ':');
loglog([1e5 1e9], [Vth Vth], 'color', [.5 .5 .5], 'linewidth', 1.5);
axis([1e5 1e9 1e-4 3]);
xlabel('$f$ [Hz]', 'Interpreter', 'latex');
ylabel('$|V_1|$, $|V_2|$ [V]', 'Interpreter', 'latex');
legend({'$|V_2|$ (1 k$\Omega$ end)', '$|V_1|$ (50 $\Omega$ end)', ...
        'short-line estimate', 'susceptibility threshold'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
set(gca, 'TickLabelInterpreter', 'latex');
