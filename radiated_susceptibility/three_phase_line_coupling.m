% three_phase_line_coupling.m
% Radiated susceptibility of a three-phase medium-voltage overhead line:
% per-unit-length matrices and modes of the line above the ground, the
% distributed sources impressed by a plane wave with vertical polarization,
% the voltages induced at the terminals against frequency and against the
% direction of incidence, the case of a medium-wave broadcasting station,
% and the effect of a ground of finite conductivity.
%
% The line, of length ell, has three conductors of radius rw in flat
% formation at the height h, spaced d; it is closed at x = 0 on the busbar
% of the substation, R_S from each phase to ground, and at x = ell on a
% pole-mounted MV/LV transformer, C_T from each phase to ground.
%
% The script prints the numbers quoted in the exercise and redraws its
% figures.
%
% Requires: mtl_terminals.m, kernel.m
%
% Runs under Octave and Matlab.

clear; close all;

c0   = 299792458;                 % speed of light [m/s]
mu0  = 4*pi*1e-7;                 % permeability of vacuum [H/m]
eps0 = 1/(mu0*c0^2);              % permittivity of vacuum [F/m]

h   = 10;                         % height of the conductors [m]
d   = 1;                          % phase spacing [m]
rw  = 5e-3;                       % conductor radius [m]
ell = 1000;                       % length of the line [m]
z   = [-d; 0; d];                 % transverse positions of phases 1, 2, 3 [m]
RS  = 50;                         % substation busbar, each phase to ground [ohm]
CT  = 1e-9;                       % transformer, each phase to ground [F]
gt  = 0.01;                       % ground conductivity for part (e) [S/m]
E0  = 1;                          % amplitude of the primary wave [V/m]

Z1  = RS*eye(3);
Z2f = @(f) eye(3)/(1i*2*pi*f*CT);

% ----- (a) per-unit-length matrices and modes ----------------------------
P = zeros(3);
for i = 1:3
  for j = 1:3
    if i == j
      P(i,j) = log(2*h/rw);
    else
      P(i,j) = log(sqrt((2*h)^2 + (z(i)-z(j))^2)/abs(z(i)-z(j)));
    end
  end
end
P  = P/(2*pi*eps0);               % potential coefficients [m/F]
Lp = mu0*eps0*P;                  % inductance matrix [H/m]
Cp = inv(P);                      % capacitance matrix [F/m]
Zc = c0*Lp;                       % characteristic impedance matrix [ohm]

fprintf('\n(a) per-unit-length matrices\n');
fprintf('  P [1e9 m/F] =\n');   disp(P/1e9);
fprintf('  L [uH/m] =\n');      disp(Lp*1e6);
fprintf('  C [pF/m] =\n');      disp(Cp*1e12);
fprintf('  Zc [ohm] =\n');      disp(Zc);
[T, Zm] = eig(Zc);  [zm, k] = sort(diag(Zm), 'descend');  T = T(:,k);
for k = 1:3
  [~, i] = max(abs(T(:,k)));  T(:,k) = T(:,k)*sign(T(i,k));
  fprintf('  mode %d: Zc = %6.1f ohm, vector [%6.3f %6.3f %6.3f]\n', k, zm(k), T(:,k));
end
fprintf('  [1 1 1] = %.4f t0 + %.4f t1 + %.4f t2\n', T'*ones(3,1));

% ----- (b) distributed sources at 1 MHz ----------------------------------
f = 1e6;  th = 30*pi/180;  ps = 0;
[~, ~, ~, ~, X] = mtl_terminals(f, th, ps, E0, h, z, ell, Lp, Cp, Z1, Z2f(f), c0);
fprintf('\n(b) sources at 1 MHz, theta = 30 deg, psi = 0, perfect ground\n');
fprintf('  beta0 h sin(theta) = %.4f rad\n', 2*pi*f/c0*h*sin(th));
fprintf('  |Es| = %.4f %.4f %.4f V/m,  |Vi| = %.3f %.3f %.3f V\n', abs(X.a), abs(X.Vi));
fprintf('  |Vs| = %.3f %.3f %.3f V,     |Is| = %.2f %.2f %.2f mA\n', abs(X.Vs), 1e3*abs(X.Is));
fprintf('  phase lag between the outer phases at theta = 0, psi = 90 deg: %.4f rad\n', ...
        2*pi*f/c0*2*d);

% ----- (c) terminal voltages against frequency, perfect ground ------------
fs = 10e3:50:2e6;
dirs = [0 0; 0 90; 30 0];          % [theta psi] in degrees
V2c = zeros(numel(fs), 3, size(dirs,1));
for m = 1:size(dirs,1)
  for k = 1:numel(fs)
    [~, v2] = mtl_terminals(fs(k), dirs(m,1)*pi/180, dirs(m,2)*pi/180, E0, h, z, ell, ...
                            Lp, Cp, Z1, Z2f(fs(k)), c0);
    V2c(k,:,m) = v2.';
  end
end
fprintf('\n(c) peaks of |V2| of phase 1 [kHz, V], perfect ground\n');
for m = 1:size(dirs,1)
  a = abs(V2c(:,1,m));
  fprintf('  theta = %2d, psi = %2d deg:', dirs(m,1), dirs(m,2));
  for k = 2:numel(fs)-1
    if a(k) > a(k-1) && a(k) > a(k+1) && fs(k) < 1e6
      fprintf('  %.1f/%.1f', fs(k)/1e3, a(k));
    end
  end
  fprintf('\n');
end
Zc0 = zm(1);
fprintf('  roots of tan(beta0 ell) = 1/(w CT Zc0), Zc0 = %.1f ohm [kHz]:', Zc0);
for k = 1:7
  lo = (k-1)*c0/(2*ell) + 1;  hi = lo + c0/(4*ell) - 2;
  fr = fzero(@(x) tan(2*pi*x/c0*ell) - 1/(2*pi*x*CT*Zc0), [lo hi]);
  fprintf(' %.1f', fr/1e3);
end
fprintf('\n');
[~, k] = min(abs(fs - 60.4e3));
[~, ~, i1] = mtl_terminals(fs(k), 0, 0, E0, h, z, ell, Lp, Cp, Z1, Z2f(fs(k)), c0);
fprintf('  currents into the busbar at 60.4 kHz, theta = psi = 0: %.3f %.3f %.3f A\n', abs(i1));

% ----- (d) a medium-wave broadcasting station ----------------------------
fprintf('\n(d) 1 MHz, grazing incidence, Etot = 2 V/m (E0 = 1 V/m)\n');
fprintf('   psi [deg]   |V2| [V]               |V2_1-V2_2|  |V2_1-V2_3|  |sum I1| [mA]\n');
best = 0;
for psd = 0:90
  [v1, v2, i1] = mtl_terminals(1e6, 0, psd*pi/180, E0, h, z, ell, Lp, Cp, Z1, Z2f(1e6), c0);
  if max(abs(v2)) > best, best = max(abs(v2));  bp = psd; end
  if any(psd == [0 30 45 60 90])
    fprintf('   %4d     %6.2f %6.2f %6.2f     %7.3f      %7.3f      %7.1f\n', psd, abs(v2), ...
            abs(v2(1)-v2(2)), abs(v2(1)-v2(3)), 1e3*abs(sum(i1)));
  end
end
fprintf('  worst azimuth: psi = %d deg, %.2f V\n', bp, best);
fmw = 526.5e3:0.5e3:1606.5e3;
for psd = [0 90]
  v = zeros(size(fmw));
  for k = 1:numel(fmw)
    [~, v2] = mtl_terminals(fmw(k), 0, psd*pi/180, E0, h, z, ell, Lp, Cp, Z1, Z2f(fmw(k)), c0);
    v(k) = max(abs(v2));
  end
  [mx, k] = max(v);
  fprintf('  worst over the medium-wave band, psi = %2d deg: %.1f V at %.1f kHz\n', ...
          psd, mx, fmw(k)/1e3);
end

% ----- (e) a ground of finite conductivity --------------------------------
fprintf('\n(e) ground of conductivity %.3g S/m, theta = 30 deg, psi = 0\n', gt);
for f = [60e3 1e6]
  w = 2*pi*f;  b = w/c0;  st = sin(th);
  [~, v2, ~, ~, X] = mtl_terminals(f, th, 0, E0, h, z, ell, Lp, Cp, Z1, Z2f(f), c0, gt);
  p = 1/sqrt(1i*w*gt*mu0);
  fprintf('  f = %4.0f kHz: Gv = %.3f%+.3fj, |Ex(h)| = %.4f V/m (perfect ground %.4f), |Ex(0)| = %.4f V/m\n', ...
          f/1e3, real(X.Gv), imag(X.Gv), abs(X.a(1)), 2*st*abs(sin(b*h*st)), abs(st*(1-X.Gv)));
  fprintf('      p = %.2f%+.2fj m,  Zg11 = %.4f%+.4fj ohm/m,  w L11 = %.3f ohm/m\n', ...
          real(p), imag(p), real(X.Zp(1,1)), imag(X.Zp(1,1)) - w*Lp(1,1), w*Lp(1,1));
  for k = 1:3
    fprintf('      mode %d: attenuation %.2f dB/km, velocity %.4f c0\n', k, ...
            8.686e3*abs(real(X.g(k))), w/abs(imag(X.g(k)))/c0);
  end
  fprintf('      |V2| = %.2f %.2f %.2f V\n', abs(v2));
  fprintf('      internal resistance of the conductor: %.4f ohm/m\n', ...
          1/(2*pi*rw*sqrt(2/(w*mu0*3.5e7))*3.5e7));
end
V2e = zeros(numel(fs), 3);
for k = 1:numel(fs)
  [~, a] = mtl_terminals(fs(k), th, 0, E0, h, z, ell, Lp, Cp, Z1, Z2f(fs(k)), c0, gt, false);
  [~, b] = mtl_terminals(fs(k), th, 0, E0, h, z, ell, Lp, Cp, Z1, Z2f(fs(k)), c0, gt, true);
  V2e(k,:) = [abs(V2c(k,1,3)) abs(a(1)) abs(b(1))];
end
lab = {'perfect ground', 'lossy ground, field only', 'lossy ground, field and Zg'};
for m = 1:3
  a = V2e(:,m);  fprintf('  %-27s peaks [kHz/V]:', lab{m});  c = 0;
  for k = 2:numel(fs)-1
    if a(k) > a(k-1) && a(k) > a(k+1) && c < 10
      fprintf(' %.1f/%.1f', fs(k)/1e3, a(k));  c = c + 1;
    end
  end
  fprintf('\n');
end

% ----- figures -------------------------------------------------------------
figure; hold on; box on; grid on;
st = {'k-', 'k--', '-'};
for m = 1:3
  hl = semilogy(fs/1e6, abs(V2c(:,1,m)), st{m}, 'linewidth', 1.2);
  if m == 3, set(hl, 'color', [.5 .5 .5]); end
end
set(gca, 'yscale', 'log');  axis([0 2 0.3 1000]);
xlabel('$f$ [MHz]', 'Interpreter', 'latex');
ylabel('$|V_{2,1}|/E_0$ [m]', 'Interpreter', 'latex');
legend({'$\theta=0$, $\psi=0$', '$\theta=0$, $\psi=90^\circ$', '$\theta=30^\circ$, $\psi=0$'}, ...
       'Interpreter', 'latex', 'Location', 'northeast');
set(gca, 'TickLabelInterpreter', 'latex');

figure; hold on; box on; grid on;
semilogy(fs/1e6, V2e(:,1), 'k-', 'linewidth', 1.2);
semilogy(fs/1e6, V2e(:,2), '-', 'color', [.55 .55 .55], 'linewidth', 1.0);
semilogy(fs/1e6, V2e(:,3), 'k--', 'linewidth', 1.2);
set(gca, 'yscale', 'log');  axis([0 2 0.3 1000]);
xlabel('$f$ [MHz]', 'Interpreter', 'latex');
ylabel('$|V_{2,1}|/E_0$ [m]', 'Interpreter', 'latex');
legend(lab, 'Interpreter', 'latex', 'Location', 'northeast');
set(gca, 'TickLabelInterpreter', 'latex');
