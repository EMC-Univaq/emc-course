% shield_transfer_impedance.m
% Transfer impedance of a continuous tubular shield, of a braided shield and of
% a helically wound tape shield, all of the same radius and of the same d.c.
% resistance, and voltage they let through to the inner conductor of a shielded
% cable illuminated by a plane wave.
%
% The cable, of length L at a height h above a perfectly conducting plane, is
% split into an external line, the outer surface of the shield over the plane,
% and an internal line, the inner conductor inside the shield.  The external
% line is excited by the distributed sources of the incident field and gives
% the shield current Is(x); the internal line is excited by the distributed
% sources Zt'Is(x) and -Yt'Vs(x) and gives the voltage at the receiver.
%
% The script prints the numbers quoted in the exercise and redraws its figures.
%
% Requires: chi_vance.m, Zt_tube.m, Zt_braid.m, Zt_tape.m, Zse.m, pdepth.m,
% kernel.m,
% external_line.m, internal_line.m
%
% Runs under Octave and Matlab.

clear; close all;

c0   = 299792458;                 % speed of light [m/s]
mu0  = 4*pi*1e-7;                 % permeability of vacuum [H/m]
eps0 = 1/(mu0*c0^2);              % permittivity of vacuum [F/m]
gcu  = 5.8e7;                     % conductivity of copper [S/m]

b0   = 0.98e-3;                   % radius of the inner conductor [m]
a    = 3.5e-3;                    % inner radius of the shield [m]
b1   = 3.8e-3;                    % outer radius of the shield [m]
epsr = 2.3;                       % relative permittivity of the dielectric
h    = 25e-3;                     % height of the cable above the plane [m]
L    = 3.0;                       % length of the cable [m]
Ze   = 2.0;                       % bonding impedance of each chassis [ohm]
ZL   = 50;                        % terminations of the internal line [ohm]
E0   = 10;                        % amplitude of the primary wave [V/m]
Vth  = 10e-3;                     % susceptibility threshold of the receiver [V]
Cst  = 100e-12;                   % stray capacitance of an insulated chassis [F]

dw   = 0.16e-3;                   % diameter of a filament of the braid [m]
Nf   = 8;                         % filaments per bundle
nf   = 24;                        % bundles
alb  = 30*pi/180;                 % braid angle
alt  = 60*pi/180;                 % spiral angle of the tape shield

% ----- braid, and the tube and the tape of the same d.c. resistance ------
F  = Nf*dw*nf/(4*pi*a*cos(alb));  K = F*(2-F);
R0 = 4/(pi*dw^2*Nf*nf*gcu*cos(alb));          % d.c. resistance [ohm/m]
chi = chi_vance(alb);                          % Vance's correction factor
Mp = pi*mu0/(6*nf)*(1-K)^1.5*chi;              % hole inductance [H/m]
fc = R0/(2*pi*Mp);
D  = 1/(2*pi*gcu*a*R0);                        % equivalent wall thickness [m]
fD = 1/(pi*mu0*gcu*D^2);                       % frequency at which delta = D
Mt = mu0*tan(alt)^2/(4*pi);                    % transfer inductance of the tape
W  = 2*pi*a*cos(alt);
eps = epsr*eps0;
Ccs = 2*pi*eps/log(a/b0);  Csp = 2*pi*eps0/log(2*h/b1);
Ct  = pi*Ccs*Csp*(1-K)^1.5/(6*eps*nf);         % transfer capacitance of the braid

Lpe = mu0/(2*pi)*log(2*h/b1);  Cpe = 2*pi*eps0/log(2*h/b1);  Zce = sqrt(Lpe/Cpe);
Lpi = mu0/(2*pi)*log(a/b0);    Cpi = Ccs;                    Zci = sqrt(Lpi/Cpi);

fprintf('\nbraid: F = %.4f, K = %.4f, R0'' = %.3f mohm/m, chi = %.3f,\n', F, K, 1e3*R0, chi);
fprintf('       M'' = %.4f nH/m, fc = %.2f MHz\n', 1e9*Mp, fc/1e6);
fprintf('tube : same R0'' with a wall D = %.4f mm; delta = D at %.1f kHz\n', 1e3*D, fD/1e3);
fprintf('tape : d = %.4f mm, alpha = 60 deg, W = %.2f mm, sec^2(alpha) R0'' = %.2f mohm/m\n', ...
        1e3*D, 1e3*W, 1e3*R0/cos(alt)^2);
fprintf('       Mt = mu0 tan^2(alpha)/4pi = %.0f nH/m = %.0f times M'' (%.1f dB)\n', ...
        1e9*Mt, Mt/Mp, 20*log10(Mt/Mp));
fprintf('external line: L'' = %.4f uH/m, C'' = %.3f pF/m, Zce = %.1f ohm\n', 1e6*Lpe, 1e12*Cpe, Zce);
fprintf('internal line: Zci = %.2f ohm, v = c0/%.3f; Ccs'' = %.1f pF/m, Ct'' = %.4f pF/m\n', ...
        Zci, c0*sqrt(Lpi*Cpi), 1e12*Ccs, 1e12*Ct);
fprintf('external line resonances: lambda/4 at %.1f MHz, lambda/2 at %.1f MHz\n', ...
        c0/(4*L)/1e6, c0/(2*L)/1e6);
fprintf('shield current at the plateau, 2 E0 h/Zce = %.3f mA\n', 1e3*2*E0*h/Zce);

% ----- the three transfer impedances -------------------------------------
% Zt_tube.m, Zt_braid.m and Zt_tape.m, which use the penetration depth of
% pdepth.m; Zse.m is the impedance of the shield wall.
%
% ----- external line: shield current and shield-to-plane voltage ---------
% external_line.m: grazing end-fire incidence, vertical polarization
% (theta = 0, psi = 0), with the integrals of kernel.m.
%
% ----- internal line excited by Zt'Is(x) and -Yt'Vs(x) -------------------
% internal_line.m.

xs = linspace(0, L, 601);
fprintf('\nshield bonded at both ends (Ze = %.0f ohm): current and voltage let through\n', Ze);
fprintf('   f [MHz]   |Is(0)| [mA]   |Zt| tube    |Zt| braid   |Zt| tape  |  Vi tube    Vi braid   Vi tape [V]\n');
for f = [1e4 1e5 1e6 5e6 1e7 25e6 1e8 3e8 1e9]
  [Vx, Ix] = external_line(f, xs, Ze, Ze, E0, h, L, Lpe, Cpe, b1, D, gcu, mu0, c0);
  Zb = Zt_braid(f, R0, dw, Mp, gcu, mu0);
  [~, vt] = internal_line(f, xs, Zt_tube(f,R0,D,gcu,mu0)*Ix, 0*Vx, L, Lpi, Cpi, ZL);
  [~, vb] = internal_line(f, xs, Zb*Ix, -(1i*2*pi*f*Ct)*Vx, L, Lpi, Cpi, ZL);
  [~, vp] = internal_line(f, xs, Zt_tape(f,R0,D,a,alt,gcu,mu0)*Ix, 0*Vx, L, Lpi, Cpi, ZL);
  fprintf('  %8.3f   %10.3f   %10.3e  %10.3e  %10.3e | %9.3e %9.3e %9.3e\n', f/1e6, ...
     1e3*abs(Ix(1)), abs(Zt_tube(f,R0,D,gcu,mu0)), abs(Zb), ...
     abs(Zt_tape(f,R0,D,a,alt,gcu,mu0)), abs(vt), abs(vb), abs(vp));
end

fprintf('\nratio of the transfer impedances\n');
for f = [1e5 1e6 2e6 1e7 1e8]
  zt = abs(Zt_tube(f,R0,D,gcu,mu0));  zb = abs(Zt_braid(f,R0,dw,Mp,gcu,mu0));
  zp = abs(Zt_tape(f,R0,D,a,alt,gcu,mu0));
  fprintf('  %7.2f MHz: braid/tube %7.1f dB   tape/tube %7.1f dB   tape/braid %6.1f dB\n', ...
          f/1e6, 20*log10(zb/zt), 20*log10(zp/zt), 20*log10(zp/zb));
end
ff = logspace(4, 8, 8001);
r = zeros(size(ff));
for k = 1:length(ff)
  r(k) = abs(Zt_braid(ff(k),R0,dw,Mp,gcu,mu0))/abs(Zt_tube(ff(k),R0,D,gcu,mu0));
end
for lev = [sqrt(2) 10 100]
  k = find(r > lev, 1);
  fprintf('  the braid is more than %4.1f dB worse than the tube above %.2f MHz\n', ...
          20*log10(lev), ff(k)/1e6);
end

fprintf('\nworst voltage let through in the 80 MHz - 1 GHz band\n');
fb = logspace(log10(80e6), 9, 1500);
names = {'tube', 'braid', 'tape'};
for j = 1:3
  v = 0;  fw = 0;
  for f = fb
    [Vx, Ix] = external_line(f, xs, Ze, Ze, E0, h, L, Lpe, Cpe, b1, D, gcu, mu0, c0);
    if j == 1, [~, u] = internal_line(f, xs, Zt_tube(f,R0,D,gcu,mu0)*Ix, 0*Vx, L, Lpi, Cpi, ZL);
    elseif j == 2, [~, u] = internal_line(f, xs, Zt_braid(f,R0,dw,Mp,gcu,mu0)*Ix, -(1i*2*pi*f*Ct)*Vx, L, Lpi, Cpi, ZL);
    else, [~, u] = internal_line(f, xs, Zt_tape(f,R0,D,a,alt,gcu,mu0)*Ix, 0*Vx, L, Lpi, Cpi, ZL); end
    if abs(u) > v, v = abs(u);  fw = f; end
  end
  fprintf('  %-6s %10.3e V at %4.0f MHz  (%+6.1f dB with respect to the %.0f mV threshold)\n', ...
          names{j}, v, fw/1e6, 20*log10(v/Vth), 1e3*Vth);
end

% ----- shield bonded at one end only ------------------------------------
fprintf('\nshield bonded at x = 0 only, far chassis with %.0f pF to the plane\n', 1e12*Cst);
fprintf('   f [MHz]   |Is(0)| [A]   max|Vs| [V]   Vi braid [V]  |  both ends: |Is(0)| [A]   Vi [V]\n');
for f = [1e5 1e6 1e7 11.55e6 25e6 1e8 3e8]
  Z2 = 1/(1i*2*pi*f*Cst);
  [Vx, Ix] = external_line(f, xs, Ze, Z2, E0, h, L, Lpe, Cpe, b1, D, gcu, mu0, c0);
  [~, v1] = internal_line(f, xs, Zt_braid(f,R0,dw,Mp,gcu,mu0)*Ix, -(1i*2*pi*f*Ct)*Vx, L, Lpi, Cpi, ZL);
  [Vb, Ib] = external_line(f, xs, Ze, Ze, E0, h, L, Lpe, Cpe, b1, D, gcu, mu0, c0);
  [~, v2] = internal_line(f, xs, Zt_braid(f,R0,dw,Mp,gcu,mu0)*Ib, -(1i*2*pi*f*Ct)*Vb, L, Lpi, Cpi, ZL);
  fprintf('  %8.3f  %11.3e  %11.3f  %12.3e  |  %14.3e %11.3e\n', ...
          f/1e6, abs(Ix(1)), max(abs(Vx)), abs(v1), abs(Ib(1)), abs(v2));
end
fr = linspace(2e6, 60e6, 5801);  pk = 0;
for f = fr
  Z2 = 1/(1i*2*pi*f*Cst);
  [Vx, Ix] = external_line(f, xs, Ze, Z2, E0, h, L, Lpe, Cpe, b1, D, gcu, mu0, c0);
  if abs(Ix(1)) > pk, pk = abs(Ix(1));  pv = max(abs(Vx));  pf = f;
    [~, pu] = internal_line(f, xs, Zt_braid(f,R0,dw,Mp,gcu,mu0)*Ix, -(1i*2*pi*f*Ct)*Vx, L, Lpi, Cpi, ZL);
  end
end
fprintf('  resonance of the open external line: |Is| = %.3f A, max|Vs| = %.1f V, Vi = %.3e V at %.2f MHz\n', ...
        pk, pv, abs(pu), pf/1e6);

% ----- figures -----------------------------------------------------------
fp = logspace(4, 9, 400);
zt = zeros(size(fp));  zb = zt;  zp = zt;
for k = 1:length(fp)
  zt(k) = abs(Zt_tube(fp(k),R0,D,gcu,mu0));
  zb(k) = abs(Zt_braid(fp(k),R0,dw,Mp,gcu,mu0));
  zp(k) = abs(Zt_tape(fp(k),R0,D,a,alt,gcu,mu0));
end
figure; loglog(fp, zb, 'k-', 'linewidth', 1.5); hold on; grid on;
loglog(fp, zt, 'k--', 'linewidth', 1.2);
loglog(fp, zp, 'color', [.5 .5 .5], 'linewidth', 1.5);
loglog([1e4 1e9], [R0 R0], 'color', [.5 .5 .5], 'linestyle', ':');
axis([1e4 1e9 1e-8 1e4]);
xlabel('$f$ [Hz]', 'Interpreter', 'latex');
ylabel('$|Z_t''|$ [$\Omega$/m]', 'Interpreter', 'latex');
legend({'braid', 'continuous tube', 'tape, $\alpha = 60$ deg', '$R_0''$'}, ...
       'Interpreter', 'latex', 'Location', 'northwest');
set(gca, 'TickLabelInterpreter', 'latex');

fv = logspace(5, 9, 160);
vt = zeros(size(fv));  vb = vt;  vp = vt;
for k = 1:length(fv)
  f = fv(k);
  [Vx, Ix] = external_line(f, xs, Ze, Ze, E0, h, L, Lpe, Cpe, b1, D, gcu, mu0, c0);
  [~, u] = internal_line(f, xs, Zt_tube(f,R0,D,gcu,mu0)*Ix, 0*Vx, L, Lpi, Cpi, ZL);   vt(k) = abs(u);
  [~, u] = internal_line(f, xs, Zt_braid(f,R0,dw,Mp,gcu,mu0)*Ix, -(1i*2*pi*f*Ct)*Vx, L, Lpi, Cpi, ZL); vb(k) = abs(u);
  [~, u] = internal_line(f, xs, Zt_tape(f,R0,D,a,alt,gcu,mu0)*Ix, 0*Vx, L, Lpi, Cpi, ZL); vp(k) = abs(u);
end
figure; loglog(fv, vb, 'k-', 'linewidth', 1.5); hold on; grid on;
loglog(fv, vt, 'k--', 'linewidth', 1.2);
loglog(fv, vp, 'color', [.5 .5 .5], 'linewidth', 1.5);
loglog([1e5 1e9], [Vth Vth], 'color', [.5 .5 .5], 'linestyle', ':');
axis([1e5 1e9 1e-12 3]);
xlabel('$f$ [Hz]', 'Interpreter', 'latex');
ylabel('$|V_i|$ at the receiver [V]', 'Interpreter', 'latex');
legend({'braid', 'continuous tube', 'tape, $\alpha = 60$ deg', 'threshold'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
set(gca, 'TickLabelInterpreter', 'latex');
