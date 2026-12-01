% stray_capacitance_common_mode.m
%
% Chapter 2, worked exercise on the displacement current: the stray
% capacitance of a floating metal plate above a reference plane, the current
% it carries, and the common-mode voltage budget that follows.
%
% The plate of area A = a*b stands at a height h above the plane and is at a
% common-mode voltage V_cm with respect to it.  Gauss's law applied to a
% closed surface wrapped around the plate, with the field taken uniform in
% the gap, gives the parallel-plate estimate
%
%   C_p = eps0*A/h
%
% which is a lower bound, and a poor one when h is not small compared with
% the sides: the lines of D that leave the edges and the upper face are
% missing.  The capacitance used in the exercise is therefore computed with
% the method of moments: the plate is cut into rectangles of uniform charge
% density, the plane is replaced by the image of the plate, and the potential
% is imposed at the centre of every rectangle.
%
% The Ampere-Maxwell law applied to a contour encircling the lead that feeds
% the plate gives the same circulation of H whichever surface is used: the
% one cut by the lead carries the conduction current, the one that wraps the
% plate carries the displacement current d(D)/dt, and the two are equal.
%
% The current that the radiated emission limit allows on a cable of length
% ell observed at a distance r is, from the chapter on radiated emissions,
%
%   I_lim = E_lim*r*lambda/(60*pi*ell)
%
% where I_lim is the total common-mode current of the cable, r.m.s.: the
% current that the stray capacitance carries returns along the cable as a
% whole.  Inverting i_cm = omega*C_p*V_cm gives the largest common-mode
% voltage compatible with the limit.  The script prints every number quoted
% in the exercise and the coordinates of the pgfplots figure.
%
% Written for MATLAB, R2016b or later (implicit expansion); it also runs under
% GNU Octave. The figure uses the LaTeX interpreter.

clear; close all;

eps0 = 8.8541878128e-12;      % permittivity of vacuum [F/m]
c0   = 299792458;             % speed of light [m/s]
mu0  = 4*pi*1e-7;             % permeability of vacuum [H/m]

% ---------------- the case ----------------
a    = 50e-3;                 % plate side [m]
b    = 60e-3;                 % plate side [m]
A    = a*b;                   % plate area [m^2]
h    = 12e-3;                 % height above the reference plane [m]
rw   = 0.5e-3;                % radius of the lead that feeds the plate [m]
ell  = 1.0;                   % length of the interface cable [m]
r    = 3.0;                   % measuring distance [m]
Lb   = 105e-9;                % inductance of a 10 cm round bonding wire [H]

fprintf('plate %g x %g mm = %g cm^2 at h = %g mm\n', a*1e3, b*1e3, A*1e4, h*1e3);

% ---------------- (a) the stray capacitance ----------------
Cpp  = eps0*A/h;
fprintf('\n(a) parallel-plate estimate  eps0*A/h = %.3f pF\n', Cpp*1e12);
% isolated plate of the same area: equal-area disc, C = 8*eps0*a_eq
aeq  = sqrt(A/pi);
Ciso = 8*eps0*aeq;
fprintf('    equal-area disc radius a_eq = %.2f mm, isolated-plate C = %.3f pF\n', ...
       aeq*1e3, Ciso*1e12);
fprintf('    h/a_eq = %.3f\n', h/aeq);

% method of moments: nx*ny rectangles, finer towards the edges, and the image
nx = 40;  ny = 48;
xe = a/2*(1 - cos(pi*(0:nx)/nx));
ye = b/2*(1 - cos(pi*(0:ny)/ny));
[X1, Y1] = ndgrid(xe(1:end-1), ye(1:end-1));
[X2, Y2] = ndgrid(xe(2:end),   ye(2:end));
x1 = X1(:).';  x2 = X2(:).';              % source cells, as row vectors
y1 = Y1(:).';  y2 = Y2(:).';
xo = (x1 + x2).'/2;  yo = (y1 + y2).'/2;  % match points, as column vectors
% integral of 1/R over a rectangle, seen from a point at a height z above it
F  = @(u, v, z) u.*log(v + sqrt(u.^2 + v.^2 + z^2)) ...
              + v.*log(u + sqrt(u.^2 + v.^2 + z^2)) ...
              - z*atan(u.*v./(z*sqrt(u.^2 + v.^2 + z^2) + (z == 0)));
G  = @(z) F(x2 - xo, y2 - yo, z) - F(x1 - xo, y2 - yo, z) ...
        - F(x2 - xo, y1 - yo, z) + F(x1 - xo, y1 - yo, z);
P    = (G(0) - G(2*h))/(4*pi*eps0);   % potential coefficients, image included
dS   = (x2 - x1).*(y2 - y1);          % areas of the cells
one  = ones(nx*ny, 1);
Cmom = dS*(P\one);                    % total charge for 1 V
fprintf('    method of moments, %d x %d cells: C_p = %.2f pF', nx, ny, Cmom*1e12);
fprintf(' = %.2f times the parallel-plate estimate\n', Cmom/Cpp);
Cfree = dS*((G(0)/(4*pi*eps0))\one);
fprintf('    the same plate with no plane: %.2f pF\n', Cfree*1e12);
h1   = 1e-3;                          % the same plate much closer to the plane
C1   = dS*(((G(0) - G(2*h1))/(4*pi*eps0))\one);
fprintf('    at h = %g mm: %.1f pF, parallel-plate estimate %.1f pF\n', ...
       h1*1e3, C1*1e12, eps0*A/h1*1e12);
Cp   = round(Cmom*1e14)*1e-14;        % three figures, as in the notes

Cset = [Cp 10e-12 30e-12];    % the three capacitances carried through
fprintf('    capacitances used: %.2f, %.0f, %.0f pF\n', Cset*1e12);

% ---------------- (b) the two surfaces, at one frequency ----------------
fx   = 100e6;
Vx   = 1.0;                   % 1 V of common mode, as a normalisation
w    = 2*pi*fx;
Egap = Vx/h;                  % electric field in the gap [V/m]
Dgap = eps0*Egap;             % electric displacement [C/m^2]
dDdt = w*Dgap;                % amplitude of dD/dt [A/m^2]
idis = dDdt*A;                % displacement current under the plate, uniform field
icon = w*Cp*Vx;               % conduction current in the lead, equal to the
                              % whole displacement current [A]
Jcon = icon/(pi*rw^2);        % conduction current density in the lead [A/m^2]
rc   = 5e-3;                  % radius of the Ampere contour [m]
Hc   = icon/(2*pi*rc);        % circulation / (2 pi rc) [A/m]
q    = Cp*Vx;                 % charge stored on the plate [C]

fprintf('\n(b) at f = %g MHz with V_cm = %g V:\n', fx/1e6, Vx);
fprintf('    E in the gap          = %.2f V/m\n', Egap);
fprintf('    D in the gap          = %.4g C/m^2\n', Dgap);
fprintf('    |dD/dt|               = %.4f A/m^2\n', dDdt);
fprintf('    under the plate       = %.4g mA  (dD/dt over A, uniform field)\n', idis*1e3);
fprintf('    omega*C_p*V_cm        = %.4g mA  (all the displacement current)\n', icon*1e3);
fprintf('    J_c in the lead       = %.1f A/m^2 = %.3f mA/mm^2 (r_w = %g mm)\n', ...
       Jcon, Jcon*1e-6*1e3, rw*1e3);
fprintf('    ratio J_c/(dD/dt)     = %.4g\n', Jcon/dDdt);
fprintf('    H on a contour of %g mm = %.4f A/m\n', rc*1e3, Hc);
fprintf('    charge on the plate   = %.4g pC, omega*q = %.4g mA\n', q*1e12, w*q*1e3);

% ---------------- (c) the budget ----------------
% class B limit of CISPR 32 at 3 m, quasi-peak: 40 and 47 dBuV/m
EdB   = [40 47];  fstep = 230e6;
fprintf('\n(c) class B at %g m: %.0f dBuV/m below %g MHz, %.0f dBuV/m above\n', ...
       r, EdB(1), fstep/1e6, EdB(2));

% total common-mode current of the cable that brings the field to the limit
Ilim = @(f, r, ell, c0, EdB, fstep) ...
       1e-6*10.^((EdB(1)*(f <= fstep) + EdB(2)*(f > fstep))/20).*r.*(c0./f)/(60*pi*ell);

for f = [30e6 100e6 230e6 300e6 1e9]
  I = Ilim(f, r, ell, c0, EdB, fstep);
  fprintf('    f = %6.0f MHz: I_lim = %8.3f uA', f/1e6, I*1e6);
  fprintf('   V_cm,max =');
  fprintf(' %9.4g mV', 1e3*I./(2*pi*f*Cset));
  fprintf('   (C_p = %.2f, %.0f, %.0f pF)\n', Cset*1e12);
end

I100 = Ilim(fx, r, ell, c0, EdB, fstep);
fprintf('\n    at %g MHz: i_cm/I_lim = %.4g = %.1f dB for V_cm = %g V\n', ...
       fx/1e6, icon/I100, 20*log10(icon/I100), Vx);
fprintf('    allowed V_cm at %g MHz = %.4g mV (C_p = %.3f pF)\n', ...
       fx/1e6, 1e3*I100/(2*pi*fx*Cp), Cp*1e12);

% frequency at which a declared V_cm reaches the limit: 2 pi f C V = I_lim(f)
Vd = 10e-3;
fprintf('\n    with V_cm = %g mV the limit is reached at\n', Vd*1e3);
for k = 1:numel(Cset)
  % below the step: E constant, I_lim = E*r*c0/(60*pi*ell*f)
  E1 = 1e-6*10^(EdB(1)/20);
  f1 = sqrt(E1*r*c0/(60*pi*ell*2*pi*Cset(k)*Vd));
  fprintf('      C_p = %5.2f pF :  f = %7.2f MHz\n', Cset(k)*1e12, f1/1e6);
end

% ---------------- (d) the series resonance of the common-mode path --------
f0 = 1/(2*pi*sqrt(Lb*Cp));
fprintf('\n(d) C_p = %.3f pF with a 10 cm bonding wire of %g nH resonates at %.0f MHz\n', ...
       Cp*1e12, Lb*1e9, f0/1e6);
fprintf('    lambda/2pi at %g MHz = %.3f m, measuring distance %g m: far field\n', ...
       fx/1e6, c0/fx/(2*pi), r);
fprintf('    electrical size of the plate at %g MHz: a/lambda = %.4f\n', ...
       fx/1e6, a/(c0/fx));

% ---------------- coordinates of the pgfplots figure ---------------------
% V_cm,max against frequency for the three capacitances
fp = sort([logspace(log10(30e6), log10(1e9), 40), fstep*(1-1e-9), fstep*(1+1e-9)]);
fprintf('\n--- pgfplots coordinates: V_cm,max [mV] versus f [MHz] ---\n');
for k = 1:numel(Cset)
  Vp = Ilim(fp, r, ell, c0, EdB, fstep)./(2*pi*fp*Cset(k));
  fprintf('\nC_p = %.3f pF:\n', Cset(k)*1e12);
  fprintf('(%.4g,%.4g) ', [fp/1e6; Vp*1e3]);
  fprintf('\n');
end

figure;
sty = {'k-', 'k--', 'k:'};
for k = 1:numel(Cset)
  Vp = Ilim(fp, r, ell, c0, EdB, fstep)./(2*pi*fp*Cset(k));
  loglog(fp/1e6, Vp*1e3, sty{k}, 'LineWidth', 1.2); hold on;
end
grid on;
xlabel('$f$ [MHz]', 'Interpreter', 'latex');
ylabel('$|V_{cm}|_{\max}$ [mV]', 'Interpreter', 'latex');
legend({'$C_p=4.65$ pF', '$C_p=10$ pF', '$C_p=30$ pF'}, 'Interpreter', 'latex', 'Location', 'northeast');
title('Common-mode voltage budget, class B, $1$ m cable at $3$ m', 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
