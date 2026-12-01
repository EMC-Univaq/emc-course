% common_mode_current_limit.m
% Common-mode and differential-mode currents that bring the radiated emission
% of a cable up to the class B limit.
%
% The far electric field radiated at the broadside direction (theta = pi/2) by
% a pair of conductors of length ell, spacing d, observed at a distance r, is
%
%   common mode        E_cM = eta0*beta0/(2*pi*r)*ell*I        = 120*pi*ell*I/(r*lambda)
%   differential mode  E_dM = eta0*beta0^2/(4*pi*r)*d*ell*I    = 120*pi^2*d*ell*I/(r*lambda^2)
%
% as obtained in the sections "EM Radiation Due to Common-Mode Currents" and
% "EM Radiation Due to Differential-Mode Currents". In both, I is the r.m.s.
% current of EACH of the two conductors: in common mode the cable as a whole
% carries I_tot = 2*I, and in terms of that total current
%
%   common mode        E_cM = 60*pi*ell*I_tot/(r*lambda)
%
% Inverting them gives the current that just reaches a prescribed limit of the
% field. The script prints the numbers quoted in the text and redraws the
% figure of the common-mode section.
%
% Written for MATLAB; it also runs under GNU Octave. The figure uses the LaTeX
% interpreter.

clear; close all;

c0    = 299792458;          % speed of light [m/s]
mu0   = 4*pi*1e-7;          % permeability of vacuum [H/m]
eta0  = mu0*c0;             % wave impedance of vacuum [ohm]

ell   = 1.0;                % length of the cable [m]
d     = 1e-3;               % spacing of the two conductors [m]
r     = 3.0;                % measuring distance [m]

% ---- class B limit at 3 m, quasi-peak, CISPR 32 (Table A.4): the limit at
%      10 m raised by 10 dB, where the inverse-distance law would give 10.5 dB
fstep   = 230e6;                          % step of the limit [Hz]
Elim_dB = [40 47];                        % dBuV/m at 3 m below and above the step
fprintf('class B at %g m: %.0f dBuV/m (30-230 MHz), %.0f dBuV/m (230-1000 MHz)\n', ...
        r, Elim_dB(1), Elim_dB(2));
fprintf('   the limit at 10 m scaled with 1/r would be %.1f and %.1f dBuV/m\n', ...
        30 + 20*log10(10/r), 37 + 20*log10(10/r));

% ---- phase versus amplitude in the far-field approximation
dphi  = 0.1;                              % phase error [rad]
frac  = dphi/(2*pi);                      % displacement in wavelengths
fprintf('a phase error of %.1f rad corresponds to a path of lambda/%.1f = %.4f lambda\n', ...
        dphi, 2*pi/dphi, frac);
f0    = 300e6;  lam0 = c0/f0;
yd    = frac*lam0;
fprintf('at %.0f MHz (lambda = %.3f m) that is yd = %.1f mm\n', f0/1e6, lam0, yd*1e3);
fprintf('the same yd changes the amplitude 1/rd at r = %g m by %.2f %% = %.3f dB\n', ...
        r, 100*yd/r, 20*log10(1/(1-yd/r)));

% ---- image of a dipole parallel to a conducting plane
f1    = 100e6;  b1 = 2*pi*f1/c0;
for xd = [1e-2 10e-2]
  att = 20*log10(1/sin(b1*xd));
  fprintf('at %.0f MHz a dipole parallel to the plane at xd = %4.0f mm radiates %.1f dB\n', ...
          f1/1e6, xd*1e3, att);
  fprintf('   less than the same dipole normal to it\n');
end
fprintf('raising the conductor from 10 mm to 100 mm gains %.1f dB\n', ...
        20*log10(sin(b1*10e-2)/sin(b1*1e-2)));

% ---- current needed to reach the limit at a given frequency
for fx = [100e6 300e6]
  EdBx = Elim_dB(1 + (fx > fstep));
  Elin = 1e-6*10^(EdBx/20);                % V/m
  Ic   = Elin*r*c0/(120*pi*ell*fx);        % in each conductor
  Id   = Elin*r*c0^2/(120*pi^2*d*ell*fx^2);
  fprintf('\nat %.0f MHz, ell = %g m, r = %g m, limit = %.0f dBuV/m = %.1f uV/m:\n', ...
          fx/1e6, ell, r, EdBx, Elin*1e6);
  fprintf('   common mode       I = %.2f uA in each conductor, %.2f uA in the whole cable\n', ...
          Ic*1e6, 2*Ic*1e6);
  fprintf('   differential mode I = %.2f mA  (d = %g mm)\n', Id*1e3, d*1e3);
  fprintf('   ratio Id/Ic = %.0f = lambda/(pi*d) = %.0f\n', Id/Ic, (c0/fx)/(pi*d));
end

for fg = [30e6 1e9]
  fprintf('at %6.0f MHz the ratio Id/Ic = lambda/(pi*d) = %7.0f = %.1f dB\n', ...
          fg/1e6, (c0/fg)/(pi*d), 20*log10((c0/fg)/(pi*d)));
end

% ---- allowed current against frequency
f     = logspace(log10(30e6), log10(1e9), 400);
EdB   = Elim_dB(1)*(f <= fstep) + Elim_dB(2)*(f > fstep);
E     = 1e-6*10.^(EdB/20);
Icf   = E*r*c0./(120*pi*ell*f);
Idf   = E*r*c0^2./(120*pi^2*d*ell*f.^2);

figure;
loglog(f/1e6, Idf*1e6, 'k--', f/1e6, Icf*1e6, 'k-', 'LineWidth', 1.2);
grid on;
xlabel('$f$ [MHz]', 'Interpreter', 'latex');
ylabel('allowed current [$\mu$A]', 'Interpreter', 'latex');
legend({'differential mode, $d=1$ mm', 'common mode, in each conductor'}, ...
       'Interpreter', 'latex', 'Location', 'northeast');
title(sprintf('$\\ell=%g$ m, $r=%g$ m, class B', ell, r), 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');

% ---- coordinates for the pgfplots figure of the text
fp    = sort([logspace(log10(30e6), log10(1e9), 46), fstep*(1-1e-9), fstep*(1+1e-9)]);
EdBp  = Elim_dB(1)*(fp <= fstep) + Elim_dB(2)*(fp > fstep);
Ep    = 1e-6*10.^(EdBp/20);
Icp   = Ep*r*c0./(120*pi*ell*fp);
Idp   = Ep*r*c0^2./(120*pi^2*d*ell*fp.^2);
fprintf('\ncommon mode coordinates:\n');
fprintf('(%.4g,%.4g) ', [fp/1e6; Icp*1e6]); fprintf('\n');
fprintf('\ndifferential mode coordinates:\n');
fprintf('(%.4g,%.4g) ', [fp/1e6; Idp*1e6]); fprintf('\n');
