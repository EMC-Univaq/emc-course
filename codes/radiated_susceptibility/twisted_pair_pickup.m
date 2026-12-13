% twisted_pair_pickup.m
% Differential-mode pick-up of a twisted two-wire line illuminated by a plane
% wave traveling along the line (worst case, end-fire incidence).
%
% The line is modeled, as in the planar model of Chapter "Radiated
% susceptibility of lines", as a cascade of N loops of length ls = p/2 and area
% s*ls, whose orientation is reversed from one loop to the next.  The
% open-circuit differential electromotive force is the alternating sum of the
% contributions of the single loops.  The script prints the numbers quoted in
% the text and redraws the figure of the section "Twisted two-wire line".
%
% Requires: emf.m
%
% Runs under Octave and Matlab.

clear; close all;

c0    = 299792458;          % speed of light [m/s]
mu0   = 4*pi*1e-7;          % permeability of vacuum [H/m]
eta0  = mu0*c0;             % wave impedance of vacuum [ohm]

E0    = 10;                 % incident electric field [V/m] (IEC 61000-4-3)
H0    = E0/eta0;            % incident magnetic field [A/m]
s     = 1e-3;               % separation between the two wires [m]
p     = 20e-3;              % twist pitch [m]
ls    = p/2;                % length of one half twist (one loop) [m]
N     = 200;                % number of loops (even)
L     = N*ls;               % length of the line [m]
h     = 30e-3;              % height of the pair above the ground plane [m]
eps_u = 0.01;               % fractional unbalance of the terminations

fprintf('eta0 = %.2f ohm,  H0 = %.4g A/m\n', eta0, H0);
fprintf('L = %.2f m,  p = %.0f mm,  ls = %.0f mm,  N = %d loops\n', L, 1e3*p, 1e3*ls, N);

% ----- open-circuit differential e.m.f., exact alternating sum: emf.m -----
flist = [1e6 1e7 1e8 1e9 1e10];
fprintf('\n   f [Hz]     untwisted [V]   twisted [V]    ratio [dB]   |tan(pi p/2 lambda)| [dB]\n');
for f = flist
  Vu = emf(f, +1, N, ls, s, H0, c0, mu0);     % same loops, all in the same sense
  Vt = emf(f, -1, N, ls, s, H0, c0, mu0);     % alternating loops
  x  = pi*p/(2*c0/f);
  fprintf('%9.3g   %12.4g   %12.4g   %10.2f   %12.2f\n', ...
          f, Vu, Vt, 20*log10(Vt/Vu), 20*log10(abs(tan(x))));
end

% ----- the three reference levels ----------------------------------------
f0 = 1e8;
Vu0 = emf(f0, +1, N, ls, s, H0, c0, mu0);
Vt0 = emf(f0, -1, N, ls, s, H0, c0, mu0);
Vc0 = emf(f0, +1, N, ls, h, H0, c0, mu0);       % common-mode loop, area h*L
fprintf('\nat f = %.0f MHz:\n', f0/1e6);
fprintf('  untwisted pair                       %8.3f mV\n', 1e3*Vu0);
fprintf('  twisted pair (even N)                %8.3f mV\n', 1e3*Vt0);
fprintf('  common-mode e.m.f.                   %8.3f  V\n', Vc0);
fprintf('  differential part of it (%.0f%% unbal.) %8.3f mV\n', 100*eps_u, 1e3*eps_u*Vc0);

fprintf('\nfloors relative to the untwisted pair:\n');
fprintf('  one uncanceled half twist   1/N     = %6.1f dB\n', 20*log10(1/N));
fprintf('  common mode, %.0f%% unbalance  eps h/s = %6.1f dB\n', 100*eps_u, 20*log10(eps_u*h/s));
fx = c0/(pi*p)*2*atan(1/N);                 % where tan curve meets the 1/N floor
fy = c0/(pi*p)*2*atan(eps_u*h/s);           % where it meets the common-mode floor
fprintf('  tan curve crosses 1/N at            %6.1f MHz\n', fx/1e6);
fprintf('  tan curve crosses the c.m. floor at %6.2f GHz\n', fy/1e9);
fprintf('  twisting is lost (p = lambda/2) at  %6.2f GHz; tan infinite (p = lambda) at %6.2f GHz\n', c0/(2*p)/1e9, c0/p/1e9);

% ----- figure -------------------------------------------------------------
f  = logspace(6, log10(1.4e10), 400);
db = 20*log10(abs(tan(pi*p./(2*c0./f))));
figure; semilogx(f, db, 'k-', 'linewidth', 1.5); hold on; grid on;
semilogx(f, 0*f, 'k:');
semilogx(f, 20*log10(1/N)+0*f, 'k--');
semilogx(f, 20*log10(eps_u*h/s)+0*f, 'color', [.5 .5 .5], 'linewidth', 1.5);
axis([1e6 1.4e10 -90 30]);
xlabel('$f$ [Hz]', 'Interpreter', 'latex');
ylabel('differential pick-up relative to the untwisted pair [dB]', ...
       'Interpreter', 'latex');
legend({'twisted pair, even number of half twists', 'untwisted pair', ...
        'one uncanceled half twist, $1/N$', 'common mode, 1 \% unbalance'}, ...
       'Interpreter', 'latex', 'Location', 'northwest');
set(gca, 'TickLabelInterpreter', 'latex');
