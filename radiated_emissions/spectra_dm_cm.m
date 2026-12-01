% spectra_dm_cm.m
% Spectra of the radiated emission of a trapezoidal current, in differential
% and in common mode.
%
% A train of trapezoidal pulses of peak value A0, repetition rate f0, duty
% cycle D and rise time tr has harmonics of amplitude
%
%   c_n = 2*A0*D*|sinc(n*pi*D)|*|sinc(n*pi*f0*tr)|
%
% and of r.m.s. value c_n/sqrt(2), which is what a receiver indicates and what
% the limits refer to. Multiplied by the two transfer functions of the chapter,
%
%   differential mode  E/I = 120*pi^2*d*ell/(r*lambda^2)
%   common mode        E/I = 120*pi*ell/(r*lambda)       (I in each conductor)
%
% they give the two spectra of the figures of the section "Spectra of Radiated
% Emissions Due to Differential-Mode and Common-Mode Currents": 20 mA peak in
% a loop of 1 m by 1 mm, and 20 uA peak of common mode on the same length.
% The envelope is the one of Chapter 4: flat up to 1/(pi*tau), -20 dB/decade
% up to 1/(pi*tr), -40 dB/decade above.
%
% Written for MATLAB; it also runs under GNU Octave. The figures use the LaTeX
% interpreter.

clear; close all;

c0  = 299792458;
f0  = 10e6;  D = 0.5;  tr = 1e-9;        % repetition rate, duty cycle, rise time
ell = 1.0;   d = 1e-3; r = 3.0;          % length, spacing, distance
Idm = 20e-3; Icm = 20e-6;                % peak values of the two currents [A]

snc  = @(x) (x == 0) + (x ~= 0).*sin(x + (x == 0))./(x + (x == 0));
dBuV = @(x) 20*log10(x/1e-6);

n   = 1:2:99;  f = n*f0;                 % 50 % duty: only odd harmonics
cn  = 2*D*abs(snc(n*pi*D)).*abs(snc(n*pi*f0*tr))/sqrt(2);   % r.m.s. per ampere of peak

% envelope of the r.m.s. values per ampere of peak
fe  = logspace(log10(8e6), 9, 300);
f1  = 1/(pi*D/f0);  f2 = 1/(pi*tr);
env = 2*D*min(1, f1./fe).*min(1, f2./fe)/sqrt(2);

Hdm = @(f) 120*pi^2*d*ell*f.^2/(r*c0^2);
Hcm = @(f) 120*pi*ell*f/(r*c0);
lim_f = [30e6 230e6 230e6 1e9];  lim_E = [40 40 47 47];   % CISPR 32 class B at 3 m

fprintf('corners of the envelope: %.2f MHz and %.0f MHz\n', f1/1e6, f2/1e6);
fprintf('differential mode, %g mA peak: %.2f dBuV/m at %g MHz, %.2f at %g MHz, plateau %.2f dBuV/m\n', ...
        Idm*1e3, dBuV(Idm*cn(1)*Hdm(f(1))), f(1)/1e6, dBuV(Idm*cn(6)*Hdm(f(6))), f(6)/1e6, ...
        dBuV(Idm*env(end)*Hdm(fe(end))));
fprintf('common mode, %g uA peak:        %.2f dBuV/m at %g MHz, %.2f at %g MHz, plateau %.2f dBuV/m\n', ...
        Icm*1e6, dBuV(Icm*cn(1)*Hcm(f(1))), f(1)/1e6, dBuV(Icm*cn(6)*Hcm(f(6))), f(6)/1e6, ...
        dBuV(Icm*sqrt(2)*D*Hcm(f1)));
[m1, k1] = max(dBuV(Idm*cn.*Hdm(f)) - (40 + 7*(f > 230e6)));
[m2, k2] = max(dBuV(Icm*cn.*Hcm(f)) - (40 + 7*(f > 230e6)));
fprintf('closest to the limit: differential mode %+.1f dB at %g MHz, common mode %+.1f dB at %g MHz\n', ...
        m1, f(k1)/1e6, m2, f(k2)/1e6);
fprintf('ratio of the two transfer functions at 100 MHz: lambda/(pi*d) = %.0f\n', Hcm(1e8)/Hdm(1e8));

names = {'differential mode', 'common mode'};
for q = 1:2
  if q == 1, E = Idm*cn.*Hdm(f);  Ee = Idm*env.*Hdm(fe);
  else,      E = Icm*cn.*Hcm(f);  Ee = Icm*env.*Hcm(fe); end
  figure;
  semilogx(f, dBuV(E), 'k.', lim_f, lim_E, 'k:', fe, dBuV(Ee), 'k--', 'LineWidth', 1.0);
  grid on; axis([8e6 1.1e9 -10 90]);
  xlabel('$f$ [Hz]', 'Interpreter', 'latex');
  ylabel('$E$ [dB$\mu$V/m] at $3$ m', 'Interpreter', 'latex');
  legend({'harmonics', 'CISPR class B', 'envelope'}, 'Interpreter', 'latex', 'Location', 'northwest');
  title(names{q}, 'Interpreter', 'latex');
  set(gca, 'TickLabelInterpreter', 'latex');
  % ---- coordinates for the pgfplots figures of the text
  fprintf('\n%s, harmonics:\n', names{q}); fprintf('(%.5g,%.3f) ', [f; dBuV(E)]); fprintf('\n');
  fprintf('%s, envelope:\n', names{q});  fprintf('(%.5g,%.3f) ', [fe; dBuV(Ee)]); fprintf('\n');
end
