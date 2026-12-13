% EXERCISES_APERTURES_AND_MEASUREMENTS
%
%   Reproduces every number quoted in the two worked exercises of the
%   shielding chapter that deal, respectively, with the apertures of a real
%   enclosure (Exercise "sh_cassa_aperture") and with the two shielding-
%   effectiveness tests performed on one and the same panel (Exercise
%   "sh_due_misure").
%
%   Nothing is plotted: the script only prints the quantities that appear in
%   the text, so that they can be checked one by one. It runs under Octave
%   and under Matlab.
%
%   The formulas used are the ones of the chapter:
%
%       delta_s = 1/sqrt(pi*f*mu*gamma)            penetration depth
%       eta_S   = (1+j)*sqrt(omega*mu/(2*gamma))   intrinsic impedance
%       m_S     = (1+j)/delta_s                    propagation constant
%       R_dB    = 20*log10|(eta_S+Z_W)^2/(4*eta_S*Z_W)|
%       A_dB    = 8.686*d/delta_s
%       B_dB    = 20*log10|1-((eta_S-Z_W)/(eta_S+Z_W))^2*exp(-2*m_S*d)|
%       SE_slot = 20*log10(lambda/(2*l)) + 27.3*d/l
%       SE_hole = 20*log10(n^(-1/2)*lambda/(2*pi*a)) + 32*d/(2*a)
%       f_c     = c0/(2*g),  alpha_10 = pi/g,  SE_wg = 27.3*ell/g
%
%   Z_W is eta_0 for a plane wave and Z_WH = j*omega*mu0*r for a magnetic
%   source in the near field.

clear; close all;

mu0   = 4e-7*pi;
eps0  = 8.8541878128e-12;
c0    = 1/sqrt(mu0*eps0);
eta0  = sqrt(mu0/eps0);

gam   = 2.8e7;          % aluminum, Table of the physical properties
mu    = mu0;

dep   = @(f)     1./sqrt(pi*f*mu*gam);
etaS  = @(f)     (1+1i)*sqrt(2*pi*f*mu./(2*gam));
mS    = @(f)     (1+1i)./dep(f);
RdB   = @(Z,f)   20*log10(abs((etaS(f)+Z).^2./(4*etaS(f).*Z)));
AdB   = @(f,d)   8.685889638*d./dep(f);
BdB   = @(Z,f,d) 20*log10(abs(1-((etaS(f)-Z)./(etaS(f)+Z)).^2.*exp(-2*mS(f)*d)));
SEslot= @(l,d,lam) 20*log10(lam./(2*l)) + 27.3*d./l;

fprintf('\n=============== ENCLOSURE WITH APERTURES ===============\n');
d = 1.0e-3;  f0 = 100e6;  lam0 = c0/f0;
fprintf('wall: aluminum d = %.1f mm, f0 = %.0f MHz, lambda = %.3f m\n', d*1e3, f0/1e6, lam0);
fprintf('  delta_s  = %.3f um,  d/delta_s = %.1f\n', dep(f0)*1e6, d/dep(f0));
fprintf('  A_dB = %.1f dB   R_dB = %.2f dB (approx %.2f)   B_dB = %.3g dB\n', ...
        AdB(f0,d), RdB(eta0,f0), 31.50-10*log10(mu*f0/gam), BdB(eta0,f0,d));
fprintf('  SE_wall = %.1f dB\n', RdB(eta0,f0)+AdB(f0,d)+BdB(eta0,f0,d));

l1 = 0.100; l2 = 0.300;
S1 = SEslot(l1,d,lam0);  S2 = SEslot(l2,d,lam0);
fprintf('  ventilation slot l = %.0f mm : %.2f + %.3f = %.2f dB\n', l1*1e3, 20*log10(lam0/(2*l1)), 27.3*d/l1, S1);
fprintf('  lid seam         l = %.0f mm : %.2f + %.3f = %.2f dB\n', l2*1e3, 20*log10(lam0/(2*l2)), 27.3*d/l2, S2);
fprintf('  both, powers added     : %.2f dB\n', -10*log10(10^(-S1/10)+10^(-S2/10)));
fprintf('  both, amplitudes added : %.2f dB\n', -20*log10(10^(-S1/20)+10^(-S2/20)));

fmax = 1e9;  lmin = c0/fmax;  g = 4e-3;  ell = 15e-3;  ncell = 46;
fprintf('honeycomb: g = %.0f mm, f_c = %.2f GHz, f/f_c = %.4f\n', g*1e3, c0/(2*g)/1e9, fmax/(c0/(2*g)));
fprintf('  alpha_10 = pi/g = %.1f 1/m (exact %.1f 1/m)\n', pi/g, ...
        2*pi*fmax/c0*sqrt((c0/(2*g)/fmax)^2-1));
fprintf('  %d cells within a third of a wavelength: in phase 20log10(n) = %.1f dB (powers: %.1f dB)\n', ...
        ncell, 20*log10(ncell), 10*log10(ncell));
fprintf('  depth for 60 dB of panel: %.1f mm (powers: %.1f mm); ell = %.0f mm: %.1f dB per cell, %.1f dB panel\n', ...
        (60+20*log10(ncell))*g/27.3*1e3, (60+10*log10(ncell))*g/27.3*1e3, ell*1e3, 27.3*ell/g, 27.3*ell/g-20*log10(ncell));
a = 2e-3;  n = 80;
fprintf('perforated plate: n = %d holes of a = %.0f mm, same open area\n', n, a*1e3);
fprintf('  one hole %.2f + %.2f dB; in phase -20log10(n) = %.2f dB -> %.2f dB (powers: %.2f dB)\n', ...
        20*log10(lmin/(2*pi*a)), 32*d/(2*a), 20*log10(n), 20*log10(lmin/(2*pi*a))+32*d/(2*a)-20*log10(n), ...
        20*log10(n^-0.5*lmin/(2*pi*a))+32*d/(2*a));

lp = lmin/20;
fprintf('seam broken by fasteners at 1 GHz (lambda = %.0f mm)\n', lmin*1e3);
fprintf('  l'' <= lambda/20 = %.1f mm -> %.2f + %.2f = %.2f dB, %d intervals\n', ...
        lp*1e3, 20*log10(lmin/(2*lp)), 27.3*d/lp, SEslot(lp,d,lmin), round(0.300/lp));
fprintf('  first resonance of a %.0f mm segment: %.2f GHz (unbroken seam: %.0f MHz)\n', ...
        lp*1e3, c0/(2*lp)/1e9, c0/(2*l2)/1e6);
lq = 3.59e-3;
fprintf('  for 40 dB one would need l'' = %.2f mm (check: %.2f dB)\n', lq*1e3, SEslot(lq,d,lmin));
for SEt = [20 40 60]
  fprintf('  design rule l_max for %d dB at 1 GHz: %.3f mm\n', SEt, c0/(2*fmax)*10^(-SEt/20)*1e3);
end

fprintf('\n=============== ONE PANEL, TWO TESTS ===============\n');
dp = 0.5e-3;  r = 0.05;
for f = [1e3 10e6]
  lam = c0/f;  Z = 1i*2*pi*f*mu0*r;
  fprintf('--- f = %g Hz : lambda = %.4g m, lambda/2pi = %.4g m, 2*lambda = %.4g m\n', f, lam, lam/(2*pi), 2*lam);
  fprintf('    delta_s = %.4g m, d/delta_s = %.3f, A_dB = %.3f dB\n', dep(f), dp/dep(f), AdB(f,dp));
  fprintf('    |eta_S| = %.4g ohm, |Z_WH| = %.4g ohm, ratio = %.1f, eta0/|Z_WH| = %.2f dB\n', ...
          abs(etaS(f)), abs(Z), abs(Z)/abs(etaS(f)), 20*log10(eta0/abs(Z)));
  fprintf('    plane wave : R = %.2f (approx %.2f), B = %.3f -> SE   = %.2f dB\n', ...
          RdB(eta0,f), 31.50-10*log10(mu*f/gam), BdB(eta0,f,dp), RdB(eta0,f)+AdB(f,dp)+BdB(eta0,f,dp));
  fprintf('    two loops  : R_H = %.2f (approx %.2f), B_H = %.3f -> SE_H = %.2f dB\n', ...
          RdB(Z,f), -122+10*log10(gam*f*r^2/mu), BdB(Z,f,dp), RdB(Z,f)+AdB(f,dp)+BdB(Z,f,dp));
  fprintf('    gap = %.2f dB;  A_dB is %.0f%% of SE and %.0f%% of SE_H\n', ...
          RdB(eta0,f)+BdB(eta0,f,dp)-RdB(Z,f)-BdB(Z,f,dp), ...
          100*AdB(f,dp)/(RdB(eta0,f)+AdB(f,dp)+BdB(eta0,f,dp)), ...
          100*AdB(f,dp)/(RdB(Z,f)+AdB(f,dp)+BdB(Z,f,dp)));
end
fprintf('d = delta_s at f = %.4g kHz\n', 1/(pi*mu*gam*dp^2)/1e3);
fprintf('2*lambda < 3 m requires f > %.4g MHz; there A_dB = %.0f dB\n', 2*c0/3/1e6, AdB(200e6,dp));
