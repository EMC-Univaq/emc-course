% broadband_antennas.m
% Numbers of the section on broadband antennas: the antenna factor from the
% effective aperture, the biconical antenna, the design of a log-periodic
% dipole array and the error made by ignoring the movement of its phase centre,
% the pyramidal horn, and the noise floor of a measurement above 1 GHz.
%
% Antenna factor of an antenna of gain G on a matched load ZL:
%   Fa = sqrt(eta0/(ZL*Ae)),  Ae = G*lambda^2/(4*pi)
%   Fa[dB(1/m)] = 20*log10(f[MHz]) - 29.8 - G[dBi]   for ZL = 50 ohm.
%
% Log-periodic dipole array (Carrel's design relations):
%   alpha = atan((1-tau)/(4*sigma)),  Bar = 1.1 + 7.7*(1-tau)^2*cot(alpha),
%   Bs = B*Bar,  N = 1 + log(Bs)/log(1/tau),
%   L = (lambda_max/4)*(1 - 1/Bs)*cot(alpha).
%
% Optimum pyramidal horn of aperture a1 x b1:
%   G = 0.51*4*pi*a1*b1/lambda^2,  HPBW_E = 54 deg*lambda/b1,
%   HPBW_H = 78 deg*lambda/a1.
%
% Runs under Octave and Matlab.

clear; close all;

c0   = 299792458;
eta0 = 4e-7*pi*c0;
ZL   = 50;
AF   = @(fMHz, GdBi) 20*log10(fMHz) + 20*log10(sqrt(4*pi*eta0/ZL)*1e6/c0) - GdBi;

fprintf('Fa = %.3f/sqrt(Ae), that is %.2f/(lambda*sqrt(G)); constant %.2f dB\n', ...
        sqrt(eta0/ZL), sqrt(4*pi*eta0/ZL), 20*log10(sqrt(4*pi*eta0/ZL)*1e6/c0));

% ---------------- biconical antenna
len = 1.35; dia = 0.50;                       % tip to tip, largest diameter [m]
th  = atan((dia/2)/(len/2));
fprintf('\nbiconical: half-angle %.1f deg, Z = 120*ln(cot(th/2)) = %.0f ohm\n', ...
        th*180/pi, 120*log(cot(th/2)));
fprintf('  length in wavelengths: %.3f at 30 MHz, %.2f at 300 MHz\n', len*30e6/c0, len*300e6/c0);

% ---------------- log-periodic dipole array, 200 MHz - 1 GHz
tau = 0.85; sig = 0.10; fmin = 200e6; fmax = 1000e6; G = 7;
al  = atan((1 - tau)/(4*sig));
Bar = 1.1 + 7.7*(1 - tau)^2*cot(al);
Bs  = (fmax/fmin)*Bar;
N   = 1 + log(Bs)/log(1/tau);
L   = (c0/fmin/4)*(1 - 1/Bs)*cot(al);
fprintf('\nlog-periodic: alpha = %.1f deg, Bar = %.2f, Bs = %.2f, N = %.1f -> %d elements\n', ...
        al*180/pi, Bar, Bs, N, ceil(N));
fprintf('  boom %.2f m, longest element %.2f m, shortest %.3f m (half-wave at %.0f MHz)\n', ...
        L, c0/fmin/2, c0/fmin/2*tau^(ceil(N)-1), fmin/tau^(ceil(N)-1)/1e6);
R   = @(f) (c0./f/4)*cot(al);                 % half-wave element from the apex
dR  = R(fmin) - R(fmax);
fprintf('  active region: %.2f m from the apex at 200 MHz, %.2f m at 1 GHz (%.2f m apart)\n', ...
        R(fmin), R(fmax), dR);
for d = [3 10]
  fprintf('  distance %2d m set to the middle of the array: error from %+.1f to %+.1f dB\n', ...
          d, 20*log10(d/(d + dR/2)), 20*log10(d/(d - dR/2)));
end
fprintf('  antenna factor with G = %d dBi: %.1f dB(1/m) at 200 MHz, %.1f at 1 GHz\n', ...
        G, AF(200, G), AF(1000, G));

% ---------------- pyramidal horn
a1 = 0.24; b1 = 0.16; f = 10e9; lam = c0/f;
Gh = 0.51*4*pi*a1*b1/lam^2;
bE = 54*lam/b1; bH = 78*lam/a1;
fprintf('\nhorn %.0f x %.0f cm at %.0f GHz: G = %.0f (%.1f dBi), beam %.1f deg (E) x %.1f deg (H)\n', ...
        a1*100, b1*100, f/1e9, Gh, 10*log10(Gh), bE, bH);
fprintf('  far field beyond 2D^2/lambda = %.1f m; beam %.2f m wide at 3 m\n', ...
        2*(a1^2 + b1^2)/lam, 2*3*tan(bE/2*pi/180));
fprintf('  antenna factor %.1f 1/m = %.1f dB(1/m), the same at every frequency\n', ...
        sqrt(eta0/(ZL*0.51*a1*b1)), 20*log10(sqrt(eta0/(ZL*0.51*a1*b1))));
fprintf('double-ridged horn: %.1f dB(1/m) at 1 GHz (6 dBi), %.1f at 6 GHz (10 dBi), %.1f at 18 GHz (13 dBi)\n', ...
        AF(1000, 6), AF(6000, 10), AF(18000, 13));

% ---------------- noise floor at 6 GHz
NF = 15; B = 1e6; Lc = 3; Fa = AF(6000, 10);
N0 = -174 + 10*log10(B) + NF + 107;           % dBuV on 50 ohm
fprintf('\nreceiver noise in 1 MHz, NF = %d dB: %.1f dBuV\n', NF, N0);
fprintf('  as a field at 6 GHz, cable %d dB, no preamplifier: %.1f dBuV/m\n', Lc, N0 + Fa + Lc);
F  = 10^(3/10) + (10^((NF + Lc)/10) - 1)/10^(30/10);     % preamplifier 30 dB, NF 3 dB, at the antenna
fprintf('  with the preamplifier: NF = %.1f dB, %.1f dBuV/m\n', ...
        10*log10(F), -174 + 10*log10(B) + 10*log10(F) + 107 + Fa);
