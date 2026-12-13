% chain_to_field.m
% From the reading of an EMI receiver to the verdict on a radiated-emission
% measurement.
%
% A biconical antenna, a preamplifier mounted at the antenna, 30 m of cable and
% an EMI receiver.  The field that produced a reading V_AS is
%
%   E = V_AS + F_a + L_c - G_p     [dBuV/m]
%
% every attenuation between the field and the display being added back and only
% the gain of the preamplifier being subtracted.  The script interpolates the
% antenna factor of the calibration certificate, converts the readings of the
% prescan, compares them with the CISPR 32 class B limit at 10 m, computes the
% field equivalent to the noise floor of the chain with and without the
% preamplifier (Friis noise formula for a cascade) and composes the uncertainty
% budget.  It prints the numbers quoted in the exercise and redraws the figure.
%
% Runs under Octave and Matlab.

clear; close all;

% ---------------- data
fc   = [30 50 80 100 150 200 250 300];          % certificate [MHz]
AFc  = [17.5 12.0 8.8 7.9 9.4 11.5 13.2 14.6];  % antenna factor [dB(1/m)]
L100 = 1.65;                 % cable loss at 100 MHz [dB], 30 m of RG-214
Gp   = 25.5;                 % preamplifier gain [dB]
NFp  = 6.0;                  % preamplifier noise figure [dB]
Vrx  = 8.0;                  % displayed noise floor of the receiver [dBuV]
B    = 120e3;                % resolution bandwidth [Hz]
kTB  = -173.975 + 10*log10(B);          % thermal noise power [dBm]
dBm2dBuV = 20*log10(sqrt(50e-3)/1e-6);  % = 106.99 dB, on 50 ohm

fh = [32 48 64 80 96 112 128 160 192 224 256 288];           % harmonics [MHz]
Vh = [34.5 38.0 41.4 38.6 36.0 34.2 33.0 31.5 30.8 29.0 30.5 29.5];  % QP [dBuV]
Vpk64 = 46.2;                % peak reading at 64 MHz [dBuV]

% antenna factor: linear in dB against log10(f), as CISPR 16-1-4 prescribes
AF   = @(f) interp1(log10(fc), AFc, log10(f), 'linear');
Lc   = @(f) L100*sqrt(f/100);
lim  = @(f) 30*(f < 230) + 37*(f >= 230);       % CISPR 32 class B at 10 m
E    = @(f,V) V + AF(f) + Lc(f) - Gp;

% ---------------- (a) the critical harmonic
f0 = 64;
fprintf('--- (a) conversion at %g MHz\n', f0);
fprintf('antenna factor interpolated: %.2f dB(1/m); cable loss %.2f dB\n', ...
        AF(f0), Lc(f0));
fprintf('quasi-peak: E = %.1f + %.2f + %.2f - %.1f = %.2f dBuV/m\n', ...
        Vh(fh==f0), AF(f0), Lc(f0), Gp, E(f0,Vh(fh==f0)));
fprintf('wrong sign on the cable: %.2f dBuV/m (%.2f dB low)\n', ...
        Vh(fh==f0)+AF(f0)-Lc(f0)-Gp, 2*Lc(f0));
fprintf('preamplifier forgotten : %.2f dBuV/m\n', Vh(fh==f0)+AF(f0)+Lc(f0));
fprintf('peak reading           : E = %.2f dBuV/m, %.2f dB above the limit\n', ...
        E(f0,Vpk64), E(f0,Vpk64)-lim(f0));

% ---------------- (b) the whole prescan
fprintf('\n--- (b) the prescan\n');
fprintf('  f[MHz]  V[dBuV]  AF[dB]  Lc[dB]  E[dBuV/m]  limit  margin[dB]\n');
Eh = E(fh,Vh);
for k = 1:numel(fh)
  fprintf('%8.0f %8.1f %7.2f %7.2f %10.2f %6.0f %10.2f\n', ...
          fh(k), Vh(k), AF(fh(k)), Lc(fh(k)), Eh(k), lim(fh(k)), lim(fh(k))-Eh(k));
end
[mm, km] = min(lim(fh)-Eh);
fprintf('worst margin %.2f dB at %g MHz\n', mm, fh(km));

% ---------------- (d) noise floor of the chain
fprintf('\n--- (d) noise floor\n');
fprintf('kTB = %.2f dBm = %.2f dBuV; receiver noise figure %.2f dB\n', ...
        kTB, kTB+dBm2dBuV, Vrx-(kTB+dBm2dBuV));
Frx = 10^((Vrx-(kTB+dBm2dBuV))/10);
f   = logspace(log10(30), log10(300), 120);
En0 = Vrx + AF(f) + Lc(f);                       % without preamplifier
G1  = 10^(Gp/10);  F1 = 10^(NFp/10);
G2  = 10.^(-Lc(f)/10);  F2 = 1./G2;
Ftot = F1 + (F2-1)/G1 + (Frx-1)./(G1*G2);        % Friis noise formula
En1 = kTB + 10*log10(Ftot) + dBm2dBuV + AF(f);   % with preamplifier
for f1 = [30 64]
  k = find(abs(f-f1) == min(abs(f-f1)), 1);
  fprintf('f = %5.1f MHz: no preamp %.2f dBuV/m (%.2f dB below the limit), ', ...
          f(k), En0(k), lim(f1)-En0(k));
  fprintf('with preamp %.2f dBuV/m (%.2f dB below), NF_sys = %.2f dB, gain %.2f dB\n', ...
          En1(k), lim(f1)-En1(k), 10*log10(Ftot(k)), En0(k)-En1(k));
end

% ---------------- (e) uncertainty budget
fprintf('\n--- (e) uncertainty budget\n');
%        half-width   distribution: 'r' rectangular, 't' triangular, 'u' U-shaped, 'k' k=2
bud = {'receiver sine-wave voltage accuracy', 1.5, 'r'
       'receiver pulse amplitude response',   1.5, 'r'
       'receiver noise-floor proximity',      0.1, 'r'
       'antenna factor calibration',          1.0, 'k'
       'antenna factor interpolation',        0.3, 'r'
       'antenna factor height deviation',     0.5, 'r'
       'antenna balance',                     0.5, 'r'
       'cable attenuation',                   0.3, 'r'
       'preamplifier gain',                   0.5, 'r'
       'mismatch, antenna to receiver',       0.6, 'u'
       'site imperfections',                  4.0, 't'
       'antenna directivity difference',      2.0, 'r'
       'measurement distance',                0.3, 'r'
       'set-up reproducibility',              0.9, 'r'};
var = 0;
for k = 1:size(bud,1)
  a = bud{k,2};
  switch bud{k,3}
    case 'r', u = a/sqrt(3);
    case 't', u = a/sqrt(6);
    case 'u', u = a/sqrt(2);
    case 'k', u = a/2;
  end
  var = var + u^2;
  fprintf('%-36s +-%.1f  %s  u = %.3f\n', bud{k,1}, a, bud{k,3}, u);
end
fprintf('u_c = %.2f dB, U = %.2f dB at k = 2 (U_cispr = 6.3 dB)\n', ...
        sqrt(var), 2*sqrt(var));

% ---------------- coordinates for the pgfplots figure
s = 1:3:120;
fprintf('\nnoise floor without preamplifier:\n');
fprintf('(%.4g,%.2f) ', [f(s); En0(s)]); fprintf('\n');
fprintf('\nnoise floor with preamplifier:\n');
fprintf('(%.4g,%.2f) ', [f(s); En1(s)]); fprintf('\n');
fprintf('\nmeasured harmonics:\n');
fprintf('(%.0f,%.2f) ', [fh; Eh]); fprintf('\n');

% ---------------- figure
figure;
semilogx(fh, Eh, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4); hold on;
semilogx([30 230 230 300], [30 30 37 37], 'k-', 'LineWidth', 1.8);
semilogx([30 230 230 300], [24 24 31 31], 'k:');
semilogx(f, En0, 'k-', 'Color', [0.5 0.5 0.5]);
semilogx(f, En1, 'k--');
grid on; xlim([30 300]); ylim([-5 42]);
xlabel('$f\ [\mathrm{MHz}]$', 'Interpreter', 'latex');
ylabel('$E\ [\mathrm{dB}\mu\mathrm{V/m}]$ at 10 m', 'Interpreter', 'latex');
legend({'measured harmonics', 'CISPR 32 class B', 'limit $-6$ dB', ...
        'noise floor, no preamplifier', 'noise floor, with preamplifier'}, ...
       'Interpreter', 'latex', 'Location', 'southwest');
set(gca, 'TickLabelInterpreter', 'latex');
