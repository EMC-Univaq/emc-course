% crosstalk_wires_over_plane.m
% Inductive and capacitive crosstalk between two wires over a ground plane:
% the numbers and the two figures of the first worked exercise of the
% chapter on crosstalk.
%
% THE CASE.  Two AWG 22 wires (radius rw = 0.32 mm) run parallel for
% L = 2 m inside a cabinet, h = 20 mm above its metal floor, which is the
% reference conductor, with a horizontal separation s = 20 mm.  The
% insulation is thin, so the medium is taken as air and the line is
% homogeneous: L*C = mu0*eps0*I2.  The generator circuit is driven by an
% ideal source (RS = 0) closed on RL; the receiver is closed on RNE and RFE.
% Everywhere below RL = RNE = RFE = R, and R is the parameter of the study.
%
% THE MODEL.  The per-unit-length inductances follow from the images of the
% two wires in the plane (wide-separation approximation, valid for
% rw << h and rw << s):
%
%     lG = (mu0/2/pi)*log(2*hG/rw)                 self, generator
%     lR = (mu0/2/pi)*log(2*hR/rw)                 self, receiver
%     lm = (mu0/4/pi)*log( (s^2+(hG+hR)^2)/(s^2+(hG-hR)^2) )   mutual,
%        which for hG = hR becomes (mu0/4/pi)*log(1 + 4*hG*hR/s^2)
%
% and C is obtained from L with C = L^(-1)/v^2, eq. (C from L) of the
% chapter.  The near- and far-end voltages are computed twice:
%
%   (i)  with the low-frequency model of the electrically short, weakly
%        coupled line, VNE = j*w*(MNE_IND+MNE_CAP)*VS and
%        VFE = j*w*(MFE_IND+MFE_CAP)*VS, with the four coefficients of
%        eq. (M_NE_FE);
%   (ii) with the exact closed form of the lossless line in a homogeneous
%        medium, which is used only to locate the frequency at which the
%        low-frequency model stops being usable.
%
% The script prints every number quoted in the exercise and redraws the two
% figures (crosstalk against frequency at R = 50 ohm, and the two
% contributions against the termination resistance at 1 MHz).
%
% Requires exact_xt.m and dump_addplot.m.
% Runs under Octave and Matlab.

clear; close all;

mu0  = 4*pi*1e-7;
eps0 = 8.8541878128e-12;
c0   = 1/sqrt(mu0*eps0);

% ---------------------------------------------------------------- geometry
rw  = 0.32e-3;          % wire radius, AWG 22 [m]
hG  = 20e-3;            % height of the generator wire [m]
hR  = 20e-3;            % height of the receiver wire [m]
s   = 20e-3;            % horizontal separation [m]
Lc  = 2.0;              % length of the line [m]

lG = mu0/(2*pi)*log(2*hG/rw);
lR = mu0/(2*pi)*log(2*hR/rw);
lm = mu0/(4*pi)*log((s^2+(hG+hR)^2)/(s^2+(hG-hR)^2));   % = log(1+4*hG*hR/s^2)
                                                        %   when hG = hR

Lm = [lG lm; lm lR];
Cm = (mu0*eps0)*inv(Lm);
cGt = Cm(1,1);          % cG + cm
cRt = Cm(2,2);          % cR + cm
cm  = -Cm(1,2);
cG  = cGt - cm;
cR  = cRt - cm;

k   = lm/sqrt(lG*lR);
ZCG = sqrt(lG/cGt);
ZCR = sqrt(lR/cRt);

fprintf('--- per-unit-length parameters ------------------------------\n');
fprintf('lG = lR = %.4f uH/m   lm = %.4f uH/m\n', lG*1e6, lm*1e6);
fprintf('cG+cm   = %.3f pF/m   cm = %.4f pF/m   cG = %.3f pF/m\n', ...
       cGt*1e12, cm*1e12, cG*1e12);
fprintf('k = %.4f   (1-k^2) = %.4f   sqrt(1-k^2) = %.4f\n', k, 1-k^2, sqrt(1-k^2));
fprintf('ZCG = ZCR = %.1f ohm   (check v*lG*sqrt(1-k^2) = %.1f ohm)\n', ...
       ZCG, c0*lG*sqrt(1-k^2));
fprintf('lm/cm = %.4e ohm^2   ZCG*ZCR = %.4e ohm^2   Rstar = %.1f ohm\n', ...
       lm/cm, ZCG*ZCR, sqrt(lm/cm));
fprintf('total mutual inductance lm*L = %.3f nH, mutual capacitance cm*L = %.3f pF\n', ...
       lm*Lc*1e9, cm*Lc*1e12);

% ------------------------------------- coupling coefficients, RL=RNE=RFE=R
MNE_IND = @(R) 0.5*lm*Lc./R;
MNE_CAP = @(R) 0.5*R*cm*Lc;
MFE_IND = @(R) -0.5*lm*Lc./R;
MFE_CAP = @(R) 0.5*R*cm*Lc;

Rstar = sqrt(lm/cm);
Rlist = [50 Rstar 1000];
fprintf('\n--- coupling coefficients (RS=0, RL=RNE=RFE=R) --------------\n');
for R = Rlist
  mi = MNE_IND(R); mc = MNE_CAP(R);
  fprintf('R = %7.1f ohm : MNE_IND = %8.4f ns  MNE_CAP = %8.4f ns  ', ...
         R, mi*1e9, mc*1e9);
  fprintf('MNE = %8.4f ns  MFE = %+9.4f ns  IND/CAP = %8.4f  (ZC/R)^2 = %8.4f\n', ...
         (mi+mc)*1e9, (-mi+mc)*1e9, mi/mc, (ZCG/R)^2);
end
f0ex = 1e6;
fprintf('\nat f = %.0f MHz, VS = 1 V:\n', f0ex/1e6);
for R = Rlist
  mi = MNE_IND(R); mc = MNE_CAP(R);
  fprintf('R = %7.1f ohm : |VNE| = %8.3f mV (%+6.1f dB)  |VFE| = %8.3f mV (%+6.1f dB)\n', ...
    R, 2*pi*f0ex*(mi+mc)*1e3, 20*log10(2*pi*f0ex*abs(mi+mc)), ...
       2*pi*f0ex*abs(-mi+mc)*1e3, 20*log10(max(2*pi*f0ex*abs(-mi+mc),1e-30)));
end

% --------------------------------------------- limits of validity, R=50ohm
R   = 50;
TD  = Lc/c0;
fsh = c0/(10*Lc);
tauG = lG*Lc/(0+R) + cGt*Lc*0*R/(0+R);         % RS = 0
tauR = lR*Lc/(2*R) + cRt*Lc*R*R/(2*R);
fprintf('\n--- limits of validity (R = 50 ohm) ------------------------\n');
fprintf('TD = %.2f ns   L = lambda/10 at f = %.2f MHz\n', TD*1e9, fsh/1e6);
fprintf('tauG = %.2f ns -> 1/(2*pi*tauG) = %.3f MHz\n', tauG*1e9, 1/(2*pi*tauG)/1e6);
fprintf('tauR = %.2f ns -> 1/(2*pi*tauR) = %.3f MHz\n', tauR*1e9, 1/(2*pi*tauR)/1e6);

% ---- common-impedance contribution: ESTIMATE for a solid metal floor.
% The return current spreads in the plane; taking it as uniform over an
% effective width we = 6*h in a t = 1 mm aluminium sheet gives an upper
% bound on R0 of the order of
rho_al = 2.65e-8; t_pl = 1e-3; we = 6*hG;
R0 = rho_al*Lc/(we*t_pl);
MNE_CI = 0.5*R0/R;
fci = MNE_CI/(2*pi*(MNE_IND(R)+MNE_CAP(R)));
fprintf('R0 (estimate) = %.3f mohm -> MNE_CI = %.3e, equal to the field\n', R0*1e3, MNE_CI);
fprintf('   coupling at f = %.0f Hz\n', fci);

% ----------------------------------------------- figure (a): vs frequency
f = logspace(4, log10(3e7), 121);
w = 2*pi*f;
R = 50;
HIND = w*MNE_IND(R);
HCAP = w*MNE_CAP(R);
HNE  = w*(MNE_IND(R)+MNE_CAP(R));
HFE  = w*abs(MFE_IND(R)+MFE_CAP(R));
[VNEx, VFEx] = exact_xt(f, lG, lR, lm, cGt, cRt, cm, Lc, 0, R, R, R, mu0, eps0);

fprintf('\n--- exact vs low-frequency model, R = 50 ohm ---------------\n');
for ff = [1e5 1e6 4.1e6 1e7 1.5e7]
  [vn, vf] = exact_xt(ff, lG, lR, lm, cGt, cRt, cm, Lc, 0, R, R, R, mu0, eps0);
  hm = 2*pi*ff*(MNE_IND(R)+MNE_CAP(R));
  fprintf('f = %8.3f MHz : |VNE| exact %8.3f mV, model %8.3f mV, error %+6.2f dB\n', ...
         ff/1e6, abs(vn)*1e3, hm*1e3, 20*log10(hm/abs(vn)));
end

% ---------------------------------------------- figure (b): vs resistance
Rv = sort([logspace(1, 4, 145) Rstar*[0.998 1 1.002]]);
f1 = 1e6; w1 = 2*pi*f1;
GIND = w1*MNE_IND(Rv);
GCAP = w1*MNE_CAP(Rv);
GNE  = w1*(MNE_IND(Rv)+MNE_CAP(Rv));
GFE  = w1*abs(MFE_IND(Rv)+MFE_CAP(Rv));

% ------------------------------------------------------ pgfplots listings
fe = [f(1) f(end)];
dump_addplot('(a) IND  dB   straight', fe, 20*log10(2*pi*fe*MNE_IND(R)), 2);
dump_addplot('(a) CAP  dB   straight', fe, 20*log10(2*pi*fe*MNE_CAP(R)), 2);
dump_addplot('(a) NEXT dB   straight', fe, 20*log10(2*pi*fe*(MNE_IND(R)+MNE_CAP(R))), 2);
dump_addplot('(a) FEXT dB   straight', fe, 20*log10(2*pi*fe*abs(MFE_IND(R)+MFE_CAP(R))), 2);
fx = logspace(4, log10(3e7), 71);
[vnx, vfx] = exact_xt(fx, lG, lR, lm, cGt, cRt, cm, Lc, 0, R, R, R, mu0, eps0);
dump_addplot('(a) NEXT exact dB', fx, 20*log10(abs(vnx)), 2);
dump_addplot('(a) FEXT exact dB', fx, 20*log10(abs(vfx)), 2);
Rve = [Rv(1) Rv(end)];
dump_addplot('(b) IND  dB   straight', Rve, 20*log10(2*pi*f1*MNE_IND(Rve)), 2);
dump_addplot('(b) CAP  dB   straight', Rve, 20*log10(2*pi*f1*MNE_CAP(Rve)), 2);
dump_addplot('(b) NEXT dB', Rv, 20*log10(GNE), 2);
dump_addplot('(b) FEXT dB', Rv, 20*log10(max(GFE,1e-6)), 2);

fprintf('\n--- exact curve, selected points ---------------------------\n');
for ff = [1e4 1e5 1e6 2e6 4e6 6e6 1e7 2e7 3e7 3.75e7 5e7 7.5e7 1e8]
  [vn, vf] = exact_xt(ff, lG, lR, lm, cGt, cRt, cm, Lc, 0, R, R, R, mu0, eps0);
  fprintf('f = %9.3f MHz : NEXT %8.2f dB   FEXT %8.2f dB   model %8.2f dB\n', ...
    ff/1e6, 20*log10(abs(vn)), 20*log10(abs(vf)), ...
    20*log10(2*pi*ff*(MNE_IND(R)+MNE_CAP(R))));
end
fprintf('\n--- minimum of NEXT over R at 1 MHz ------------------------\n');
[mn, im] = min(GNE);
fprintf('min |VNE/VS| = %.2f dB at R = %.1f ohm (Rstar = %.1f ohm)\n', ...
       20*log10(mn), Rv(im), Rstar);
fprintf('\n--- the ribbon cable of the numerical example, for comparison ---\n');
MNE_rib = 1.20e-8; MCI_rib = 9.21e-3;
fprintf('MNE = %.2e s, MNE_CI = %.2e: equal at f = %.0f kHz\n', ...
       MNE_rib, MCI_rib, MCI_rib/(2*pi*MNE_rib)/1e3);
fprintf('NEXT at 50 ohm %.2f dB, at Rstar %.2f dB, at 1 kohm %.2f dB\n', ...
  20*log10(2*pi*f1*(MNE_IND(50)+MNE_CAP(50))), ...
  20*log10(2*pi*f1*(MNE_IND(Rstar)+MNE_CAP(Rstar))), ...
  20*log10(2*pi*f1*(MNE_IND(1000)+MNE_CAP(1000))));

% ------------------------------------------------------------- the figures
figure(1);
subplot(2,1,1);
loglog(f, HIND, 'k:', f, HCAP, 'k-.', f, HNE, 'k-', f, HFE, 'k--', ...
       f, abs(VNEx), 'k-');
xlabel('$f$ [Hz]', 'Interpreter', 'latex');
ylabel('$|V/V_S|$', 'Interpreter', 'latex'); grid on;
legend({'inductive','capacitive','NEXT','FEXT','NEXT exact'}, ...
       'Interpreter', 'latex', 'Location', 'northwest');
title('two wires over a plane, $L = 2$ m, $R = 50\ \Omega$', 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
subplot(2,1,2);
loglog(Rv, GIND, 'k:', Rv, GCAP, 'k-.', Rv, GNE, 'k-', Rv, max(GFE,1e-6), 'k--');
xlabel('$R$ [$\Omega$]', 'Interpreter', 'latex');
ylabel('$|V/V_S|$ at $1$ MHz', 'Interpreter', 'latex'); grid on;
legend({'inductive','capacitive','NEXT','$|$FEXT$|$'}, ...
       'Interpreter', 'latex', 'Location', 'northwest');
set(gca, 'TickLabelInterpreter', 'latex');
