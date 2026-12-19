% smps_filter_design.m
%
% Design and verification of the power-line filter of the converter of the
% chapter, common mode and differential mode (Chapter on the conducted
% emissions of switching power supplies).
%
% The Y capacitors are fixed first, by the leakage current that the safety
% standard allows at line frequency; the script then reproduces the four
% candidate common-mode designs discussed in the text:
%
%   (a) one choke of 33 mH with an ideal parallel capacitance of 5 pF;
%   (b) the same choke with the realistic 20 pF, which self-resonates at
%       196 kHz and puts a ceiling of about 53 dB on the attenuation;
%   (c) two stages of 5.6 mH, the capacitance to earth being divided
%       between them, which is the passive solution;
%   (d) one small choke of 1 mH inside an active loop.
%
% It then dimensions the differential-mode section and verifies that both
% modes end below the average limit with the required margin. Levels are
% r.m.s. values, as a receiver reads them.
%
% Produces smps_IL_cm.png and smps_result.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

% ------------------------------------------------------------ converter data
f0  = 100e3;  D = 0.38;  tr = 50e-9;
Vsw = 400;    Ipk = 2;
Cp  = 30e-12;  Cb = 100e-6;  esr = 0.2;  esl = 20e-9;
margin = 6;

% ------------------------------------------------------------ filter data
Cy   = 4.7e-9;             % Y capacitor, line to earth [F]
Cy2  = 2.2e-9;             % Y capacitor of each section of the two-stage filter [F]
Cx   = 0.47e-6;            % X capacitor, line to line [F]
Ldm  = 0.33e-3;            % differential-mode inductance per conductor [H]
eslY = 10e-9;              % series inductance of the Y capacitors [H]
epcL = 15e-12;             % parallel capacitance of the Ldm winding [F]
eslX = 15e-9;              % series inductance of the X capacitor [H]

f = logspace(log10(150e3), log10(30e6), 400)';
w = 2*pi*f;

% ---------------------------------------------------- what has to be attenuated
Venv = envelope_trapezoid(f, Vsw, D, tr, f0);
Ienv = envelope_trapezoid(f, Ipk, D, tr, f0);
Vc   = 25*w*Cp.*Venv/sqrt(2);                    % r.m.s. values
Zb   = esr + 1j*w*esl + 1./(1j*w*Cb);
Vd   = 50*Ienv.*abs(Zb)./abs(Zb + 100)/sqrt(2);
lim  = cispr_classB(f, 'AV');                    % the limit that decides
Acm  = 20*log10(Vc/1e-6) - lim + margin;
Adm  = 20*log10(Vd/1e-6) - lim + margin;

% ------------------------------------------- leakage current of the Y capacitors
% IEC 60335-1, 16.2: test voltage 1.06 times the rated one, applied between
% the live parts and the grounded metal, so that all the capacitors to earth
% carry current together; 0.75 mA for a portable class I appliance, doubled
% when the appliance contains a radio interference filter.
Vt = 1.06*230;  Ilim = 1.5e-3;
fprintf('largest capacitance to earth for %.2f mA at %.0f V, 50 Hz: %.1f nF\n', ...
        Ilim*1e3, Vt, Ilim/(2*pi*50*Vt)*1e9);
for Ct = [2*Cy 4*Cy2]
    fprintf('C = %4.1f nF : %.2f mA; +20%% : %.2f mA; +20%% at 60 Hz : %.2f mA\n', ...
            Ct*1e9, 2*pi*50*Ct*Vt*1e3, 2*pi*50*1.2*Ct*Vt*1e3, 2*pi*60*1.2*Ct*Vt*1e3);
end

% ------------------------------------------ the choke, if there were no parasitics
ZC = 1/(2*pi*150e3*2*Cy);
ZL = (10^(Acm(1)/20) - 1)*ZC;
fprintf('at 150 kHz: required %.1f dB, |ZC| = %.0f ohm, |jwL+25| = %.3g ohm\n', ...
        Acm(1), ZC, ZL);
fprintf('choke without parasitics: %.1f mH\n', sqrt(ZL^2 - 25^2)/(2*pi*150e3)*1e3);
fprintf('ceiling 20log10(1 + 2Cy/Cpw): %.1f dB with 20 pF, %.1f dB with 5 pF\n', ...
        20*log10(1 + 2*Cy/20e-12), 20*log10(1 + 2*Cy/5e-12));

% ---------------------------------------------- the four common-mode candidates
ILa = IL_cm(f,  33e-3, Cy,   5e-12, 1, eslY);
ILb = IL_cm(f,  33e-3, Cy,  20e-12, 1, eslY);
ILc = IL_cm(f, 5.6e-3, Cy2, 10e-12, 2, eslY);
ILd = IL_cm(f,   1e-3, Cy,   8e-12, 1, eslY);

A0 = 100; fp = 300e3; td = 2e-9;           % active loop
T  = A0./(1 + 1j*f/fp).*exp(-1j*w*td);
dIL = 20*log10(abs(1 + T));
ILh = ILd + dIL;                           % hybrid filter

IL = {ILa, ILb, ILc, ILd, ILh};
nm = {'33 mH, 5 pF ', '33 mH, 20 pF', '2 x 5.6 mH  ', '1 mH alone  ', 'hybrid      '};
for k = 1:5
    [m, i] = min(IL{k} - Acm);
    fprintf('%s : %5.1f dB at 150 kHz, worst margin %+6.1f dB at %7.3f MHz\n', ...
            nm{k}, IL{k}(1), m, f(i)/1e6);
end
fprintf('self-resonance of the 33 mH choke with 20 pF: %.0f kHz\n', ...
        1/(2*pi*sqrt(33e-3*20e-12))/1e3);
fprintf('two stages of 2.5 mH would give %.1f dB at 150 kHz\n', ...
        IL_cm(150e3, 2.5e-3, Cy2, 8e-12, 2, eslY));
fprintf('loop: crossover and phase margin -> see smps_active_loop.m\n');

% --------------------------------------------------- differential-mode section
% LC section: the inductors face the source (the bulk capacitor, Zb, fed by
% the switching current as a Norton source) and the X capacitor on the line
% side faces the 100 ohm of the LISN. The X capacitor on the converter side
% is in parallel with Zb and is neglected (alone it would give ~16 dB).
Zl  = 1j*w*2*Ldm./(1 - w.^2*2*Ldm*epcL);   % two inductors in series, with EPC
Zc  = 1./(1j*w*Cx) + 1j*w*eslX;            % X capacitor with its ESL
Zp  = Zc*100./(Zc + 100);                  % X capacitor in parallel with the LISN
Vdf = 50*abs(Ienv.*Zb./(Zb + Zl + Zp).*Zp/100)/sqrt(2);   % filtered, r.m.s.
ILdm = 20*log10(Vd./Vdf);
fprintf('differential-mode insertion loss at 150 kHz: %.1f dB\n', ILdm(1));
[m, i] = min(ILdm - Adm);
fprintf('differential-mode filter : worst margin %+.1f dB at %.3f MHz\n', m, f(i)/1e6);

% ------------------------------------------------- margin on the average limit
fprintf('distance from the average limit: CM %.1f dB, DM %.1f dB\n', ...
        min(lim - (20*log10(Vc/1e-6) - ILh)), min(lim - (20*log10(Vd/1e-6) - ILdm)));

% ------------------------------------------------------------------- figures
figure(1)
semilogx(f, Acm, 'Color', [0.45 0.45 0.45]); hold on
semilogx(f, ILa, 'k-'); semilogx(f, ILb, 'k--');
semilogx(f, ILc, 'k:');  semilogx(f, ILh, 'k-.');
grid on; axis([150e3 30e6 0 120])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('common-mode insertion loss $[\mathrm{dB}]$')
legend('required, with 6 dB of margin', '33 mH, one stage, $C_{p,w}=5$ pF', ...
       '33 mH, one stage, $C_{p,w}=20$ pF', '$2\times5.6$ mH, two stages', ...
       '1 mH with the active loop', 'Location', 'SouthEast')
save_fig(1, 'smps_IL_cm', 16, 10);

figure(2)
semilogx(f, 20*log10(Vc/1e-6), 'Color', [0.6 0.6 0.6]); hold on
semilogx(f, 20*log10(Vd/1e-6), '--', 'Color', [0.6 0.6 0.6]);
semilogx(f, 20*log10(Vc/1e-6) - ILh,  'k-');
semilogx(f, 20*log10(Vd/1e-6) - ILdm, 'k--');
semilogx(f, lim, 'k-', 'LineWidth', 1.0);
grid on; axis([150e3 30e6 0 145])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$\mathrm{dB}\mu\mathrm{V}$')
legend('$V_c$ without filter', '$V_d$ without filter', '$V_c$ filtered', ...
       '$V_d$ filtered', 'average limit', 'Location', 'NorthEast')
save_fig(2, 'smps_result', 16, 10);
