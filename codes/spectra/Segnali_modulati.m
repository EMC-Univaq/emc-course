% Segnali_modulati.m
%
% The four waveforms of the section "Modulated signals" (Chapter 4):
% carrier, modulating signal, amplitude-modulated and frequency-modulated
% signals. Produces Segnale_portante.png, Segnale_modulante.png,
% Segnale_modulato_in_ampiezza.png, Segnale_modulato_in_frequenza.png.
% The figures are placed side by side in pairs: inclusion at 0.46\linewidth
% (5.6 cm), hence a 7.4 cm canvas.
%
% Requires: fig_style.m, save_fig.m

clear
close all
fig_style;

% ---------------- parameters ----------------
AMp = 1;                 % carrier amplitude
fp  = 1e6;               % carrier frequency
omegap = 2*pi*fp;   Tp = 2*pi/omegap;

fm  = fp/15;             % modulating frequency
omegam = 2*pi*fm;   Tm = 2*pi/omegam;

AMm = 0.5;               % modulating amplitude
m   = AMm/AMp;           % amplitude modulation index (m <= 1)

nt   = 4000;
time = linspace(0, Tm, nt);          % one period of the modulating signal:
                                     % two made the carrier unreadable at the
                                     % width used in the notes

% ---------------- signals ----------------
xp  = AMp*cos(omegap*time);                                 % carrier
xm  = AMm*cos(omegam*time);                                 % modulating signal
xma = AMp*(1 + m*cos(omegam*time)).*cos(omegap*time);       % AM

Deltaf = 5*fm;           % maximum frequency deviation
beta   = Deltaf/fm;      % frequency modulation index
xmf = AMp*cos(omegap*time + beta*sin(omegam*time));         % FM

% ---------------- figures ----------------
figure
plot(time*1e6, xp)
xlabel('$\mathrm{Time}\ [\mu\mathrm{s}]$')
ylabel('$x_p(t)$')
xlim([0 max(time*1e6)])
save_fig('Segnale_portante', 7.7, 6)

figure
plot(time*1e6, xm)
xlabel('$\mathrm{Time}\ [\mu\mathrm{s}]$')
ylabel('$x_m(t)$')
xlim([0 max(time*1e6)])
save_fig('Segnale_modulante', 7.7, 6)

figure
plot(time*1e6, xma)
hold on
plot(time*1e6,  AMp*(1 + m*cos(omegam*time)), 'k--')
plot(time*1e6, -AMp*(1 + m*cos(omegam*time)), 'k--')
hold off
xlabel('$\mathrm{Time}\ [\mu\mathrm{s}]$')
ylabel('$x_a(t)$')
xlim([0 max(time*1e6)])
save_fig('Segnale_modulato_in_ampiezza', 7.7, 6)

figure
plot(time*1e6, xmf)
xlabel('$\mathrm{Time}\ [\mu\mathrm{s}]$')
ylabel('$x_f(t)$')
xlim([0 max(time*1e6)])
save_fig('Segnale_modulato_in_frequenza', 7.7, 6)

% ================= numbers quoted in the text =================
fprintf('A_Mp = %g, f_p = %g MHz, f_m = f_p/%g = %g kHz\n', ...
       AMp, fp/1e6, fp/fm, fm/1e3);
fprintf('m = A_Mm/A_Mp = %g -> the AM envelope runs between %g and %g\n', ...
       m, AMp*(1-m), AMp*(1+m));
fprintf('AM sidebands at f_p +/- f_m, each of amplitude m A_Mp/2 = %g\n', ...
       m*AMp/2);
fprintf('fraction of the power in the sidebands: m^2/(2+m^2) = %.4f\n', ...
       m^2/(2+m^2));
fprintf('beta = Delta f/f_m = %g, instantaneous frequency between %g and %g MHz\n', ...
       beta, (fp-Deltaf)/1e6, (fp+Deltaf)/1e6);
