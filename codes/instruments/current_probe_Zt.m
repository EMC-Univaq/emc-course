% current_probe_Zt.m
%
% Transfer impedance of a clamp-on current probe (chapter on conducted
% emission measurements). The probe is a
% current transformer whose primary is the cable under test and whose
% secondary, of N turns and inductance L2, is closed on the 50 ohm input of
% the receiver:
%
%    Zt = V/I = w M R / |R + j w L2| ,   M = L2/N
%
% multiplied by a first-order roll-off that represents the parasitic
% capacitance of the winding and the losses of the core.
%
% Produces current_probe_Zt.png and prints the corner frequency and the
% value of the flat part.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

N  = 10;                   % turns of the secondary
L2 = 500e-6;               % inductance of the secondary [H]
R  = 50;                   % input impedance of the receiver [ohm]
fh = 300e6;                % upper corner frequency [Hz]
M  = L2/N;                 % mutual inductance

f  = logspace(3,9,1000);
w  = 2*pi*f;
Zt = w*M*R./abs(R + 1i*w*L2)./sqrt(1+(f/fh).^2);

figure(1)
semilogx(f,20*log10(Zt),'k-','LineWidth',1.2);
grid on
axis([1e3 1e9 -40 25])
xlabel('$f$ [Hz]')
ylabel('$Z_t$ [dB$\Omega$]')
save_fig(1,'current_probe_Zt',8.4,5.2);

fc = R/(2*pi*L2);
fprintf('corner frequency R/2 pi L2 = %.1f kHz\n', fc/1e3);
fprintf('flat value R/N = %.1f ohm = %.1f dBohm\n', R/N, 20*log10(R/N));

% reading of the exercise: 40 dBuV with Zt = 14 dBohm
V_dBuV = 40;
Zt_dB  = 20*log10(R/N);
I_dBuA = V_dBuV - Zt_dB;
fprintf('V = %.0f dBuV  ->  I = %.0f dBuA = %.1f uA\n', ...
        V_dBuV, I_dBuA, 10^(I_dBuA/20));
