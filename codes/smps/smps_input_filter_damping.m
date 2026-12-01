% smps_input_filter_damping.m
%
% Middlebrook's criterion applied to the input filter of a regulated supply,
% and dimensioning of the damping branch (Chapter on the conducted emissions
% of switching power supplies).
%
% A supply with a closed regulation loop draws constant power, so its
% small-signal input resistance is negative and equal in magnitude to
% Vin^2/P. Across the output of an undamped LC filter this cancels the losses
% and the pair oscillates. The criterion that prevents it is
%
%     |Zout(filter)| << |Zin(converter)|    at every frequency
%
% The damping branch is a resistance Rd in series with a capacitance
% Cd = n*Cf: the capacitance blocks the mains frequency, so that Rd
% dissipates nothing, and is negligible at the resonance, where Rd loads the
% filter. The optimal value of Rd for a given n is
%
%     Rd = Z0 * sqrt( (2+n)(4+3n) / (2 n^2 (4+n)) ),   Z0 = sqrt(Lf/Cf)
%
% Produces smps_zout.png and prints the peaks and the margins.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

% ------------------------------------------------------------ filter data
Lf  = 0.66e-3;             % two inductors of 0.33 mH in series [H]
Cf  = 0.47e-6;             % X capacitor [F]
Rw  = 0.15;                % winding resistance [ohm]
n   = 4;                   % Cd / Cf
P   = 100;                 % input power of the supply [W]
Vnom = 230;                % nominal line voltage [V]
Vmin = 90;                 % minimum line voltage of a universal input [V]

f = logspace(2.7, 6, 4000)';
w = 2*pi*f;

Z0 = sqrt(Lf/Cf);
fc = 1/(2*pi*sqrt(Lf*Cf));
fprintf('Z0 = %.1f ohm, fc = %.2f kHz, Q = Z0/Rw = %.0f\n', Z0, fc/1e3, Z0/Rw);

% ----------------------------------------------------- output impedance
Zs = 1j*w*Lf + Rw;
Zc = 1./(1j*w*Cf);
Zout_u = Zs.*Zc./(Zs + Zc);                          % undamped

Cd = n*Cf;
Rd = Z0*sqrt((2+n)*(4+3*n)/(2*n^2*(4+n)));
Zd = Rd + 1./(1j*w*Cd);
Zsh = 1./(1./Zc + 1./Zd);
Zout_d = Zs.*Zsh./(Zs + Zsh);                        % damped

fprintf('Rd = %.1f ohm, Cd = %.2f uF\n', Rd, Cd*1e6);
fprintf('peak |Zout| : undamped %.0f ohm, damped %.1f ohm (%.2f Z0)\n', ...
        max(abs(Zout_u)), max(abs(Zout_d)), max(abs(Zout_d))/Z0);

% ------------------------------------------------- input resistance and margins
Rin_nom = Vnom^2/P;
Rin_min = Vmin^2/P;
fprintf('|Zin| = %.0f ohm at %g V, %.0f ohm at %g V\n', ...
        Rin_nom, Vnom, Rin_min, Vmin);
fprintf('margin, damped filter : %.1f dB at %g V, %.1f dB at %g V\n', ...
        20*log10(Rin_nom/max(abs(Zout_d))), Vnom, ...
        20*log10(Rin_min/max(abs(Zout_d))), Vmin);
fprintf('margin, undamped filter: %.1f dB at %g V (criterion violated)\n', ...
        20*log10(Rin_min/max(abs(Zout_u))), Vmin);

% ------------------------------------------------------------------- figure
figure(1)
loglog(f, abs(Zout_u), 'k--'); hold on
loglog(f, abs(Zout_d), 'k-');
loglog([f(1) f(end)], [Rin_nom Rin_nom], '-',  'Color', [0.45 0.45 0.45]);
loglog([f(1) f(end)], [Rin_min Rin_min], ':',  'Color', [0.45 0.45 0.45]);
grid on; axis([500 1e6 0.1 1e4])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$|Z|\ [\Omega]$')
legend('$|Z_{out}|$, undamped filter', '$|Z_{out}|$, damped filter', ...
       sprintf('$|Z_{in}|$ at %g V', Vnom), sprintf('$|Z_{in}|$ at %g V', Vmin), ...
       'Location', 'SouthEast')
save_fig(1, 'smps_zout', 16, 10);

% ------------------------------- the same for the dc-side filter of the exercise
Lf2 = 1e-3; Cf2 = 10e-6; Rw2 = 0.1; Vbus = 325;
Z02 = sqrt(Lf2/Cf2);
Rd2 = Z02*sqrt((2+n)*(4+3*n)/(2*n^2*(4+n)));
fprintf('\nexercise: Z0 = %.1f ohm, fc = %.2f kHz, Q = %.0f, peak = %.0f ohm\n', ...
        Z02, 1/(2*pi*sqrt(Lf2*Cf2))/1e3, Z02/Rw2, Z02^2/Rw2);
fprintf('exercise: |Zin| = %.0f ohm, Rd = %.1f ohm, Cd = %.0f uF\n', ...
        Vbus^2/P, Rd2, n*Cf2*1e6);
