% Square_pulse_FT.m
%
% Magnitude and phase spectra of the Fourier transform of the rectangular
% pulse (exercise of the section "The Fourier transform", Chapter 4).
% Produces Square_pulse_magnitude.png and Square_pulse_phase.png.
% Included at 0.60\linewidth (7.3 cm), hence a 9.7 cm canvas.
%
% Requires: fig_style.m, save_fig.m

clear
close all
fig_style;

V0 = 1;  tau = 1e-6;
% Twenty lobes sampled at only 201 points produced an unreadable picture:
% the transform is sampled finely, so that magnitude and phase come out as
% continuous curves. The magnitude is plotted in V*us and the frequency in
% MHz, which is how the notes label them.
nf = 8001;
f  = linspace(-10/tau, 10/tau, nf);

Vs_FT = V0*tau*sin(pi*tau*f)./(pi*tau*f).*exp(-1j*pi*tau*f);
Vs_FT(fix(nf/2)+1) = V0*tau;          % value at f = 0

figure
plot(f/1e6, abs(Vs_FT)*1e6, '-')
xlabel('$\mathrm{Frequency}\ [\mathrm{MHz}]$')
ylabel('$\left|F(j\omega)\right|\ [\mathrm{V}\cdot\mu\mathrm{s}]$')
grid on
save_fig('Square_pulse_magnitude', 9.7, 7)

figure
plot(f/1e6, angle(Vs_FT), '-')
xlabel('$\mathrm{Frequency}\ [\mathrm{MHz}]$')
ylabel('$\angle F(j\omega)\ [\mathrm{rad}]$')
ylim([-pi pi])
grid on
save_fig('Square_pulse_phase', 9.7, 7)

% ================= numbers quoted in the text =================
fprintf('A = %g, tau = %g us\n', V0, tau*1e6);
fprintf('|F(0)| = A tau = %.4f V*us, the area of the pulse\n', V0*tau*1e6);
fprintf('zeros at f = k/tau, with 1/tau = %.3f MHz\n', 1/tau/1e6);
fprintf('phase: sawtooth of period 1/tau, from 0 to -pi over each lobe\n');
