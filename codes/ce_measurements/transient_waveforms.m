% transient_waveforms.m
%
% Waveforms of the conducted immunity tests, built so as to satisfy the
% parameters that the standards define, and their spectra (Chapter on
% conducted emission and susceptibility measurements).
%
% Both standards specify a FRONT TIME, which is a virtual parameter, and a
% DURATION, which is the width between the two 50 % points of the rise and of
% the fall, possibly multiplied by a factor. Neither is a time to half value
% measured from a virtual origin, a convention that belongs to lightning
% impulses and not to these tests:
%
%   IEC 61000-4-4, fast transient : 5/50 ns,  front from the 10 % and 90 % points;
%                                              50 ns = width between the 50 % points
%   IEC 61000-4-5, surge voltage  : 1.2/50 us, front from the 30 % and 90 % points
%                                              times 1.67; 50 us = the width itself
%   IEC 61000-4-5, surge current  : 8/20 us,  front from the 10 % and 90 % points
%                                              times 1.25; 20 us = 1.18 times the width
%
% The time constants below were chosen so that the waveforms meet those
% parameters within the tolerances of the standards (+-30 % on the front and on
% the width of the fast transient, +-30 % on the front time of the surge
% voltage and +-20 % on the other three); the script re-measures the waveforms
% it builds and prints the result, so that the agreement can be checked.
%
% Produces eft_pulse.png, eft_spectrum.png and surge_waveforms.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

tau1_eft = 52.97e-9;  tau2_eft = 3.333e-9;     % 5/50 ns
tau1_sv  = 68.5e-6;   tau2_sv  = 0.4e-6;       % 1.2/50 us
tau1_si  = 11.80e-6;  tau2_si  = 8.422e-6;     % 8/20 us, Heidler n = 3

% ------------------------------------------------- the fast transient pulse
t = linspace(1e-15, 200e-9, 4000)';
v = double_exp(t, tau1_eft, tau2_eft);
[Tf, Td] = wave_metrics(v, t, 0.10, 0.90, 1.00, 1.00);
fprintf('fast transient : front %.2f ns, pulse width %.1f ns (5/50 ns, both +-30 %%)\n', ...
        Tf*1e9, Td*1e9);

figure(1)
plot(t*1e9, v, 'k-'); grid on
axis([0 180 -0.08 1.1])
xlabel('$t\ [\mathrm{ns}]$'); ylabel('$v/V_p$')
save_fig(1, 'eft_pulse', 16, 6);

% ------------------------------------------------------- and its spectrum
fs = logspace(4, 8.7, 600)';
ws = 2*pi*fs;
S = abs(1./(1/tau1_eft + 1j*ws) - 1./(1/tau2_eft + 1j*ws));
S = S/S(1);
fprintf('corners of the spectrum: %.2f MHz and %.1f MHz\n', ...
        1/(2*pi*tau1_eft)/1e6, 1/(2*pi*tau2_eft)/1e6);

figure(2)
semilogx(fs, 20*log10(S), 'k-'); grid on
axis([1e4 5e8 -45 5])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('spectral density [dB]')
save_fig(2, 'eft_spectrum', 16, 8);

% ------------------------------------------------------ the combination wave
tv = linspace(1e-12, 120e-6, 4000)';
vv = double_exp(tv, tau1_sv, tau2_sv);
[Tfv, Tdv] = wave_metrics(vv, tv, 0.30, 0.90, 1.67, 1.00);
fprintf('surge voltage  : front time %.2f us, duration %.1f us (1.2/50 us)\n', ...
        Tfv*1e6, Tdv*1e6);

ti = linspace(1e-12, 80e-6, 4000)';
ii = heidler(ti, tau1_si, tau2_si, 3);
[Tfi, Tdi] = wave_metrics(ii, ti, 0.10, 0.90, 1.25, 1.18);
fprintf('surge current  : front time %.2f us, duration %.1f us (8/20 us)\n', ...
        Tfi*1e6, Tdi*1e6);
fprintf('time to the peak of the current: %.1f us\n', ti(find(ii == max(ii), 1))*1e6);

figure(3)
subplot(2,1,1)
plot(tv*1e6, vv, 'k-'); grid on
axis([0 110 -0.05 1.1]); ylabel('$v/V_p$')
subplot(2,1,2)
plot(ti*1e6, ii, 'k-'); grid on
axis([0 80 -0.05 1.1])
xlabel('$t\ [\mu\mathrm{s}]$'); ylabel('$i/I_p$')
save_fig(3, 'surge_waveforms', 16, 10);

% ------------------------------------------------ energy of the two tests
% The level is the open-circuit voltage Vp; both generators deliver into a
% matched load, which receives half the voltage (and half the current).
Vp = 2e3;
t_e = linspace(0, 2e-6, 200001)';
W_eft = (Vp/2)^2/50*trapz(t_e, double_exp(t_e, tau1_eft, tau2_eft).^2);
fprintf('at 2 kV into 50 ohm: fast transient %.2f mJ (t50/(2 ln2) gives %.2f mJ)\n', ...
        W_eft*1e3, (Vp/2)^2/50*50e-9/(2*log(2))*1e3);
Ip = Vp/2;                                   % 2 ohm effective output impedance
t_s = linspace(0, 2e-3, 200001)';
yv = double_exp(t_s, tau1_sv, tau2_sv);
yi = heidler(t_s, tau1_si, tau2_si, 3);
t_eq = trapz(t_s, yv.*yi);                  % equivalent duration in the 2 ohm load
W_surge = (Vp/2)*(Ip/2)*t_eq;
fprintf('at 2 kV into 2 ohm: surge %.1f J (t_eq = %.1f us), ratio %.0f\n', ...
        W_surge, t_eq*1e6, W_surge/W_eft);
fprintf('   bounds: 8/20 shape %.1f J, 1.2/50 shape %.1f J\n', ...
        (Ip/2)^2*2*trapz(t_s, yi.^2), (Vp/2)^2/2*trapz(t_s, yv.^2));
fprintf('   integral of the 8/20 current: %.1f us\n', trapz(t_s, yi)*1e6);
