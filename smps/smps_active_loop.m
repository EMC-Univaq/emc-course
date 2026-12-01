% smps_active_loop.m
%
% Loop gain of an active EMI filter, its stability, and the attenuation it
% adds to the passive filter (Chapter on the conducted emissions of
% switching power supplies).
%
% The loop is modelled by a low-frequency gain A0, a dominant pole fp and a
% propagation delay td:
%
%     T(jw) = A0 / (1 + j f/fp) * exp(-j w td)
%
% The delay contributes no attenuation and a phase lag proportional to
% frequency, 360*f*td degrees, which is what limits the design: the
% crossover is fixed by A0 and fp alone, so raising the gain moves the
% crossover into the region where the delay has already consumed the phase.
% The insertion loss of the passive filter is increased by
% 20*log10|1 + T|.
%
% Produces smps_loop.png and prints the crossover, the phase margin and the
% improvement at the frequencies quoted in the text; it then repeats the
% calculation for a slower amplifier, which is the exercise of the chapter.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

A0 = 100;                  % low-frequency gain (40 dB)
fp = 300e3;                % dominant pole [Hz]
td = 2e-9;                 % propagation delay [s]

f = logspace(3, 8.7, 4000)';
w = 2*pi*f;
T = A0./(1 + 1j*f/fp).*exp(-1j*w*td);

mag = 20*log10(abs(T));
ph  = unwrap(angle(T))*180/pi;

[~, ic] = min(abs(mag));                   % crossover
fprintf('A0 = %.0f dB, fp = %.0f kHz, td = %.0f ns\n', 20*log10(A0), fp/1e3, td*1e9);
fprintf('crossover %.1f MHz, phase %.1f deg, phase margin %.1f deg\n', ...
        f(ic)/1e6, ph(ic), 180 + ph(ic));
fprintf('phase lag of the delay: %.2f deg per MHz\n', 360*1e6*td);

for fq = [150e3 1e6 5e6 1e7]
    Tq = A0/(1 + 1j*fq/fp)*exp(-1j*2*pi*fq*td);
    fprintf('f = %6.2f MHz : improvement %.1f dB\n', fq/1e6, 20*log10(abs(1 + Tq)));
end

figure(1)
subplot(2,1,1)
semilogx(f, mag, 'k-'); grid on; hold on
semilogx([f(1) f(end)], [0 0], ':', 'Color', [0.45 0.45 0.45]);
semilogx([f(ic) f(ic)], [-25 50], ':', 'Color', [0.45 0.45 0.45]);
axis([1e3 5e8 -25 50])
ylabel('$|T|\ [\mathrm{dB}]$')
subplot(2,1,2)
semilogx(f, ph, 'k-'); grid on; hold on
semilogx([f(ic) f(ic)], [-270 0], ':', 'Color', [0.45 0.45 0.45]);
axis([1e3 5e8 -270 0]); set(gca, 'YTick', -270:90:0)
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$\arg T\ [\mathrm{deg}]$')
save_fig(1, 'smps_loop', 16, 9);

% ------------------------------------------------- the exercise: a slower device
fprintf('\nexercise: same A0 and fp with td = 12 ns\n');
for tdx = [12e-9]
    Tx  = A0./(1 + 1j*f/fp).*exp(-1j*w*tdx);
    phx = unwrap(angle(Tx))*180/pi;
    [~, k] = min(abs(20*log10(abs(Tx))));
    fprintf('  crossover %.1f MHz, phase %.1f deg, phase margin %.1f deg\n', ...
            f(k)/1e6, phx(k), 180 + phx(k));
    % crossover that leaves 45 deg of margin, 90 of which taken by the pole
    fcx = 45/(360*tdx);
    fprintf('  crossover for a 45 deg margin: %.1f MHz\n', fcx/1e6);
    fprintf('  gain that has to be given up: %.1f dB\n', 20*log10(A0*fp/fcx));
end
