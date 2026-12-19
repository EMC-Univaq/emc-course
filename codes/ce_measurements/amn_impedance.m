% amn_impedance.m
%
% Impedance that the line impedance stabilization network (LISN) really
% presents to the equipment under test, and the error made by replacing
% it with a resistor
% (Chapter on conducted emission and susceptibility measurements).
%
% The network places a 50 ohm resistor between each conductor and the
% reference and separates the ac line with a 50 uH inductor, so that the
% equipment sees the two in parallel:
%
%     Z = jwL*R/(R + jwL)
%
% which tends to R only when wL >> R. At the bottom of the measurement band
% the inductor is comparable with the resistor and the difference is not
% negligible, precisely where the limit is most severe.
%
% Produces amn_impedance.png and prints the values quoted in the text.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

L = 50e-6;                 % separating inductance [H]
R = 50;                    % measuring resistance [ohm]
tol = 0.20;                % tolerance on the magnitude, CISPR 16-1-2

f = logspace(log10(9e3), log10(30e6), 600)';
w = 2*pi*f;

Z = 1j*w*L*R./(R + 1j*w*L);
mag = abs(Z);
pha = angle(Z)*180/pi;

% ------------------------------------------------------------ printed values
for fq = [9e3 150e3 500e3 1e6 5e6 30e6]
    Zq = 1j*2*pi*fq*L*R/(R + 1j*2*pi*fq*L);
    fprintf('f = %8.3f MHz : |Z| = %5.1f ohm, phase = %5.1f deg, wL = %8.1f ohm\n', ...
            fq/1e6, abs(Zq), angle(Zq)*180/pi, 2*pi*fq*L);
end
Z150 = 1j*2*pi*150e3*L*R/(R + 1j*2*pi*150e3*L);
fprintf('error of the 50 ohm idealization at 150 kHz: %.2f dB\n', ...
        20*log10(R/abs(Z150)));
fprintf('spread allowed by the tolerance alone: %.2f dB\n', ...
        20*log10((1 + tol)/(1 - tol)));

% ------------------------------------------------------------------- figure
figure(1)
subplot(2,1,1)
fill([f; flipud(f)], [(1+tol)*mag; flipud((1-tol)*mag)], ...
     [0.88 0.88 0.88], 'EdgeColor', 'none'); hold on
semilogx(f, mag, 'k-');
semilogx([f(1) f(end)], [R R], 'k--');
set(gca, 'XScale', 'log'); grid on
axis([150e3 30e6 0 65])
ylabel('$|\mbox{\boldmath$Z$}|\ [\Omega]$')
legend('tolerance, $\pm20$ \%', '$50\ \Omega/50\ \mu$H network', ...
       'the $50\ \Omega$ idealization', 'Location', 'SouthEast')
subplot(2,1,2)
semilogx(f, pha, 'k-'); grid on
axis([150e3 30e6 0 60]); set(gca, 'YTick', 0:15:60)
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$\arg\mbox{\boldmath$Z$}\ [\mathrm{deg}]$')
save_fig(1, 'amn_impedance', 16, 10);
