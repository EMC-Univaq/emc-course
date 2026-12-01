% Symm_funct_halfT.m
%
% Square wave with half-wave symmetry, x(t) = -x(t+T/2), and its harmonic
% spectrum. The wave is +k over the first half period and -k over the second,
% so that a_n = 0 and b_n = 4k/(n*pi) for odd n only.
%
% Inclusion width in the notes: 0.49\linewidth (5,9 cm) for each of the two
% panels, hence a canvas of 7,9 cm.

clear
clc
close all
fig_style;

k = 1;          % amplitude
T = 1;          % period
f1 = 1/T;       % fundamental frequency

% ---------------- waveform ----------------
u  = linspace(-1.12, 1.62, 4000);            % u = t/T
x  = k*sign(sin(2*pi*u));                    % +k on (0,T/2), -k on (T/2,T)

figure
plot(u, x)
xlabel('$t/T$')
ylabel('$x(t)$')
ylim([-1.5 1.5])
grid on
save_fig('Symm_funct_halfT', 7.9, 6)

% ---------------- spectrum ----------------
n  = 1:2:11;                                 % odd harmonics only
bn = 4*k./(n*pi);

figure
p = stem(n*f1, bn, 'k', 'filled');
set(p, 'LineWidth', 1.4, 'MarkerSize', 4);
xlabel('$f$')
ylabel('$b_n$')
ylim([0 1.5])
grid on
save_fig('Spectrum_Symm_funct_halfT', 7.9, 6)

% ---------------- numbers quoted in the text ----------------
fprintf('b_n = 4k/(n pi), k = %g\n', k);
for j = 1:length(n)
   fprintf('  n = %2d   b_n = %8.5f   = (4k/pi)/%d\n', n(j), bn(j), n(j));
end
fprintf('4k/pi = %.5f, (4k/pi)/3 = %.5f, (4k/pi)/5 = %.5f\n', ...
       4*k/pi, 4*k/(3*pi), 4*k/(5*pi));
% the even coefficients vanish identically
fprintf('check a_n = 0 and b_n = 0 for even n (half-wave symmetry)\n');
