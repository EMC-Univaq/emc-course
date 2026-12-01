% Aliasing_time_domain.m
%
% Two cosines whose frequencies differ by the sampling frequency take the same
% values at every sampling instant: the one above the Nyquist frequency is read
% as the one below it. Drawn for f_x = (7/8) f_s, whose alias is
% |f_x - f_s| = (1/8) f_s.
%
% Inclusion width in the notes: 0.90\linewidth (10,9 cm), hence a canvas of
% 14,5 cm.

clear
clc
close all
fig_style;

fs  = 1;             % sampling frequency (normalised)
f1  = 1/8*fs;        % frequency read back (inside the baseband)
f2  = 7/8*fs;        % true frequency of the signal (above f_s/2)
phi = pi/3;

n  = 0:8;                                % sampling instants
tc = linspace(-0.3, 8, 4000);            % continuous time, in units of 1/fs

x1 = cos(2*pi*f1*tc + phi);
x2 = cos(2*pi*f2*tc - phi);
xn = cos(2*pi*f1*n  + phi);

figure
plot(tc, x2, 'k--')
hold on
plot(tc, x1, 'k-', 'linewidth', 2)
plot(n, xn, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4)
hold off
xlabel('$n$')
ylabel('$x(n)$')
ylim([-1.45 1.45])
grid on
save_fig('Aliasing', 14.5, 7)

% ---------------- numbers quoted in the text ----------------
fprintf('f_s = %g, f_x = %g f_s, alias = |f_x - f_s| = %g f_s\n', ...
       fs, f2/fs, abs(f2-fs)/fs);
fprintf('largest difference between the two sample sequences: %.3e\n', ...
       max(abs(cos(2*pi*f1*n+phi) - cos(2*pi*f2*n-phi))));
fprintf('samples:\n');
for j = 1:length(n)
   fprintf('  n = %d   x(n) = %+8.5f\n', n(j), xn(j));
end
