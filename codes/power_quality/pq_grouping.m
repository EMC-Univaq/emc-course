% pq_grouping.m
%
% Harmonic groups and subgroups of IEC 61000-4-7 (chapter on low-frequency
% disturbances, Section on measurement). A current of 10 A at the
% fundamental with a fifth harmonic of 2 A, and in some cases an
% interharmonic of 0.3 A at 265 Hz, is analysed with the 200 ms rectangular
% window of the standard (ten cycles at 50 Hz, bins 5 Hz apart):
%
%   (a) the window synchronized with a 50 Hz fundamental;
%   (b) the same window with the fundamental at 50.1 Hz, i.e. without
%       synchronization.
%
% For each case it prints the value of the 250 Hz bin, of the harmonic
% subgroup (the bin and its two neighbours) and of the harmonic group (the
% bins from 225 to 275 Hz, the two outer ones with half weight), and draws
% the bins between 200 and 300 Hz.

clear;  close all
if exist('fig_style', 'file'), fig_style; end
fs = 10e3;  T = 0.2;  N = round(fs*T);  t = (0:N-1)/fs;
cases = {50.0, true, 'synchronized, with interharmonic';
         50.0, false, 'synchronized';
         50.1, false, '50.1 Hz, not synchronized';
         50.1, true, '50.1 Hz, not synchronized, with interharmonic'};
fprintf('\nTrue fifth harmonic: 2.000 A\n');
for c = 1:size(cases, 1)
    f1 = cases{c,1};
    i = 10*sqrt(2)*sin(2*pi*f1*t) + 2*sqrt(2)*sin(2*pi*5*f1*t + 0.3);
    if cases{c,2}, i = i + 0.3*sqrt(2)*sin(2*pi*265*t); end
    Y = abs(fft(i))/N*2/sqrt(2);          % r.m.s. per bin; Y(k+1) at 5k Hz
    n = 51;                               % 250 Hz
    sg = sqrt(sum(Y(n-1:n+1).^2));
    g  = sqrt(0.5*Y(n-5)^2 + sum(Y(n-4:n+4).^2) + 0.5*Y(n+5)^2);
    fprintf('  %-46s bin %.4f   subgroup %.4f   group %.4f A\n', cases{c,3}, Y(n), sg, g);
    if c == 1, Ya = Y; end
    if c == 3, Yc = Y; end
end
fb = 200:5:300;  k = fb/5 + 1;
figure(1);
subplot(1,2,1);  bar(fb, Ya(k), 0.6, 'k');  set(gca, 'YScale', 'log');  ylim([1e-3 3]);
xlabel('$f$ [Hz]');  ylabel('bin [A]');  title('(a)');  grid on
subplot(1,2,2);  bar(fb, Yc(k), 0.6, 'k');  set(gca, 'YScale', 'log');  ylim([1e-3 3]);
xlabel('$f$ [Hz]');  title('(b)');  grid on
if exist('save_fig', 'file'), save_fig(1, 'pq_grouping', 16, 7); end
