% pq_flicker.m
%
% A flickermeter according to IEC 61000-4-15, verified against the
% standard and applied to the example of the chapter on low-frequency
% disturbances (Section on flicker):
%
%  (1) calibration: the gain that makes a sinusoidal modulation of 0.25 %
%      at 8.8 Hz read Pinst = 1;
%  (2) verification against Table 5 of the standard: rectangular changes of
%      the amplitudes given there must read Pst = 1.00 +/- 5 %;
%  (3) the Pst = 1 curve for rectangular changes, by bisection;
%  (4) a 2 kW heater switched on and off on the reference impedance
%      0.4 + j0.25 ohm: relative voltage change, Pst at several switching
%      rates by the flickermeter and by the analytical method of
%      IEC 61000-3-3 (t_f = 2.3 d^3.2, Pst = (sum t_f / T_p)^(1/3.2)).
%
% Requires: pq_pst_rect.m, pq_flickermeter.m, pq_pst.m, pq_bilinear.m.
% Runs in a few minutes; the bisection of (3) takes most of it.

clear;  close all
if exist('fig_style', 'file'), fig_style; end
fs = 1000;  U = 230;

% -------------------------------------------------------- (1) calibration
t = (0:30*fs-1)'/fs;
u = sqrt(2)*U*(1 + 0.0025/2*sin(2*pi*8.8*t)).*sin(2*pi*50*t);
y = pq_flickermeter(u, fs);
G = 1/mean(y(15*fs:end));
fprintf('\nCalibration gain: %.4g\n', G);

% ---------------------------------------- (2) verification, Table 5
rect = @(cpm, d) pq_pst_rect(cpm, d, fs, U, G);
tab5 = [1 2.715; 2 2.191; 7 1.450; 39 0.894; 110 0.722; 1620 0.407];
fprintf('Table 5 of IEC 61000-4-15 (230 V, 50 Hz):\n');
for k = 1:size(tab5, 1)
    fprintf('  %5d changes/min, dU/U = %.3f %%:  Pst = %.3f\n', tab5(k,1), tab5(k,2), ...
        rect(tab5(k,1), tab5(k,2)));
end

% --------------------------------------------- (3) the Pst = 1 curve
cpm = [0.5 1 2 5 10 20 50 100 200 500 1000 1056 1620 2000 3000];
dlim = zeros(size(cpm));
for k = 1:numel(cpm)
    lo = 0.05;  hi = 10;
    for it = 1:18
        mid = sqrt(lo*hi);
        if rect(cpm(k), mid) > 1, hi = mid; else, lo = mid; end
    end
    dlim(k) = sqrt(lo*hi);
end
fprintf('Pst = 1 curve, rectangular changes:\n');
fprintf('  %7.1f changes/min: %.3f %%\n', [cpm; dlim]);

% ----------------------------------------------- (4) a 2 kW heater
d = 2000/U*0.4/U*100;                     % resistive: dU = I R
fprintf('2 kW heater on the reference impedance: d = %.3f %%\n', d);
tf = 2.3*d^3.2;
fprintf('  flicker impression time per change t_f = %.2f s\n', tf);
for n = [1 2 4 6 8 10 20]
    fprintf('  %2d changes/min: Pst = %.3f (flickermeter), %.3f (analytical)\n', ...
        n, rect(n, d), (10*n*tf/600)^(1/3.2));
end
figure(1);
loglog(cpm, dlim, 'k-', tab5(:,1), tab5(:,2), 'ko', 6, d, 'ks');
xlabel('changes per minute');  ylabel('$\Delta U/U$ for $P_{st}=1$ [\%]');  grid on
legend('flickermeter of this script', 'Table 5 of IEC 61000-4-15', '2 kW heater');
if exist('save_fig', 'file'), save_fig(1, 'pq_flicker', 16, 9); end
