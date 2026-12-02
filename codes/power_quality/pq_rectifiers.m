% pq_rectifiers.m
%
% Harmonic currents of the two rectifiers examined in the chapter on
% low-frequency disturbances of power systems (Section on harmonics):
%
%  (1) a single-phase diode bridge with a 220 uF capacitor delivering 200 W,
%      fed at 230 V, 50 Hz through the reference impedance of the public
%      low-voltage network, 0.4 + j0.25 ohm (phase and neutral together),
%      and the same with 3 mH more in series;
%  (2) a six-pulse diode bridge with a 15 mF DC link delivering 200 kW at
%      400 V from the LV busbar of a 630 kVA substation (network impedance
%      2.62 + j15.33 mohm per phase), without and with a 3 % line reactor.
%
% For each case it prints the peak, r.m.s. and fundamental current, the
% harmonics in percent of the fundamental, the THD, the displacement and
% distortion factors and the power factor, and for case (1) the current in
% the neutral of a four-wire feeder that supplies one such load per phase.
% It draws the waveforms and the spectra of the figures of the section.
%
% Requires: pq_rect1.m, pq_bridge6.m, pq_harmonics.m, fig_style.m, save_fig.m
% (the last two in codes/common; the script runs without them).
% Runs under Octave and under Matlab; case (2) takes about a minute in Octave.

clear;  close all
if exist('fig_style', 'file'), fig_style; end
f = 50;  w = 2*pi*f;

% ------------------------------------------------ (1) single-phase bridge
U = 230;  P = 200;  C = 220e-6;  Rs = 0.4;  Ls0 = 0.25/w;
cases1 = {Ls0, 'reference impedance'; Ls0 + 3e-3, '+ 3 mH'};
fprintf('\nSingle-phase bridge, %g W, C = %g uF\n', P, C*1e6);
for c = 1:2
    [i, vC, t] = pq_rect1(U, f, P, C, Rs, cases1{c,1});
    [Ih, thd, Irms] = pq_harmonics(i);
    X1   = fft(i)/numel(i)*2;  phi1 = angle(X1(2)*1i);   % i vs sin(wt)
    disp_f = cos(phi1);  dist_f = 1/sqrt(1 + thd^2);
    Pin  = mean(i.*sqrt(2)*U.*sin(w*t));
    fprintf('  %s: Vdc = %.1f V (ripple %.1f V), Ipk = %.2f A, Irms = %.3f A, I1 = %.3f A\n', ...
        cases1{c,2}, mean(vC), max(vC)-min(vC), max(i), Irms, Ih(1));
    fprintf('    THD = %.1f %%, displacement %.4f, distortion %.3f, PF = %.3f (P/S = %.3f)\n', ...
        100*thd, disp_f, dist_f, disp_f*dist_f, Pin/(U*Irms));
    fprintf('    odd harmonics [%%]:');  fprintf(' %.1f', 100*Ih(3:2:21)/Ih(1));  fprintf('\n');
    if c == 1
        trip = sqrt(sum(Ih(3:6:39).^2));
        fprintf('    neutral of three such loads: 3*%.3f = %.2f A = %.3f x phase current\n', ...
            trip, 3*trip, 3*trip/Irms);
        i1 = i;  vC1 = vC;  t1 = t;  S1 = 100*Ih/Ih(1);
    else
        i1L = i;  S1L = 100*Ih/Ih(1);
    end
end
figure(1);
subplot(1,2,1);
plot(1e3*t1, sqrt(2)*U*sin(w*t1)/50, 'k:', 1e3*t1, vC1/50, 'k--', 1e3*t1, i1, 'k-', ...
     1e3*t1, i1L, 'Color', [0.5 0.5 0.5]);
xlabel('$t$ [ms]');  ylabel('$i$ [A], $v/50$ [V]');  grid on
legend('$v_s/50$', '$v_C/50$', '$i$', '$i$, +3 mH', 'Location', 'southwest');
subplot(1,2,2);
h = 1:2:39;
bar(h, [S1(h), S1L(h)], 1);  colormap([0.2 0.2 0.2; 0.7 0.7 0.7]);
xlabel('$h$');  ylabel('$I_h/I_1$ [\%]');  grid on
if exist('save_fig', 'file'), save_fig(1, 'pq_rect1', 16, 7); end

% -------------------------------------------- (2) six-pulse bridge, 200 kW
U = 400;  Uph = U/sqrt(3);  P = 200e3;  C = 15e-3;
Rn = 2.620e-3;  Xn = 15.331e-3;  Ln = Xn/w;        % LV busbar, 630 kVA
I1n = P/(sqrt(3)*U*0.95);                           % rated current, PF 0.95
Lr  = 0.03*Uph/I1n/w;                               % 3 % line reactor
cases2 = {Ln, 'no reactor'; Ln + Lr, '3 % reactor'};
fprintf('\nSix-pulse bridge, %g kW, network %.2f + j%.2f mohm, reactor %.1f uH\n', ...
    P/1e3, 1e3*Rn, 1e3*Xn, 1e6*Lr);
figure(2);
for c = 1:2
    [ia, vdc, t] = pq_bridge6(U, f, P, C, cases2{c,1}, Rn);
    [Ih, thd, Irms] = pq_harmonics(ia);
    Pin = 3*mean(ia.*sqrt(2)*Uph.*sin(w*t));
    fprintf('  %s: Vdc = %.1f V, Ipk = %.1f A, Irms = %.1f A, I1 = %.1f A, THD = %.1f %%, PF = %.3f\n', ...
        cases2{c,2}, mean(vdc), max(ia), Irms, Ih(1), 100*thd, Pin/(3*Uph*Irms));
    hh = [5 7 11 13 17 19 23 25];
    fprintf('    I_h/I_1 [%%] for h = 5 7 11 13 17 19 23 25:');
    fprintf(' %.1f', 100*Ih(hh)/Ih(1));  fprintf('\n');
    subplot(1,2,1);  hold on
    plot(1e3*t, ia, 'Color', (c-1)*[0.5 0.5 0.5]);
    Ih6(:,c) = 100*Ih(:)/Ih(1);
end
subplot(1,2,1);  xlabel('$t$ [ms]');  ylabel('$i_a$ [A]');  grid on
legend('no reactor', '3 \% reactor', 'Location', 'southwest');
subplot(1,2,2);
hh = [1 5 7 11 13 17 19 23 25 29 31 35 37];
bar(1:numel(hh), Ih6(hh,:), 1);  colormap([0.2 0.2 0.2; 0.7 0.7 0.7]);
set(gca, 'XTick', 1:numel(hh), 'XTickLabel', hh);
xlabel('$h$');  ylabel('$I_h/I_1$ [\%]');  grid on
if exist('save_fig', 'file'), save_fig(2, 'pq_bridge6', 16, 7); end
% ideal six-pulse current (infinite DC inductance), for comparison
fprintf('  ideal six-pulse: I_h/I_1 = 1/h, THD = %.2f %%, PF = 3/pi = %.3f\n', ...
    100*sqrt(pi^2/9 - 1), 3/pi);
