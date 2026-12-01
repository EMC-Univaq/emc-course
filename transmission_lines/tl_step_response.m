% tl_step_response.m
%
% The lossless line in the time domain (chapter on two-conductor
% transmission lines): lattice diagram, effect of the rise time, reactive
% terminations and the exercise on the cable between a converter and a
% motor.
%
% 1. A step of 1 V on a line with Zc = 50 ohm and TD = 5 ns, open at the far
%    end, from sources of 10, 150 and 50 ohm: levels of the voltage at the
%    two ends after each reflection.
% 2. The same line driven by an edge of duration tr: largest voltage at the
%    open end against tr/TD, and the rule TD < tr/10.
% 3. A step from a matched source on a line closed on a capacitor and on an
%    inductor (Petersen's rule).
% 4. Converter, cable and motor: Zc = 74 ohm, v = 1.73e8 m/s, dc link of
%    560 V, motor of 1 kohm; peak of the motor voltage for cables of 5, 30
%    and 100 m and edges of 20 ns, 100 ns and 1 us.
%
% Produces tl_lattice.png, tl_rise_time.png, tl_reactive.png and
% tl_motor_cable.png.
%
% Requires: tl_bounce.m, fig_style.m, save_fig.m

clear;
close all
fig_style;

Zc = 50;  TD = 5e-9;  V0 = 1;
ustep = @(x) V0*double(x >= 0);

% ------------------------------------------------ 1. lattice diagram
fprintf('\n1. step of 1 V, Zc = 50 ohm, open end\n');
for RS = [10 150 50]
    gS = (RS - Zc)/(RS + Zc);
    tk = (0:7)'*TD + TD/2;                 % middle of each interval
    vL = tl_bounce(tk, ustep, Zc, TD, RS, Inf, 'L');
    v0 = tl_bounce(tk, ustep, Zc, TD, RS, Inf, '0');
    fprintf('   RS = %3d ohm: Gamma_S = %+.3f, first wave %.3f V\n', ...
            RS, gS, V0*Zc/(Zc + RS));
    fprintf('      v(L) after TD, 3TD, 5TD, 7TD : %s V\n', ...
            sprintf('%.3f ', vL([2 4 6 8])));
    fprintf('      v(0) after 0, 2TD, 4TD, 6TD  : %s V\n', ...
            sprintf('%.3f ', v0([1 3 5 7])));
end
fprintf('   ringing period 4 TD = %.0f ns, frequency %.0f MHz\n', ...
        4*TD*1e9, 1/(4*TD)/1e6);

t = linspace(0, 16*TD, 3201)';
figure(1)
subplot(1,2,1)
plot(t/TD, tl_bounce(t, ustep, Zc, TD, 10, Inf, 'L'), 'k-', ...
     t/TD, tl_bounce(t, ustep, Zc, TD, 10, Inf, '0'), 'k--');
grid on; axis([0 16 0 1.8]);
xlabel('$t/T_D$'); ylabel('voltage [V]');
legend({'$v(\mathcal{L},t)$', '$v(0,t)$'}, 'Interpreter', 'latex', ...
       'Location', 'southeast');
title('$R_S=10\ \Omega$');
subplot(1,2,2)
plot(t/TD, tl_bounce(t, ustep, Zc, TD, 10, Inf, 'L'), 'k-', ...
     t/TD, tl_bounce(t, ustep, Zc, TD, 50, Inf, 'L'), 'k--', ...
     t/TD, tl_bounce(t, ustep, Zc, TD, 150, Inf, 'L'), 'k:');
grid on; axis([0 16 0 1.8]);
xlabel('$t/T_D$'); ylabel('$v(\mathcal{L},t)$ [V]');
legend({'$R_S=10\ \Omega$', '$R_S=50\ \Omega$', '$R_S=150\ \Omega$'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
save_fig(1, 'tl_lattice', 16, 8);

% ------------------------------------------------ 2. rise time
fprintf('\n2. edge of duration tr, RS = 10 ohm, open end\n');
RS = 10;  gS = (RS - Zc)/(RS + Zc);
t  = linspace(0, 60*TD, 24001)';
x  = [0.5 1 2 3 4 6 8 10 12];
pk = zeros(size(x));
for k = 1:numel(x)
    tr = x(k)*TD;
    ramp = @(s) V0*min(max(s/tr, 0), 1);
    pk(k) = max(tl_bounce(t, ramp, Zc, TD, RS, Inf, 'L'));
    fprintf('   tr = %4.1f TD : largest voltage %.3f V', x(k), pk(k));
    if x(k) >= 2 && x(k) <= 4
        fprintf('   (formula: %.3f V)', ...
                Zc/(Zc + RS)*2*(1 + gS*(tr - 2*TD)/tr)*V0);
    end
    fprintf('\n');
end
v = 2e8;
fprintf('   reference cable, v tr/10 : %.2f m (100 ns), %.2f m (20 ns), %.3f m (1 ns)\n', ...
        v*100e-9/10, v*20e-9/10, v*1e-9/10);

xx = linspace(0.1, 12, 120);
pp = zeros(size(xx));
for k = 1:numel(xx)
    tr = xx(k)*TD;
    ramp = @(s) V0*min(max(s/tr, 0), 1);
    pp(k) = max(tl_bounce(t, ramp, Zc, TD, RS, Inf, 'L'));
end
t = linspace(0, 16*TD, 3201)';
figure(2)
subplot(1,2,1)
sty = {'k-', 'k--', 'k:'};
trs = [0.5 2 6];
for k = 1:3
    tr = trs(k)*TD;
    ramp = @(s) V0*min(max(s/tr, 0), 1);
    plot(t/TD, tl_bounce(t, ramp, Zc, TD, RS, Inf, 'L'), sty{k}); hold on
end
grid on; axis([0 16 0 1.8]);
xlabel('$t/T_D$'); ylabel('$v(\mathcal{L},t)$ [V]');
legend({'$t_r=0.5\,T_D$', '$t_r=2\,T_D$', '$t_r=6\,T_D$'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
subplot(1,2,2)
plot(xx, pp, 'k-', [10 10], [1 1.8], 'k--');
grid on; axis([0 12 1 1.8]);
xlabel('$t_r/T_D$'); ylabel('largest $v(\mathcal{L},t)$ [V]');
save_fig(2, 'tl_rise_time', 16, 8);

% ------------------------------------------------ 3. reactive loads
% matched source: v+ = V0/2; the load sees 2 v+ = V0 behind Zc
tau = TD/2;                               % Zc*CL = LL/Zc = TD/2
fprintf('\n3. reactive loads with tau = TD/2: CL = %.0f pF, LL = %.0f nH\n', ...
        tau/Zc*1e12, tau*Zc*1e9);
t  = linspace(0, 6*TD, 1201)';
u  = @(s) double(s >= 0);
vLc = V0*(1 - exp(-max(t - TD, 0)/tau)).*u(t - TD);
v0c = V0/2*u(t) + (V0*(1 - exp(-max(t - 2*TD, 0)/tau)) - V0/2).*u(t - 2*TD);
vLl = V0*exp(-max(t - TD, 0)/tau).*u(t - TD);
v0l = V0/2*u(t) + (V0*exp(-max(t - 2*TD, 0)/tau) - V0/2).*u(t - 2*TD);
figure(3)
subplot(1,2,1)
plot(t/TD, vLc, 'k-', t/TD, v0c, 'k--'); grid on; axis([0 6 0 1.1]);
xlabel('$t/T_D$'); ylabel('voltage$/V_0$'); title('capacitor');
legend({'$v(\mathcal{L},t)$', '$v(0,t)$'}, 'Interpreter', 'latex', ...
       'Location', 'southeast');
subplot(1,2,2)
plot(t/TD, vLl, 'k-', t/TD, v0l, 'k--'); grid on; axis([0 6 0 1.1]);
xlabel('$t/T_D$'); title('inductor');
legend({'$v(\mathcal{L},t)$', '$v(0,t)$'}, 'Interpreter', 'latex', ...
       'Location', 'northeast');
save_fig(3, 'tl_reactive', 16, 8);

% ------------------------------------------------ 4. converter - cable - motor
Zc = 74;  v = 1.73e8;  Vdc = 560;  Zm = 1000;  RS = 0;
gL = (Zm - Zc)/(Zm + Zc);
fprintf('\n4. converter, cable and motor: Gamma_L = %.3f, Gamma_S = -1\n', gL);
fprintf('   levels after each arrival (ideal step): %s V\n', ...
        sprintf('%.0f ', Vdc*(1 + gL)*cumsum((-gL).^(0:5))));
fprintf('   critical lengths v tr/2: %.2f m (20 ns), %.2f m (100 ns), %.1f m (1 us)\n', ...
        v*20e-9/2, v*100e-9/2, v*1e-6/2);
for ell = [5 30 100]
    TDc = ell/v;
    t = linspace(0, 40*TDc + 3e-6, 40001)';
    for tr = [20e-9 100e-9 1e-6]
        ramp = @(s) Vdc*min(max(s/tr, 0), 1);
        vm = tl_bounce(t, ramp, Zc, TDc, RS, Zm, 'L');
        fprintf('   %3d m (TD = %5.1f ns), tr = %4.0f ns : peak %4.0f V = %.2f Vdc, ringing at %.2f MHz\n', ...
                ell, TDc*1e9, tr*1e9, max(vm), max(vm)/Vdc, 1/(4*TDc)/1e6);
    end
end
t = linspace(0, 4e-6, 4001)';
figure(4)
sty = {'k-', 'k--', 'k:'};
trs = [20e-9 100e-9 1e-6];
for k = 1:3
    tr = trs(k);
    ramp = @(s) Vdc*min(max(s/tr, 0), 1);
    plot(t*1e6, tl_bounce(t, ramp, Zc, 30/v, RS, Zm, 'L'), sty{k}); hold on
end
plot([0 4], [Vdc Vdc], '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.75);
grid on; axis([0 4 0 1150]);
xlabel('$t$ [$\mu$s]'); ylabel('voltage at the motor [V]');
legend({'$t_r=20$ ns', '$t_r=100$ ns', '$t_r=1\ \mu$s'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
save_fig(4, 'tl_motor_cable', 16, 9);
