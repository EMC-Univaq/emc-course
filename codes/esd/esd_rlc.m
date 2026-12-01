% esd_rlc.m
%
% The discharge of a charged object as a series RLC circuit, and the effect of
% the resistance of the return path (Chapter on electrostatic discharges).
%
% The charge sits on the capacitance C of the object towards its surroundings
% and returns through the resistance R and the inductance L of the path. The
% damping ratio
%
%     zeta = alpha/omega0 = (R/2)*sqrt(C/L)
%
% decides the shape: below unity the discharge is a damped oscillation that
% reverses direction several times, above unity it is an impulse. The critical
% resistance that separates the two is Rc = 2*sqrt(L/C).
%
% The example is the classical one of a charged chair, whose capacitance is
% large and whose resistance is small: it rings at tens of megahertz and
% radiates at that frequency. The second figure shows why a dissipative floor
% and a wrist strap with a megohm in series work: neither prevents the charge
% from being removed, both prevent it from being removed quickly.
%
% Produces esd_rlc.png and esd_peak_vs_r.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

C  = 90e-12;                 % capacitance of the object [F]
L  = 386e-9;                 % inductance of the path [H]
V0 = 20e3;                   % charging voltage [V]

Rc = 2*sqrt(L/C);            % critical resistance
f0 = 1/(2*pi*sqrt(L*C));     % natural frequency

fprintf('\ncharged chair: C = %.0f pF, L = %.0f nH, V0 = %.0f kV\n', ...
        C*1e12, L*1e9, V0/1e3);
fprintf('critical resistance Rc = 2 sqrt(L/C) = %.1f ohm\n', Rc);
fprintf('natural frequency   f0 = %.1f MHz\n', f0/1e6);

t = linspace(0, 120e-9, 4001)';
R = [25 Rc 4*Rc];
lab = {'oscillatory', 'critical', 'overdamped'};
sty = {'k-', 'k--', 'k:'};

figure(1); hold on
for m = 1:numel(R)
    i = rlc_discharge(t, R(m), L, C, V0);
    plot(t*1e9, i, sty{m});
    fprintf('R = %6.1f ohm : zeta = %5.3f, peak %6.1f A  (%s)\n', ...
            R(m), (R(m)/2)*sqrt(C/L), max(i), lab{m});
end
grid on
xlabel('$t\ [\mathrm{ns}]$')
ylabel('$i\ [\mathrm{A}]$')
legend('$R=25\ \Omega$, oscillatory', ...
       '$R=R_c=131\ \Omega$, critical', ...
       '$R=4R_c$, overdamped', 'Location', 'NorthEast')
save_fig(1, 'esd_rlc', 16, 10);

% ------------------------------------------- peak current against resistance
Rv = logspace(0, 4, 400)';
ip = zeros(size(Rv));
for m = 1:numel(Rv)
    ip(m) = max(rlc_discharge(t, Rv(m), L, C, V0));
end

figure(2)
loglog(Rv, ip, 'k-'); hold on
loglog([Rc Rc], [min(ip) max(ip)], 'k:');
loglog(Rv, V0./Rv, 'k--');
grid on
xlabel('$R\ [\Omega]$')
ylabel('$i_{max}\ [\mathrm{A}]$')
legend('series $RLC$', '$R_c=2\sqrt{L/C}$', '$V_0/R$', 'Location', 'SouthWest')
save_fig(2, 'esd_peak_vs_r', 16, 10);

fprintf('\npeak current: %.0f A at R = 25 ohm, %.0f A at R = 4 Rc\n', ...
        max(rlc_discharge(t, 25, L, C, V0)), ...
        max(rlc_discharge(t, 4*Rc, L, C, V0)));
fprintf('time constant of a person of 150 pF on:\n');
for Rf = [1e6 1e9 1e13]
    fprintf('   %8.0e ohm : %10.3g s\n', Rf, Rf*150e-12);
end
