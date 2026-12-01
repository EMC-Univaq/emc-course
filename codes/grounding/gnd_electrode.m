% gnd_electrode.m
%
% The earth electrode: resistance, impedance, and the
% ground potential rise (Chapter on grounding and
% bonding).
%
% Dwight's formula for a driven rod of length L and
% diameter d in a soil of resistivity rho is
%
%     R = rho/(2*pi*L)*(log(8*L/d) - 1)
%
% Two conclusions follow, and they settle what an
% electrode is for. Its value is tens of ohms, three
% orders of magnitude too high to be a reference for any
% signal; and its own inductance, about a microhenry per
% meter, exceeds that value above a megahertz, so at the
% frequencies at which compatibility is decided it is not
% even that value. The earth electrode serves safety and
% lightning. It does not serve electromagnetic
% compatibility.
%
% Produces gnd_electrode.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

d = 0.016;                       % rod diameter [m]
R_rod = @(rho, L) rho./(2*pi*L).*(log(8*L/d) - 1);

fprintf(['\nrod of diameter %.0f mm, resistance ' ...
    '[ohm]\n'], d*1e3);
fprintf('%10s %10s %10s %10s\n', 'rho [ohm m]', ...
    'L = 3 m', 'L = 6 m', 'ratio');
for rho = [30 100 300 1000]
    fprintf('%10.0f %10.1f %10.1f %10.2f\n', rho, ...
        R_rod(rho, 3), ...
            R_rod(rho, 6), R_rod(rho, 3)/R_rod(rho, 6));
end
fprintf(['doubling the length does not halve the ' ...
    'resistance: the length\n']);
fprintf('appears in the logarithm as well.\n');

% -------------------------------------------------
% impedance of one rod
rho0 = 100; L0 = 3;
R0 = R_rod(rho0, L0);
% about a microhenry per meter
Lr = 1e-6*L0;
feq = R0/(2*pi*Lr);
fprintf(['\nrod 3 m in soil of 100 ohm m : R = %.1f ' ...
    'ohm, L = %.1f uH\n'], ...
        R0, Lr*1e6);
fprintf('wL equals R at %.2f MHz\n', feq/1e6);
for fq = [50 1e5 1e6 1e7]
    fprintf('   f = %8.4g Hz : |Z| = %7.1f ohm\n', fq, ...
            abs(R0 + 1j*2*pi*fq*Lr));
end

% ------------------------------------------------ ground
% potential rise
fprintf('\nground potential rise, V = Rg*Ig\n');
Rgv = [1.0 0.5 0.2];
Igv = [10e3 15e3 20e3];
for k = 1:numel(Rgv)
    fprintf(['   Rg = %.1f ohm, Ig = %5.1f kA : %6.1f ' ...
        'kV\n'], ...
            Rgv(k), Igv(k)/1e3, Rgv(k)*Igv(k)/1e3);
end

Lv = linspace(2, 12, 400)';
f = logspace(1, 7, 400)';

figure(1)
subplot(2,1,1)
plot(Lv, R_rod(300, Lv), 'k-', Lv, R_rod(100, Lv), ...
    'k--', ...
     Lv, R_rod(30, Lv), '-', 'Color', [0.6 0.6 0.6]);
grid on; axis([2 12 0 150])
xlabel('length of the rod [m]'); ylabel('$R\ [\Omega]$')
legend('$\rho=300\ \Omega$m', '$\rho=100\ \Omega$m', ...
    '$\rho=30\ \Omega$m')
subplot(2,1,2)
loglog(f, abs(R0 + 1j*2*pi*f*Lr), 'k-'); hold on
loglog([feq feq], [10 1e3], 'k--');
grid on; axis([10 1e7 10 1e3])
xlabel('$f\ [\mathrm{Hz}]$');
ylabel('$|\mbox{\boldmath$Z$}|\ [\Omega]$')
save_fig(1, 'gnd_electrode', 16, 11);
