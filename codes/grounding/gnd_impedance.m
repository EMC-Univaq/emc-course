% gnd_impedance.m
%
% Impedance of a ground conductor, and the comparison
% between shortening it and widening it (Chapter on
% grounding and bonding).
%
% A bond is good if it is short, and by no other virtue.
% The reason is in the two inductance formulas: the length
% appears outside the logarithm and the transverse
% dimension inside it, so that halving the length halves
% the inductance while doubling the width buys some
% fifteen per cent. The script prints the comparison and
% draws the impedance of three conductors over eight
% decades.
%
% Produces gnd_impedance.png and gnd_strap_ratio.png.
%
% Requires: L_wire.m, L_strap.m, fig_style.m, save_fig.m

clear;
close all
fig_style;

rho_cu = 1.72e-8;
% rate of rise of the standard ESD, A/s
didt   = 36e9;

f = logspace(1, 9, 600)';
w = 2*pi*f;

% --------------------------------------------------------
% three cases
name = {'wire, 10 cm, d = 1 mm', ...
    'strap, 10 cm, 20 mm wide', 'wire, 1 cm'};
L    = [L_wire(0.10, 0.5e-3), L_strap(0.10, 0.020, ...
    1e-3), L_wire(0.01, 0.5e-3)];
R    = [rho_cu*0.10/(pi*(0.5e-3)^2), ...
    rho_cu*0.10/(0.020*1e-3), ...
        rho_cu*0.01/(pi*(0.5e-3)^2)];

fprintf('\n%-26s %8s %10s %10s %10s\n', ...
        'conductor', 'L [nH]', 'R [mohm]', ...
            '|Z| 30 MHz', '|Z| 1 GHz');
for m = 1:3
    fprintf('%-26s %8.1f %10.3f %10.1f %10.1f\n', ...
        name{m}, L(m)*1e9, ...
            R(m)*1e3, abs(R(m) + 1j*2*pi*3e7*L(m)), ...
            abs(R(m) + 1j*2*pi*1e9*L(m)));
end

% --------------------------------------------- shortening
% against widening
Lw = L_wire(0.10, 0.5e-3);
fprintf('\nreference: 10 cm of wire, %.1f nH\n', Lw*1e9);
fprintf(['   same wire, half the length : %5.1f nH ' ...
    '(%3.0f %%)\n'], ...
        L_wire(0.05, 0.5e-3)*1e9, 100*L_wire(0.05, ...
            0.5e-3)/Lw);
fprintf(['   strap 20 mm wide, same length : %5.1f nH ' ...
    '(%3.0f %%)\n'], ...
        L_strap(0.10, 0.020, 1e-3)*1e9, ...
            100*L_strap(0.10, 0.020, 1e-3)/Lw);

ratio = [20 10 5 3 2 1]';
Ls = L_strap(0.10, 0.10./ratio, 1e-3);
fprintf(['\nstrap 10 cm long, effect of the ' ...
    'length-to-width ratio:\n']);
for m = 1:numel(ratio)
    fprintf(['   l/w = %4.1f (w = %5.1f mm) : L = ' ...
        '%5.1f nH, '], ...
            ratio(m), 100/ratio(m), Ls(m)*1e9);
    fprintf(['|Z| at 100 MHz = %5.1f ohm, v at 36 ' ...
        'A/ns = %6.0f V\n'], ...
            2*pi*1e8*Ls(m), Ls(m)*didt);
end

% --------------------------------------------------------
% figures
figure(1)
loglog(f, abs(R(1) + 1j*w*L(1)), 'k-', ...
       f, abs(R(2) + 1j*w*L(2)), 'k--', ...
       f, abs(R(3) + 1j*w*L(3)), '-', 'Color', ...
           [0.6 0.6 0.6]);
grid on
axis([10 1e9 1e-5 1e3])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$|\mbox{\boldmath$Z$}|\ [\Omega]$')
legend(name{1}, name{2}, name{3}, 'Location', 'NorthWest')
save_fig(1, 'gnd_impedance', 16, 10);

figure(2)
semilogx(ratio, Ls*1e9, 'ko-'); grid on
set(gca, 'XDir', 'reverse')
xlabel('length-to-width ratio $\ell/w$')
ylabel('$L\ [\mathrm{nH}]$')
title('strap $10$ cm long: no knee, only a logarithm')
save_fig(2, 'gnd_strap_ratio', 16, 8);
