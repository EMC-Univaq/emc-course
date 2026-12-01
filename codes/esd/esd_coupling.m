% esd_coupling.m
%
% What the rate of rise of an electrostatic discharge does to the inductances
% and to the loops that a product contains (Chapter on electrostatic
% discharges).
%
% The single number that governs the design is the maximum rate of rise of the
% standard discharge, 36 A/ns at 8 kV. Multiplied by the inductance of anything
% the discharge current is asked to flow through, it gives the voltage that
% appears across it; multiplied by the mutual inductance towards a loop, it
% gives the voltage induced in a circuit that the current never enters.
%
%     v = L di/dt                bonding straps, pigtails, component leads
%     v = M di/dt,  M = mu0*l/(2*pi)*log(d2/d1)     signal loops
%
% The script prints the two tables quoted in the text and draws the induced
% voltage against the geometry of the loop.
%
% Produces esd_coupling.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

mu0  = 4*pi*1e-7;
didt = 36e9;                        % maximum rate of rise [A/s]
Ebd  = 30e3/1e-2;                   % breakdown field of air [V/m]

% ------------------------------------------------ voltage across inductances
items = {'2 cm bonding strap',      20e-9;
         '3 cm cable pigtail',      18e-9;
         'suppressor, leads+track',  7e-9;
         '1 m green wire',           1e-6};

fprintf('\nvoltage developed at %.0f A/ns\n', didt/1e9);
for m = 1:size(items, 1)
    L = items{m, 2};
    fprintf('   %-26s %6.1f nH : %8.0f V  (air gap %6.2f mm)\n', ...
            items{m,1}, L*1e9, L*didt, L*didt/Ebd*1e3);
end

fprintf('\nminimum clearance, breakdown field %.0f kV/cm:\n', Ebd*1e-2/1e3);
fprintf('   unbonded part at 25 kV   : %5.2f cm\n', 25e3/Ebd*1e2);
fprintf('   part bonded by 20 nH     : %5.2f mm\n', 20e-9*didt/Ebd*1e3);

% --------------------------------------------------- voltage induced in loops
l  = 0.05;                          % length of the loop [m]
d1 = 0.05;                          % distance of the near conductor [m]
d2 = 0.10;                          % distance of the far conductor [m]
M  = mu0*l/(2*pi)*log(d2/d1);
fprintf('\nloop %.0f cm long, conductors at %.0f and %.0f cm:\n', ...
        l*1e2, d1*1e2, d2*1e2);
fprintf('   M = %.2f nH, v = %.0f V\n', M*1e9, M*didt);

sep = logspace(-3, -1, 200)';       % separation of the two conductors [m]
Mv  = mu0*l/(2*pi)*log((d1 + sep)/d1);

figure(1)
loglog(sep*1e3, Mv*didt, 'k-'); hold on
loglog([50 50], [1 1e3], 'k:');
grid on
xlabel('separation of signal and return [mm]')
ylabel('$v=M\,di/dt\ [\mathrm{V}]$')
legend('loop $5$ cm long, $5$ cm from the discharge', ...
       'the case of the exercise', 'Location', 'NorthWest')
save_fig(1, 'esd_coupling', 16, 10);

fprintf('\nsame loop with the return brought alongside:\n');
for s = [50e-3 5e-3 0.5e-3]
    Ms = mu0*l/(2*pi)*log((d1 + s)/d1);
    fprintf('   separation %5.1f mm : M = %7.3f nH, v = %7.1f V\n', ...
            s*1e3, Ms*1e9, Ms*didt);
end
