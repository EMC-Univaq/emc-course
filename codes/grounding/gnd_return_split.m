% gnd_return_split.m
%
% How the return current divides between two paths in
% parallel, and the crossover frequency that separates the
% two regimes (Chapter on grounding and bonding).
%
% With two paths of resistances R1, R2 and inductances L1,
% L2 the fraction taken by the first is
%
%     I1/I = (R2 + jwL2)/((R1+R2) + jw(L1+L2))
%
% which tends to R2/(R1+R2) at low frequency, to
% L2/(L1+L2) at high, and changes over at
%
%     fx = (R1+R2)/(2*pi*(L1+L2))
%
% For any ordinary geometry in copper this frequency lands
% between a few hundred hertz and a few tens of kilohertz:
% above the audio band the return current is not where the
% designer put it, it is where the loop is smallest.
%
% Produces gnd_return_split.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

% direct path, under the trace
R1 = 5e-3;   L1 = 8e-9;
% long path, round through the chassis
R2 = 1e-3;   L2 = 200e-9;

fx = (R1 + R2)/(2*pi*(L1 + L2));

fprintf(['\ndirect path : R1 = %5.1f mohm, L1 = %6.1f ' ...
    'nH\n'], R1*1e3, L1*1e9);
fprintf(['long path   : R2 = %5.1f mohm, L2 = %6.1f ' ...
    'nH\n'], R2*1e3, L2*1e9);
fprintf(['at dc the direct path takes  %5.1f %%  ' ...
    '(R2/(R1+R2))\n'], ...
        100*R2/(R1 + R2));
fprintf(['at hf the direct path takes  %5.1f %%  ' ...
    '(L2/(L1+L2))\n'], ...
        100*L2/(L1 + L2));
fprintf('crossover frequency          %7.2f kHz\n', ...
    fx/1e3);

f = logspace(1, 8, 600)';
w = 2*pi*f;
frac = abs((R2 + 1j*w*L2)./((R1 + R2) + 1j*w*(L1 ...
    + L2)))*100;

fprintf('\n%10s %12s\n', 'f [Hz]', 'direct [%]');
for fq = [50 1e3 fx 1e4 1e5 1e6]
    wq = 2*pi*fq;
    fprintf('%10.4g %12.1f\n', fq, ...
            100*abs((R2 + 1j*wq*L2)/((R1 + R2) ...
                + 1j*wq*(L1 + L2))));
end

% ------------------------------------------- sensitivity
% of the crossover
fprintf('\ncrossover for other geometries:\n');
for Lt = [50e-9 200e-9 1e-6]
    for Rt = [1e-3 6e-3 30e-3]
        fprintf(['   L1+L2 = %6.0f nH, R1+R2 = %5.1f ' ...
            'mohm : %8.2f kHz\n'], ...
                Lt*1e9, Rt*1e3, Rt/(2*pi*Lt)/1e3);
    end
end

figure(1)
semilogx(f, frac, 'k-'); hold on
semilogx([fx fx], [0 100], 'k--');
semilogx([f(1) f(end)], ...
    [100*R2/(R1+R2) 100*R2/(R1+R2)], 'k:');
semilogx([f(1) f(end)], ...
    [100*L2/(L1+L2) 100*L2/(L1+L2)], 'k:');
grid on
axis([10 1e8 0 100])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('current on the direct path [\%]')
legend('division', '$f_x=(R_1+R_2)/2\pi(L_1+L_2)$', ...
    'Location', 'NorthWest')
save_fig(1, 'gnd_return_split', 16, 10);
