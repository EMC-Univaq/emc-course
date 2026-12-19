% gnd_shield.m
%
% Cable shield bonded at one end or at both, and the
% frequency that decides between them (Chapter on
% grounding and bonding).
%
% When a shield is bonded at both ends the return current
% divides between the shield and the loop the shield forms
% with the grounding network, exactly as in
% gnd_return_split.m. The shield takes the fraction
%
%     jwLsh/(Rsh + jwLsh)
%
% so that above the shield cutoff frequency fc =
% Rsh/(2*pi*Lsh) the cable is coaxial in earnest and its
% own return lies a fraction of a millimeter from the
% signal conductor. Below it the loop is real and bonding
% both ends brings in the hum.
%
% The hybrid bond closes the second end through a
% capacitor, and it is worth being careful about the
% frequency at which it starts to work: the capacitor is
% in series with the inductance of the shield loop, so the
% branch is capacitive and blocking below the series
% resonance
%
%     fr = 1/(2*pi*sqrt(Lsh*len*C))
%
% and inductive, that is indistinguishable from a direct
% bond, above it. For ordinary values that frequency is
% some hundreds of kilohertz, not a few kilohertz: the
% hybrid bond does not restore the behavior of the direct
% bond at fc, it restores it two decades higher. Between
% the two the shield is neither one thing nor the other.
%
% Produces gnd_shield.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

Rsh = 14e-3;                  % braid resistance, ohm/m
% loop inductance shield-to-earth network, H/m
Lsh = 1e-6;
fc  = Rsh/(2*pi*Lsh);

fprintf(['\nbraided shield: R = %.0f mohm/m, L = %.1f ' ...
    'uH/m\n'], ...
        Rsh*1e3, Lsh*1e6);
fprintf('shield cutoff frequency fc = %.2f kHz\n', ...
    fc/1e3);

f = logspace(0, 6, 600)';
w = 2*pi*f;
frac = abs(1j*w*Lsh./(Rsh + 1j*w*Lsh))*100;

fprintf('\n%10s %18s\n', 'f [Hz]', 'on the shield [%]');
for fq = [50 150 1e3 fc 1e4 1e5]
    wq = 2*pi*fq;
    fprintf('%10.4g %18.1f\n', fq, ...
            100*abs(1j*wq*Lsh/(Rsh + 1j*wq*Lsh)));
end

% --------------------------------------------- the
% capacitor of the hybrid
len = 10;                     % length of the cable [m]
fprintf(['\nhybrid bond, cable %.0f m long (loop ' ...
    'inductance %.0f uH)\n'], ...
        len, Lsh*len*1e6);
fprintf('%10s %14s %14s %14s\n', 'C', '|Zc| at 50 Hz', ...
    'resonance', ...
        '|Zc| at 10 MHz');
for C = [1e-9 10e-9 100e-9 1e-6]
    fr = 1/(2*pi*sqrt(Lsh*len*C));
    fprintf('%8.0f nF %12.0f k %11.0f kHz %13.3f\n', ...
        C*1e9, ...
            1/(2*pi*50*C)/1e3, fr/1e3, 1/(2*pi*1e7*C));
end
fprintf(['the hybrid bond blocks below the resonance ' ...
    'and is a direct bond\n']);
fprintf(['above it: it works two decades above fc, ' ...
    'not at fc.\n']);

figure(1)
semilogx(f, frac, 'k-'); hold on
semilogx([fc fc], [0 105], 'k--');
semilogx([50 50], [0 105], 'k:');
grid on
axis([1 1e6 0 105])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('return current on the shield [\%]')
legend('shield current', '$f_c=R_{sh}/2\pi L_{sh}$', ...
    '$50$ Hz', ...
       'Location', 'NorthWest')
save_fig(1, 'gnd_shield', 16, 10);
