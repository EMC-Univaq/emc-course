% esd_waveform.m
%
% Contact-discharge current of IEC 61000-4-2, built so as to satisfy the
% numbers by which the standard defines it, and the quantities derived from it
% (Chapter on electrostatic discharges).
%
% What a generator has to meet is a set of numbers, given at each severity
% level in Table 3 of IEC 61000-4-2:2025: the first peak, the rise time, the
% second peak (the largest current between 10 and 40 ns, a parameter added by
% the 2025 edition) and the values of the current 30 ns and 60 ns after the
% reference point, the instant at which the current first reaches 10 % of the
% first peak:
%
%     level 4 (8 kV):  30 A,  0.8 ns,  18 A second peak,  16 A at 30 ns,
%                       8 A at 60 ns
%
% and a generator is compliant if its output passes through those points
% within the tolerances (15 % on the first peak, 25 % on the rise time,
% -20/+40 % on the second peak, 30 % on the two later values).  The 2025
% edition also gives an analytical reference waveform of its own, in its
% Clause 6.2.1.  The waveform used here is the sum of two Heidler terms,
% a fast one that produces the first peak and a slow one that produces the
% tail; the script re-measures what it builds and prints the comparison, so
% that the agreement can be checked rather than assumed.
%
% Produces esd_waveform.png and prints the quantities quoted in the text.
%
% Requires: esd_current.m, fig_style.m, save_fig.m

clear;
close all
fig_style;

% ---------------------------------------------------------------- constants
kv = [2 4 6 8];                        % severity levels [kV]
Rd = 330;                              % discharge resistance [ohm]
Cs = 150e-12;                          % capacitance of the generator [F]

t = linspace(0, 100e-9, 200001)';      % 0.5 ps step: the front is 0.8 ns

i8 = esd_current(t, 8);

% ------------------------------------------------------ measured parameters
[ipk, k] = max(i8);
tpk  = t(k);
t10  = interp1(i8(1:k), t(1:k), 0.1*ipk);
t90  = interp1(i8(1:k), t(1:k), 0.9*ipk);
tr   = t90 - t10;
i30  = interp1(t, i8, t10 + 30e-9);
i60  = interp1(t, i8, t10 + 60e-9);
w2   = (t >= t10 + 10e-9) & (t <= t10 + 40e-9);
ip2  = max(i8(w2));                    % second peak, 10 to 40 ns
didt = max(diff(i8)./diff(t));
Q    = trapz(t, i8);
W    = trapz(t, Rd*i8.^2);

fprintf('\nIEC 61000-4-2, level 4 (8 kV), contact discharge\n');
fprintf('                       built    standard   tolerance\n');
fprintf('first peak   [A]     %7.2f     %5.1f      +-15 %%\n', ipk, 30);
fprintf('rise time    [ns]    %7.2f     %5.1f      +-25 %%\n', tr*1e9, 0.8);
fprintf('second peak  [A]     %7.2f     %5.1f      -20/+40 %%\n', ip2, 18);
fprintf('i(30 ns)     [A]     %7.2f     %5.1f      +-30 %%\n', i30, 16);
fprintf('i(60 ns)     [A]     %7.2f     %5.1f      +-30 %%\n', i60, 8);
fprintf('time of the peak [ns] %6.2f\n', tpk*1e9);
fprintf('max di/dt    [A/ns]  %7.1f\n', didt/1e9);
fprintf('charge       [uC]    %7.3f\n', Q*1e6);
fprintf('energy in %d ohm [mJ] %6.2f  (1/2 C V^2 = %.2f mJ)\n', ...
        Rd, W*1e3, 0.5*Cs*(8e3)^2*1e3);
% the integral exceeds 1/2 C V^2 because the fast term represents the charge
% stored on the tip and on the body of the gun, which is not part of the 150 pF

% ------------------------------------------- what the lumped RC alone gives
tau_rc = Rd*Cs;
fprintf('\nRC model alone: tau = %.1f ns, i(0) = %.1f A, ', ...
        tau_rc*1e9, 8e3/Rd);
fprintf('i(30) = %.1f A, i(60) = %.1f A\n', ...
        8e3/Rd*exp(-30e-9/tau_rc), 8e3/Rd*exp(-60e-9/tau_rc));

% ------------------------------------------------------------------- figure
figure(1)
sty = {'k-', 'k--', 'k-.', 'k:'};
hold on
for m = numel(kv):-1:1
    plot(t*1e9, esd_current(t, kv(m)), sty{m});
end
plot([30 30], [0 16], 'k:', [60 60], [0 8], 'k:');
plot([30 60], [16 8], 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
grid on
axis([0 80 0 32])
xlabel('$t\ [\mathrm{ns}]$')
ylabel('$i\ [\mathrm{A}]$')
legend('$8$ kV, level 4', '$6$ kV, level 3', ...
       '$4$ kV, level 2', '$2$ kV, level 1', 'Location', 'NorthEast')
save_fig(1, 'esd_waveform', 16, 10);
