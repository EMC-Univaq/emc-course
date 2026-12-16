% surge_meter_varistor.m
%
% Surge test on the ac port of an electronic energy meter (chapter on
% conducted emission and susceptibility measurements, Exercise "a surge test
% on an electronic meter").
%
% A combination wave generator (IEC 61000-4-5 simplified circuit: C_c with
% R_s1 across it, R_m and L_r in series, R_s2 across the output) applies a
% line-to-line surge through the 18 uF coupling capacitor of the coupling
% network, while the decoupling inductance keeps the meter fed by the 230 V
% line. The input of the meter is an X capacitor in parallel with a
% metal-oxide varistor, modeled by the power law through two datasheet
% points,
%       i = I1*(v/V1)^alpha,   alpha = log(I2/I1)/log(V2/V1).
% The script:
%   (a) checks that the element values of the generator give the 1.2/50 us
%       open-circuit voltage and the 8/20 us short-circuit current (front
%       time, duration, effective impedance);
%   (b) computes the voltage at the terminals of the meter without the
%       varistor;
%   (c) computes, with the varistor, the residual voltage, the peak current
%       and the energy absorbed, for the levels 0.5, 1 and 2 kV and for the
%       phase angles 0, 90 and 270 degrees of the line voltage, and compares
%       them with the estimate I_p = (V_p + V_line - V_r)/Z_eff solved
%       together with the varistor law.
% The state equations, stiff because of the varistor, are integrated with the
% trapezoidal rule (surge_meter_case).
%
% It prints the values of the tables of the exercise and draws the voltage
% at the terminals and the current in the varistor; it also writes the
% pgfplots coordinates of that figure to surge_meter_varistor.pgf.
%
% Requires: wave_metrics.m, surge_meter_case.m (this folder),
%           fig_style.m, save_fig.m (folder common)
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

% ---- data ----------------------------------------------------------------
Cc = 7.76e-6;  Rs1 = 14.8;  Rm = 1.05;  Lr = 9.74e-6;  Rs2 = 23.3;   % generator
Ccp  = 18e-6;  Ldec = 1.5e-3;                    % coupling capacitor, decoupling inductance
Vm   = 230*sqrt(2);  w = 2*pi*50;                % line voltage, peak
CX   = 220e-9;                                   % X capacitor of the meter
V1 = 430;  I1 = 1e-3;  V2 = 710;  I2 = 50;       % varistor, two datasheet points
Imax = 6000;                                     % varistor, maximum 8/20 us current
Vwith = 1000;                                    % withstand of the power supply of the meter
ti = 18.3e-6;                                    % integral of the normalized 8/20 us current
alpha = log(I2/I1)/log(V2/V1);
ivar  = @(v) sign(v).*I1.*(abs(v)/V1).^alpha;
fprintf('varistor exponent alpha = %.2f\n\n', alpha);

% ---- (a) the generator ---------------------------------------------------------
opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 2e-8);
tg  = linspace(0, 200e-6, 20001)';
fo  = @(t, x) [(-x(1)/Rs1 - x(2))/Cc; (x(1) - (Rm + Rs2)*x(2))/Lr];   % open circuit
fs  = @(t, x) [(-x(1)/Rs1 - x(2))/Cc; (x(1) - Rm*x(2))/Lr];           % short circuit
[~, xo] = ode45(fo, tg, [1; 0], opt);  voc = Rs2*xo(:,2);
[~, xs] = ode45(fs, tg, [1; 0], opt);  isc = xs(:,2);
[T1v, Tdv] = wave_metrics(voc, tg, 0.3, 0.9, 1.67, 1);
[T1i, Tdi] = wave_metrics(isc, tg, 0.1, 0.9, 1.25, 1.18);
kV = max(voc);  Zeff = max(voc)/max(isc);
fprintf('(a) open circuit : peak %.4f V per volt on C_c, front time %.2f us, duration %.1f us\n', ...
        kV, T1v*1e6, Tdv*1e6);
fprintf('    short circuit: peak %.4f A per volt on C_c, front time %.2f us, duration %.1f us\n', ...
        max(isc), T1i*1e6, Tdi*1e6);
fprintf('    effective impedance Z_eff = %.3f ohm\n\n', Zeff);

% ---- surge applied to the meter --------------------------------------------------
p = struct('Cc', Cc, 'Rs1', Rs1, 'Rm', Rm, 'Lr', Lr, 'Rs2', Rs2, 'kV', kV, ...
           'Ccp', Ccp, 'Ldec', Ldec, 'Vm', Vm, 'w', w, 'CX', CX, ...
           'I1', I1, 'V1', V1, 'alpha', alpha);
T  = 200e-6;  tt = linspace(0, T, 40001)';

levels = [500 1000 2000];  phis = [90 270 0];
res = zeros(numel(levels), numel(phis), 3);
for a = 1:numel(levels)
  for b = 1:numel(phis)
    [ve, iv] = surge_meter_case(levels(a), phis(b), true, p, tt);
    res(a,b,:) = [max(abs(ve)), max(abs(iv)), trapz(tt, ve.*iv)];
  end
end
% figure case and the case without the varistor
[ve_f, iv_f] = surge_meter_case(2000, 90, true, p, tt);
[ve_n, ~]    = surge_meter_case(2000, 90, false, p, tt);

fprintf('(b) without the varistor, 2 kV at 90 deg: peak at the terminals %.0f V\n\n', max(abs(ve_n)));
fprintf('(c) with the varistor: |v| peak [V], |i| peak [A], energy [J]\n');
for a = 1:numel(levels)
  for b = 1:numel(phis)
    fprintf('    %4d V, %3d deg: %5.0f V  %5.0f A  %6.2f J\n', levels(a), phis(b), res(a,b,:));
  end
end
fprintf('    withstand of the power supply %d V; maximum varistor current %d A\n', Vwith, Imax);

% estimate: I_p = (V_p + V_line - V_r)/Z_eff with V_r from the varistor law (fixed point)
fprintf('\n    estimate at 90 deg (V_p + V_line - V_r)/Z_eff, Z_eff = 2 ohm:\n');
for a = 1:numel(levels)
    Vr = 700;
    for k = 1:60
        Ip = max((levels(a) + Vm - Vr)/2, 1e-3);
        Vr = V1*(Ip/I1)^(1/alpha);
    end
    fprintf('    %4d V: I_p %4.0f A, V_r %4.0f V, V_r*I_p*t_i %5.2f J\n', levels(a), Ip, Vr, Vr*Ip*ti);
end

% ---- figure -----------------------------------------------------------------------
tu = tt*1e6;  sel = tu <= 60;
try, fig_style(); catch, end
figure(1); clf;
subplot(2,1,1);
plot(tu(sel), ve_n(sel), 'k--'); hold on; plot(tu(sel), ve_f(sel), 'k-');
plot([0 60], Vwith*[1 1], 'k:');
grid on; xlim([0 60]); ylabel('$v$ [V]');
legend({'without varistor', 'with varistor', 'withstand'}, 'Location', 'northeast');
subplot(2,1,2);
plot(tu(sel), iv_f(sel), 'k-'); grid on; xlim([0 60]);
xlabel('time [$\mu$s]'); ylabel('$i_v$ [A]');
try, save_fig('surge_meter_varistor'); catch, end

ix  = find(sel);  ix = ix(1:20:end);
fid = fopen('surge_meter_varistor.pgf', 'w');
fprintf(fid, '%% voltage without varistor\n\\addplot coordinates {');
fprintf(fid, '(%.2f,%.0f) ', [tu(ix)'; ve_n(ix)']);  fprintf(fid, '};\n');
fprintf(fid, '%% voltage with varistor\n\\addplot coordinates {');
fprintf(fid, '(%.2f,%.0f) ', [tu(ix)'; ve_f(ix)']);  fprintf(fid, '};\n');
fprintf(fid, '%% varistor current\n\\addplot coordinates {');
fprintf(fid, '(%.2f,%.1f) ', [tu(ix)'; iv_f(ix)']);  fprintf(fid, '};\n');
fclose(fid);
fprintf('\npgfplots coordinates written to surge_meter_varistor.pgf\n');
