% pq_dips.m
%
% Ride-through of the 200 W supply of the chapter on low-frequency
% disturbances (Section on voltage dips): a bridge with a 220 uF bulk
% capacitor that stays between 310 and 334 V at 230 V, feeding a converter
% that regulates down to a minimum bulk voltage Vmin. During a dip to the
% residual voltage u (in per unit of the nominal) the bridge stops
% conducting if u*325 V is below the capacitor voltage, and the capacitor
% supplies the constant power P alone:
%
%   C dv/dt = -P/v   ->   t_hold = C (V0^2 - Vmin^2) / (2 P)
%
% The supply rides through a dip if u*325 V >= Vmin, whatever its duration,
% or if the dip is shorter than t_hold. The script prints t_hold and the
% critical residual voltage for a universal-input design (Vmin = 120 V)
% and for a 230 V-only design (Vmin = 250 V), and checks the test levels of
% classes 2 and 3 of IEC 61000-4-11:2020 (Table 1 and 2).

clear;  close all
if exist('fig_style', 'file'), fig_style; end
C = 220e-6;  P = 200;  V0 = 309.6;  Vpk = 230*sqrt(2);  f = 50;
tests = [0 0.5; 0 1; 40 10; 70 25; 80 250; 0 250];   % residual %, cycles
cls   = {'2,3', '2,3', '3', '2,3', '3', '2,3 (interruption)'};
msg   = {'shuts down', 'rides through'};
for Vmin = [120 250]
    th = C*(V0^2 - Vmin^2)/(2*P);  umin = Vmin/Vpk;
    fprintf('\nVmin = %d V: t_hold = %.1f ms (%.2f cycles), rides through any dip above %.1f %%\n', ...
        Vmin, 1e3*th, th*f, 100*umin);
    for k = 1:size(tests, 1)
        u = tests(k,1)/100;  T = tests(k,2)/f;
        ok = (u >= umin) || (T <= th);
        fprintf('   %3d %% for %5.1f cycles (class %s): %s\n', tests(k,1), tests(k,2), cls{k}, ...
            msg{ok + 1});
    end
end
fprintf('\n(the capacitor would hold for 0.5 cycle down to %.0f V)\n', ...
    sqrt(V0^2 - 2*P*0.01/C));
