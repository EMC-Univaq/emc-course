% dc_link_commutation_loop.m
%
% The dc link of an inverter (chapter on the non-ideal behavior of
% components, Example "the dc link of an inverter").
%
% A bank of film capacitors feeds a half-bridge IGBT module through two
% conductors 0.3 m long. The script compares two layouts of the conductors:
%   A  two round conductors side by side, inductance from the two-wire formula
%        L = mu0/pi * l * ln(d/r0)
%   B  a laminated busbar, two copper plates separated by an insulating film,
%        L = mu0 * l * d / w
% and computes:
%   (a) the impedance of the capacitor bank, Z = ESR + j(w*ESL - 1/(w*C)), and
%       its self-resonant frequency;
%   (b) the inductance and the resistance (skin effect) of the commutation loop;
%   (c) the overvoltage at the turn-off of the IGBT, first as L*di/dt and then
%       by integrating the circuit of the loop in time;
%   (d) the frequency, the characteristic impedance and the quality factor of
%       the ringing between the loop inductance and the output capacitance of
%       the switch;
%   (e) the effect of a snubber capacitor mounted on the terminals of the
%       module.
%
% Turn-off model: at t = 0 the voltage across the switch has reached V_dc and
% the load current I has started to commutate into the diode of the other
% switch; the channel current of the IGBT falls linearly to zero in t_f (no
% tail current). The switch is the output capacitance C_o in parallel with
% the channel current. Loop without snubber (states i, v):
%   L di/dt = V_dc - R i - v ,    C_o dv/dt = i - i_ch(t)
% Loop with the snubber capacitor C_s (ESL L_s, ESR R_s) at the module
% terminals: states i_ext (busbar and bank), i_m (module), v_cs, v.
% The equations are integrated with a fourth-order Runge-Kutta method.
%
% It prints the values of the tables of the example and draws the waveforms
% of the voltage across the switch; it also writes the pgfplots coordinates
% of that figure to dc_link_commutation_loop.pgf.
%
% Requires: fig_style.m, save_fig.m (folder common)
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

mu0 = 4*pi*1e-7;  gam = 5.8e7;        % copper conductivity [S/m]

% ---- data ----------------------------------------------------------------
Vdc  = 560;          % dc-link voltage [V]
fsw  = 8e3;          % switching frequency [Hz]
I0   = 300;          % current switched off [A]
tf   = 100e-9;       % fall time of the collector current [s]
Co   = 1.5e-9;       % output capacitance of the switch [F]
Lmod = 20e-9;        % stray inductance of the module [H]
Vces = 1200;         % rated collector-emitter voltage [V]
nC   = 2;            % capacitors in parallel
C1   = 500e-6;       % capacitance of one capacitor [F]
ESR1 = 1.5e-3;       % ESR of one capacitor [ohm]
ESL1 = 20e-9;        % ESL of one capacitor [H]
ell  = 0.30;         % length of the connection [m]
r0   = 4.7e-3;       % layout A: radius of the round conductors (70 mm^2) [m]
dA   = 20e-3;        % layout A: distance between the axes [m]
wB   = 0.12;         % layout B: width of the plates [m]
dB   = 0.5e-3;       % layout B: thickness of the insulating film [m]
Cs   = 1e-6;         % snubber capacitor [F]
Ls   = 10e-9;        % its ESL [H]
Rs   = 3e-3;         % its ESR [ohm]

% ---- (a) the capacitor bank ------------------------------------------------
C   = nC*C1;  ESR = ESR1/nC;  ESL = ESL1/nC;
f0  = 1/(2*pi*sqrt(ESL*C));
fprintf('(a) bank: C = %.0f uF, ESR = %.2f mohm, ESL = %.0f nH, SRF = %.1f kHz\n', ...
        C*1e6, ESR*1e3, ESL*1e9, f0/1e3);
fz = [fsw 50e3 1e6 10e6];
fprintf('    |Z| at');
for k = 1:numel(fz)
    w = 2*pi*fz(k);
    fprintf('  %g kHz: %.3g mohm', fz(k)/1e3, abs(ESR + 1i*(w*ESL - 1/(w*C)))*1e3);
end
fprintf('\n\n');

% ---- (b) inductance of the two layouts --------------------------------------
LA = mu0/pi*ell*log(dA/r0);
LB = mu0*ell*dB/wB;
Lsig = [LA LB] + ESL + Lmod;
fprintf('(b) busbar inductance: A %.1f nH, B %.2f nH\n', LA*1e9, LB*1e9);
fprintf('    loop inductance L_sigma (busbar + bank ESL + module): A %.1f nH, B %.1f nH\n', ...
        Lsig*1e9);

% ---- (c) and (d) overvoltage and ringing ------------------------------------
didt = I0/tf;
Z0   = sqrt(Lsig/Co);
fr   = 1./(2*pi*sqrt(Lsig*Co));
% resistance of the conductors at the ringing frequency (skin effect)
delta = 1./sqrt(pi*fr*mu0*gam);
RacA  = 2*ell/(gam*2*pi*r0*delta(1));   % two round conductors
RacB  = 2*ell/(gam*wB*delta(2));        % two plates, inner faces
Rsig  = ESR + [RacA RacB];
Q     = Z0./Rsig;
fprintf('    di/dt = %.1f kA/us\n\n', didt/1e9);
fprintf('(c) estimate L*di/dt: A %.0f V, B %.0f V; peak V_dc + L*di/dt: A %.0f V, B %.0f V\n', ...
        Lsig*didt, Vdc + Lsig*didt);
fprintf('(d) ringing: f_r A %.2f MHz, B %.2f MHz; Z0 A %.2f ohm, B %.2f ohm\n', fr/1e6, Z0);
fprintf('    skin depth A %.1f um, B %.1f um; R_sigma A %.1f mohm, B %.1f mohm; Q A %.0f, B %.0f\n', ...
        delta*1e6, Rsig*1e3, Q);

% ---- time integration ---------------------------------------------------------
dt = 0.05e-9;  T = 2e-6;  t = 0:dt:T;  N = numel(t);
ich = @(tt) I0*max(0, 1 - tt/tf);

% without snubber: x = [i; v]
vA = zeros(1,N);  vB = zeros(1,N);
for k = 1:2
    L = Lsig(k);  R = Rsig(k);
    f = @(tt, x) [(Vdc - R*x(1) - x(2))/L; (x(1) - ich(tt))/Co];
    x = [I0; Vdc];  v = zeros(1,N);  v(1) = Vdc;
    for n = 1:N-1
        k1 = f(t(n), x);           k2 = f(t(n)+dt/2, x + dt/2*k1);
        k3 = f(t(n)+dt/2, x+dt/2*k2); k4 = f(t(n)+dt, x + dt*k3);
        x  = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);  v(n+1) = x(2);
    end
    if k == 1, vA = v; else, vB = v; end
end

% with the snubber at the module terminals: x = [i_ext; i_m; v_cs; v]
Lext = [LA LB] + ESL;  Rext = ESR + [RacA RacB];
vAs = zeros(1,N);  vBs = zeros(1,N);
Mfast = Lmod + Ls;
for k = 1:2
    M = [Lext(k)+Ls, -Ls; -Ls, Ls+Lmod];
    f = @(tt, x) [M \ [Vdc - Rext(k)*x(1) - x(3) - Rs*(x(1)-x(2)); ...
                       x(3) + Rs*(x(1)-x(2)) - x(4)]; ...
                  (x(1) - x(2))/Cs; (x(2) - ich(tt))/Co];
    x = [I0; I0; Vdc; Vdc];  v = zeros(1,N);  v(1) = Vdc;
    for n = 1:N-1
        k1 = f(t(n), x);           k2 = f(t(n)+dt/2, x + dt/2*k1);
        k3 = f(t(n)+dt/2, x+dt/2*k2); k4 = f(t(n)+dt, x + dt*k3);
        x  = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);  v(n+1) = x(4);
    end
    if k == 1, vAs = v; else, vBs = v; end
end

f2  = 1./(2*pi*sqrt(Lext*Cs));
dV1 = Mfast*didt;  dV2 = I0*sqrt(Lext/Cs);
ff  = 1/(2*pi*sqrt(Mfast*Co));
wtf = 2*pi*fr*tf;
fprintf('\n(c) omega_r*t_f: A %.2f, B %.2f rad (> pi: the voltage reaches V_dc + 2 L di/dt = A %.0f V, B %.0f V)\n', ...
        wtf, Vdc + 2*Lsig*didt);
fprintf('    peak of the switch voltage from the circuit [V]:\n');
fprintf('    A %.0f, B %.0f, A with snubber %.0f, B with snubber %.0f (rating %d V)\n', ...
        max(vA), max(vB), max(vAs), max(vBs), Vces);
fprintf('(e) snubber: fast loop L_mod + L_s = %.0f nH, (L_mod+L_s)*di/dt = %.0f V, ringing %.1f MHz\n', ...
        Mfast*1e9, dV1, ff/1e6);
fprintf('    slow loop: L_ext A %.1f nH, B %.1f nH; I*sqrt(L_ext/C_s) A %.0f V, B %.0f V;', ...
        Lext*1e9, dV2);
fprintf(' f A %.0f kHz, B %.0f kHz\n', f2/1e3);
fprintf('    self-resonant frequency of the snubber capacitor %.2f MHz\n', 1/(2*pi*sqrt(Ls*Cs))/1e6);
fprintf('    energy L_sigma I^2/2: A %.2f mJ, B %.2f mJ; times f_sw: A %.1f W, B %.1f W\n', ...
        0.5*Lsig*I0^2*1e3, 0.5*Lsig*I0^2*fsw);

% ---- figure ---------------------------------------------------------------------
tp = t*1e6;  sel = tp <= 1.0;
try, fig_style(); catch, end
figure(1); clf;
plot(tp(sel), vA(sel), 'k-'); hold on;
plot(tp(sel), vB(sel), 'k--');
plot(tp(sel), vAs(sel), '-', 'Color', [0.5 0.5 0.5]);
plot([0 1], Vces*[1 1], 'k:');
grid on; xlim([0 1]); ylim([0 2000]);
xlabel('time [$\mu$s]'); ylabel('$v_{CE}$ [V]');
legend({'layout A', 'layout B', 'layout A with snubber', 'rated voltage'}, ...
       'Location', 'southeast');
try, save_fig('dc_link_commutation_loop'); catch, end

% pgfplots coordinates, decimated
ix  = find(sel);  ix = ix(1:40:end);
fid = fopen('dc_link_commutation_loop.pgf', 'w');
names = {'layout A', 'layout B', 'layout A with snubber'};
data  = {vA, vB, vAs};
for k = 1:3
    fprintf(fid, '%% %s\n\\addplot coordinates {', names{k});
    fprintf(fid, '(%.3f,%.0f) ', [tp(ix); data{k}(ix)]);
    fprintf(fid, '};\n');
end
fclose(fid);
fprintf('\npgfplots coordinates written to dc_link_commutation_loop.pgf\n');
