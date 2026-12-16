% motor_cable_4_20mA.m
%
% A motor cable and a 4-20 mA cable in the same cable tray (chapter on
% crosstalk, Example "a motor cable and a 4-20 mA loop in the same tray").
%
% An unshielded three-core motor cable, fed by a PWM inverter, and the
% signal conductor of a 4-20 mA loop lie on the bottom of an aluminum cable
% tray for 20 m. The loop is read by a 250 ohm shunt in the PLC, next to the
% inverter (near end); the transmitter, at the motor, is a current source
% with an EMI capacitor C_T across its terminals (far end). The loop returns
% through the tray. The script computes:
%   (a) the emf induced in the loop at 50 Hz by the balanced phase currents;
%   (b) the per-unit-length parameters of the three-conductor line
%       (motor cable as one common-mode conductor, signal conductor, tray),
%       from the images in the bottom of the tray;
%   (c) the common-mode circuit of the motor cable: resonance, characteristic
%       impedance and peak current at a step of the common-mode voltage;
%   (d) quick estimates of the capacitive, inductive and common-impedance
%       contributions at the near end, and the exact peak of the voltage at
%       the shunt, from the chain-parameter solution of the line and an FFT
%       of the common-mode voltage (one step up and one down per period of
%       3*f_sw), with each mechanism isolated in turn;
%   (e) the same peak with the two cables farther apart, with a grounded
%       partition between them, and with both; the partition is a vertical
%       strip of line charges at zero potential (xt_cmat_partition), and the
%       inductance matrix follows from L = mu0*eps0*inv(C).
%
% It prints the values of the tables of the example and draws the voltage at
% the shunt after a step; it also writes the pgfplots coordinates of that
% figure to motor_cable_4_20mA.pgf.
%
% Requires: Lmat.m, xt_cmat_partition.m, xt_mtl_terminal.m (this folder),
%           fig_style.m, save_fig.m (folder common)
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

mu0 = 4*pi*1e-7;  eps0 = 8.854e-12;

% ---- data ----------------------------------------------------------------
Vdc  = 560;   fsw = 8e3;   tr = 100e-9;   % inverter
Irms = 30;    f50 = 50;                    % phase current at 50 Hz
ell  = 20;                                 % parallel run [m]
Ac   = 16e-6;  dc = 8e-3;  hG = 12.5e-3;   % motor cable: section, spacing, height
AR   = 1.5e-6; hR = 4e-3;                  % signal conductor: section, height
s0   = 50e-3;  s1 = 200e-3;                % distances between the axes
Hp   = 50e-3;  Np = 100;                   % partition: height, segments
Cm   = 3e-9;   Rm = 20;                    % motor: common-mode capacitance, damping
RS   = 0.5;                                % common-mode source resistance of the inverter
RNE  = 250;    CT = 10e-9;                 % shunt in the PLC, EMI capacitor of the transmitter
gAl  = 3.5e7;                              % conductivity of the tray [S/m]

rc = sqrt(Ac/pi);  rG = (rc*dc^2)^(1/3);  rR = sqrt(AR/pi);
Vcm = Vdc/3;  dvdt = Vcm/tr;
fprintf('conductor radii: phase %.2f mm, common-mode equivalent %.2f mm, signal %.2f mm\n', ...
        rc*1e3, rG*1e3, rR*1e3);

% ---- (a) 50 Hz ------------------------------------------------------------
rr = dc/sqrt(3);  ang = [90 210 330]*pi/180;  emf = 0;
for k = 1:3
    xk = rr*cos(ang(k));  yk = hG + rr*sin(ang(k));
    lk = mu0/(2*pi)*log(hypot(s0-xk, yk)/hypot(s0-xk, hR-yk));
    emf = emf + lk*Irms*exp(-1i*2*pi*(k-1)/3);
end
emf = abs(2*pi*f50*emf)*ell;
fprintf('(a) emf in the loop at 50 Hz, %d A rms: %.3f mV rms\n\n', Irms, emf*1e3);

% ---- (b) per-unit-length parameters ------------------------------------------
L0 = Lmat([0 s0], [hG hR], [rG rR], mu0);
C0 = mu0*eps0*inv(L0);
fprintf('(b) l_G %.4f, l_R %.4f, l_m %.5f uH/m\n', L0(1,1)*1e6, L0(2,2)*1e6, L0(1,2)*1e6);
fprintf('    c_G+c_m %.2f, c_R+c_m %.2f, c_m %.4f pF/m\n', C0(1,1)*1e12, C0(2,2)*1e12, -C0(1,2)*1e12);
fprintf('    Z_cG %.1f ohm, Z_cR %.1f ohm\n\n', sqrt(L0(1,1)/C0(1,1)), sqrt(L0(2,2)/C0(2,2)));

% ---- (c) common-mode circuit ----------------------------------------------------
LcmT = L0(1,1)*ell;  CcmT = (C0(1,1)+C0(1,2))*ell + Cm;
fcm  = 1/(2*pi*sqrt(LcmT*CcmT));  Z0cm = sqrt(LcmT/CcmT);
fprintf('(c) V_cm step %.1f V, dv/dt %.2f kV/us\n', Vcm, dvdt/1e9);
fprintf('    loop inductance %.2f uH, capacitance cable %.2f nF + motor %.1f nF\n', ...
        LcmT*1e6, (C0(1,1)+C0(1,2))*ell*1e9, Cm*1e9);
fprintf('    resonance %.3f MHz, Z0 %.1f ohm, V_cm/Z0 %.2f A\n\n', fcm/1e6, Z0cm, Vcm/Z0cm);

% ---- (d) estimates ---------------------------------------------------------------
tauR = RNE*C0(2,2)*ell;
Vcap = RNE*(-C0(1,2))*ell*dvdt;
Vind = L0(1,2)*ell*2*pi*fcm*Vcm/Z0cm;
Rsf  = sqrt(pi*fcm*mu0/gAl);
rGR  = Rsf/pi*(hG+hR)/(s0^2 + (hG+hR)^2);
Vci  = rGR*ell*Vcm/Z0cm;
fprintf('(d) tau_R %.0f ns; capacitive R_NE c_m l dv/dt %.2f V, times (1-exp(-t_r/tau_R)) %.2f V\n', ...
        tauR*1e9, Vcap, Vcap*(1-exp(-tr/tauR)));
fprintf('    inductive l_m l w_cm I_pk %.2f V; tray: r_GR %.3f mohm/m, common impedance %.3f V\n', ...
        Vind, rGR*1e3, Vci);

% ---- exact solution: frequency domain and FFT -----------------------------------
T = 1/(3*fsw);  N = 2^15;  dt = T/N;  t = (0:N-1)*dt;
v = Vcm*(min(max(t/tr,0),1) - min(max((t-T/2)/tr,0),1));
Fv = fft(v);  fr = (0:N/2)/(N*dt);  kmax = find(fr <= 60e6, 1, 'last');

cfg = {'two cables 50 mm apart', s0, 0; ...
       'two cables 200 mm apart', s1, 0; ...
       'partition between them, 50 mm', s0, Hp; ...
       'both', s1, Hp};
pk = zeros(size(cfg,1), 2);  vplot = zeros(3, N);
for c = 1:size(cfg,1)
    s = cfg{c,2};  hp = cfg{c,3};
    C = xt_cmat_partition([0 s], [hG hR], [rG rR], s/2, hp, Np, eps0);
    L = mu0*eps0*inv(C);
    if c > 1
        fprintf('    %s: l_m %.4f nH/m, c_m %.4f pF/m\n', cfg{c,1}, L(1,2)*1e9, -C(1,2)*1e12);
    end
    for m = 1:2
        H = zeros(1, N);
        for k = 2:kmax
            f  = fr(k);  w = 2*pi*f;  Rs = sqrt(pi*f*mu0/gAl);
            h2 = [hG hR];  x2 = [0 s];  R = zeros(2);
            for i = 1:2, for j = 1:2
                R(i,j) = Rs/pi*(h2(i)+h2(j))/((x2(i)-x2(j))^2 + (h2(i)+h2(j))^2);
            end, end
            if m == 1, ZFE = 1e12; else, ZFE = 1/(1i*w*CT); end
            [V0, I0] = xt_mtl_terminal(f, ell, R, L, C, diag([RS RNE]), ...
                                       diag([Rm + 1/(1i*w*Cm), ZFE]), [1; 0]);
            H(k) = V0(2);
        end
        H(N-kmax+2:N) = conj(H(kmax:-1:2));
        vne = real(ifft(Fv.*H));
        pk(c,m) = max(abs(vne));
        if m == 2 && c <= 3, vplot(c,:) = vne; end
    end
end
fprintf('\n(d),(e) peak of the voltage at the shunt [V]   (transmitter: current source / with C_T)\n');
for c = 1:size(cfg,1)
    fprintf('    %-34s %.3f  %.3f   (%.1f dB with C_T)\n', cfg{c,1}, pk(c,1), pk(c,2), ...
            20*log10(pk(c,2)/pk(1,2)));
end

% each mechanism alone, two cables 50 mm apart
names = {'capacitive only', 'inductive only', 'common impedance only'};
for q = 1:3
    pq = zeros(1,2);
    for m = 1:2
        H = zeros(1, N);
        for k = 2:kmax
            f  = fr(k);  w = 2*pi*f;  Rs = sqrt(pi*f*mu0/gAl);
            h2 = [hG hR];  x2 = [0 s0];  R = zeros(2);
            for i = 1:2, for j = 1:2
                R(i,j) = Rs/pi*(h2(i)+h2(j))/((x2(i)-x2(j))^2 + (h2(i)+h2(j))^2);
            end, end
            L = L0;  C = C0;
            if q ~= 1, C(1,2) = 0; C(2,1) = 0; end
            if q ~= 2, L(1,2) = 0; L(2,1) = 0; end
            if q ~= 3, R(1,2) = 0; R(2,1) = 0; end
            if m == 1, ZFE = 1e12; else, ZFE = 1/(1i*w*CT); end
            [V0, I0] = xt_mtl_terminal(f, ell, R, L, C, diag([RS RNE]), ...
                                       diag([Rm + 1/(1i*w*Cm), ZFE]), [1; 0]);
            H(k) = V0(2);
        end
        H(N-kmax+2:N) = conj(H(kmax:-1:2));
        pq(m) = max(abs(real(ifft(Fv.*H))));
    end
    fprintf('    %-34s %.3f  %.3f\n', names{q}, pq);
end

% peak common-mode current
H = zeros(1, N);
for k = 2:kmax
    f = fr(k);  w = 2*pi*f;
    [V0, I0] = xt_mtl_terminal(f, ell, zeros(2), L0, C0, diag([RS RNE]), ...
                               diag([Rm + 1/(1i*w*Cm), 1/(1i*w*CT)]), [1; 0]);
    H(k) = I0(1);
end
H(N-kmax+2:N) = conj(H(kmax:-1:2));
fprintf('    peak common-mode current in the motor cable %.2f A\n', max(abs(real(ifft(Fv.*H)))));

% ---- figure -----------------------------------------------------------------------
tu = t*1e6;  sel = tu <= 6;
try, fig_style(); catch, end
figure(1); clf;
plot(tu(sel), vplot(1,sel), 'k-'); hold on;
plot(tu(sel), vplot(2,sel), 'k--');
plot(tu(sel), vplot(3,sel), '-', 'Color', [0.5 0.5 0.5]);
grid on; xlim([0 6]);
xlabel('time from the start of the step [$\mu$s]'); ylabel('$v_{NE}$ [V]');
legend({'50 mm apart', '200 mm apart', 'partition'}, 'Location', 'northeast');
try, save_fig('motor_cable_4_20mA'); catch, end

ix  = find(sel);  ix = ix(1:6:end);
fid = fopen('motor_cable_4_20mA.pgf', 'w');
lab = {'50 mm apart', '200 mm apart', 'partition'};
for c = 1:3
    fprintf(fid, '%% %s\n\\addplot coordinates {', lab{c});
    fprintf(fid, '(%.3f,%.3f) ', [tu(ix); vplot(c,ix)]);
    fprintf(fid, '};\n');
end
fclose(fid);
fprintf('\npgfplots coordinates written to motor_cable_4_20mA.pgf\n');
