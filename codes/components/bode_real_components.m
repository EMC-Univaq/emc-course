% bode_real_components.m
%
% Equivalent impedance of the three real passive components of Chapter 3,
% computed from the equivalent circuits of Figs. 3.x (circ_eq_resist,
% circ_eq_cond, circ_eq_indutt) and from the lead parameters (3.1.1):
%
%   resistor   Z_R = j w L_t + R/(1 + j w R C_e),      C_e = C_p + C_t
%   capacitor  Z_C = R_s + j (w L_t - 1/(w C))
%   inductor   Z_L = R_w (1 + j w L/R_w)/(1 - w^2 L C_p + j w R_w C_p)
%
% The script prints the corner frequencies and the characteristic values that
% the text of the chapter quotes, and writes the pgfplots coordinate blocks of
% Figs. Bode_resist, Bode_condens and Bode_indutt into ./figdata/.
%
% Requires grid_around.m and dump_coords.m.
% Runs under Octave and under Matlab.

clear
clc

mu0  = 4*pi*1e-7;
eps0 = 8.8541878e-12;

% ---- component data (the same as in the figures of the notes) -------------
R    = 1e5;      Cp_R = 1.12e-12;          % resistor
C    = 470e-12;  Rs_C = 0.8e-3;            % capacitor
L    = 1.2e-6;   Rw_L = 1e-3; Cp_L = 1.7e-12;   % inductor

% ---- leads: 1 cm long, 0.24 mm radius, 8 mm apart ------------------------
l = 1e-2;  r0 = 0.24e-3;  d = 8e-3;
Lt = mu0*l/pi*log(d/r0);
Ct = pi*eps0*l/log(d/r0);

fmin = 1e2;  fmax = 1e10;

Ce   = Cp_R + Ct;
f1_R = 1/(2*pi*R*Ce);
f2_R = 1/(2*pi*sqrt(Lt*Ce));
f0_C = 1/(2*pi*sqrt(Lt*C));
f1_L = Rw_L/(2*pi*L);
f2_L = 1/(2*pi*sqrt(L*Cp_L));

fprintf('--- leads ---------------------------------------------------\n');
fprintf('L_t = %.4g H  (%.1f nH)   C_t = %.4g F  (%.3f pF)\n', Lt, Lt*1e9, Ct, Ct*1e12);
fprintf('--- resistor ------------------------------------------------\n');
fprintf('C_e = C_p + C_t = %.4f pF\n', Ce*1e12);
fprintf('f_1 = 1/(2 pi R C_e)      = %.4g Hz  (%.2f MHz)\n', f1_R, f1_R/1e6);
fprintf('f_2 = 1/(2 pi sqrt(Lt Ce))= %.4g Hz  (%.3f GHz)\n', f2_R, f2_R/1e9);
fprintf('|Z_R| at the corner (asymptotic) = sqrt(Lt/Ce) = %.4g ohm\n', sqrt(Lt/Ce));
fprintf('minimum of |Z_R| = R/(1+(w2 R Ce)^2) = %.4g ohm\n', ...
       R/(1+(2*pi*f2_R*R*Ce)^2));
fprintf('a 100 ohm resistor on the same leads: f_1 = %.4g Hz (%.2f GHz)\n', ...
       1/(2*pi*100*Ce), 1/(2*pi*100*Ce)/1e9);
fprintf('--- capacitor -----------------------------------------------\n');
fprintf('C = %.4g F, R_s (ESR) = %.4g ohm, L_t (ESL) = %.4g H\n', C, Rs_C, Lt);
fprintf('SRF f_0 = 1/(2 pi sqrt(Lt C)) = %.4g Hz (%.2f MHz), |Z_C| = ESR = %.4g ohm\n', ...
       f0_C, f0_C/1e6, Rs_C);
fprintf('asymptotic value at the corner = sqrt(Lt/C) = %.4g ohm\n', sqrt(Lt/C));
fprintf('--- inductor ------------------------------------------------\n');
fprintf('L = %.4g H, R_w = %.4g ohm, C_p = %.4g F\n', L, Rw_L, Cp_L);
fprintf('f_1 = R_w/(2 pi L)        = %.4g Hz\n', f1_L);
fprintf('f_2 = 1/(2 pi sqrt(L Cp)) = %.4g Hz (%.1f MHz)\n', f2_L, f2_L/1e6);
fprintf('peak of |Z_L| = L/(R_w C_p) = %.4g ohm\n', L/(Rw_L*Cp_L));
fprintf('asymptotic value at the corner = sqrt(L/Cp) = %.4g ohm\n', sqrt(L/Cp_L));

% ---- frequency grid: log-spaced, refined around each resonance -----------
f_R = grid_around(fmin, fmax, f2_R, 161, 45);
f_C = grid_around(fmin, fmax, f0_C, 161, 45);
f_L = grid_around(fmin, fmax, f2_L, 161, 45);

wR = 2*pi*f_R;  wC = 2*pi*f_C;  wL = 2*pi*f_L;

Z_R = 1i*wR*Lt + R./(1 + 1i*wR*R*Ce);
Z_C = Rs_C + 1i*(wC*Lt - 1./(wC*C));
Z_L = Rw_L*(1 + 1i*wL*L/Rw_L)./(1 - (wL.^2)*L*Cp_L + 1i*wL*Cp_L*Rw_L);

% ---- writing of the pgfplots coordinate blocks --------------------------
outdir = 'figdata';
if ~exist(outdir, 'dir'), mkdir(outdir); end

dump_coords([outdir '/ZR_mag.txt'],   f_R, abs(Z_R), 6);
dump_coords([outdir '/ZR_pha.txt'],   f_R, angle(Z_R)*180/pi, 6);
dump_coords([outdir '/ZC_mag.txt'],   f_C, abs(Z_C), 6);
dump_coords([outdir '/ZC_pha.txt'],   f_C, angle(Z_C)*180/pi, 6);
dump_coords([outdir '/ZL_mag.txt'],   f_L, abs(Z_L), 6);
dump_coords([outdir '/ZL_pha.txt'],   f_L, angle(Z_L)*180/pi, 6);

% asymptotic approximations: straight segments on a log-log plane, hence a
% handful of breakpoints is enough
dump_coords([outdir '/ZR_mag_as.txt'], [fmin f1_R f2_R fmax], ...
     [R R sqrt(Lt/Ce) 2*pi*fmax*Lt], 6);
dump_coords([outdir '/ZC_mag_as.txt'], [fmin f0_C fmax], ...
     [1/(2*pi*fmin*C) sqrt(Lt/C) 2*pi*fmax*Lt], 6);
dump_coords([outdir '/ZL_mag_as.txt'], [fmin f1_L f2_L fmax], ...
     [Rw_L Rw_L sqrt(L/Cp_L) 1/(2*pi*fmax*Cp_L)], 6);

% ideal components: also straight lines on a log-log plane
dump_coords([outdir '/ZR_mag_id.txt'], [fmin fmax], [R R], 6);
dump_coords([outdir '/ZC_mag_id.txt'], [fmin fmax], [1/(2*pi*fmin*C) 1/(2*pi*fmax*C)], 6);
dump_coords([outdir '/ZL_mag_id.txt'], [fmin fmax], [2*pi*fmin*L 2*pi*fmax*L], 6);

fprintf('\ncoordinate blocks written in %s\n', outdir);
