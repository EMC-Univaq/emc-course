% hmi_panel_esd.m
%
% Electrostatic discharge on the operator panel of a charging column
% (chapter "Electrostatic Discharges", Example "a discharge on the operator
% panel of a charging column").
%
% The discharge strikes the metal bezel of the panel, which is fixed to the
% steel door together with the board of the panel; the board is connected to
% the controller, in the body of the column, by a flat cable. The current
% leaves the door through two paths in parallel: the bond between door and
% frame, and the ground conductor of the flat cable. During the front the
% division is set by the inductances. For three bonds (a green-yellow wire,
% a short braid, two braids at the two hinges) the script computes:
%   - the inductances of the bond and of the ground conductor of the cable,
%   - the share of the current that takes the cable,
%   - the voltage of the door with respect to the frame and the gap that
%     keeps a secondary arc from striking across it,
%   - the voltage induced in the cable by the current of the bond,
%   - the voltage that the current of the ground conductor leaves in series
%     with a signal adjacent to it and with one at the far edge of the cable.
%
% Requires: nothing beyond base Matlab/Octave.
% Runs under Octave and Matlab.

clear; close all;

mu0  = 4*pi*1e-7;
% ---------------- discharge (8 kV contact, Fig. and Exercise of the chapter)
Ipk  = 30;        % first peak [A]
didt = 36e9;      % maximum rate of rise [A/s]
Eair = 30e5;      % strength of air [V/m]
% ---------------- bonds
lw = 0.60;  rw = 0.89e-3;              % green-yellow wire 2.5 mm^2, 60 cm
lb = 0.15;  wb = 20e-3; tb = 2e-3;     % flat braid, 15 cm x 20 mm x 2 mm
db = 0.60;                              % spacing of the two braids [m]
% ---------------- flat cable
lc = 0.40;  rc = 0.19e-3; p = 1.27e-3; % length, radius of a conductor, pitch
nfar = 9;                               % far signal: nine pitches away
dcab = [0.01 0.05 0.05];                % cable-to-bond distance, cases A B C [m]

Lw  = @(l,r) mu0*l/(2*pi)*(log(2*l/r) - 3/4);                     % (gnd_Lwire)
Ls  = @(l,w,t) mu0*l/(2*pi)*(log(2*l/(w+t)) + 1/2 + 0.2235*(w+t)/l); % (gnd_Lstrap)
Mf  = @(l,s) mu0*l/(2*pi)*(log(l/s + sqrt(1+(l/s)^2)) - sqrt(1+(s/l)^2) + s/l); % parallel filaments
Mloop = @(l,d1,d2) mu0*l/(2*pi)*log(d2/d1);                        % (esd_M)

LA = Lw(lw, rw);
LB = Ls(lb, wb, tb);
MBB = Mf(lb, db);
LC = (LB + MBB)/2;
Lg = Lw(lc, rc);
Mn = Mf(lc, p);  Mfar = Mf(lc, nfar*p);
fprintf('L wire = %.1f nH, L braid = %.1f nH, M two braids = %.2f nH, L two braids = %.1f nH\n', ...
        LA*1e9, LB*1e9, MBB*1e9, LC*1e9);
fprintf('L ground conductor of the cable = %.1f nH\n', Lg*1e9);
fprintf('L - M: adjacent signal %.1f nH, far signal %.1f nH\n', (Lg-Mn)*1e9, (Lg-Mfar)*1e9);

Lb   = [LA LB LC];   nm = {'A wire', 'B braid', 'C two braids'};
lpar = [min(lw,lc) min(lb,lc) min(lb,lc)];
fprintf('\n%-13s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s\n', 'case', 'Lbond', 'Leq', ...
        'share', 'Ig pk', 'Vdoor', 'gap', 'Mind', 'Vind', 'Vs adj', 'Vs far');
fprintf('%-13s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s\n', '', '[nH]', '[nH]', ...
        '[%]', '[A]', '[kV]', '[mm]', '[nH]', '[V]', '[V]', '[V]');
for k = 1:3
    Leq  = Lb(k)*Lg/(Lb(k) + Lg);
    sh   = Lb(k)/(Lb(k) + Lg);              % share of the cable, (gnd_divisione) at high f
    Vd   = Leq*didt;
    gap  = Vd/Eair;
    Mi   = Mloop(lpar(k), dcab(k), dcab(k) + p);
    Vi   = Mi*(1 - sh)*didt;
    Vsa  = (Lg - Mn)*sh*didt;
    Vsf  = (Lg - Mfar)*sh*didt;
    fprintf('%-13s %8.1f %8.1f %8.1f %8.1f %8.2f %8.2f %8.2f %8.0f %8.0f %8.0f\n', nm{k}, ...
            Lb(k)*1e9, Leq*1e9, 100*sh, sh*Ipk, Vd/1e3, gap*1e3, Mi*1e9, Vi, Vsa, Vsf);
end
