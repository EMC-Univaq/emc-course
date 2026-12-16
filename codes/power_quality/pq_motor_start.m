% pq_motor_start.m
%
% Voltage dip caused by the direct-on-line start of a 250 kW cage induction
% motor fed from the substation of pq_substation.m (chapter on low-frequency
% disturbances, Exercise "voltage dip at the start of a motor").
%
% Per-phase circuit, all impedances referred to the low-voltage side:
%
%   network up to the busbar  Zn = R_T + j(X_T + U^2/S_kMV)
%   cable                     Zc = (r + jx) l / nc
%   motor at standstill       Zm = (Up/Ist)(cos phi_st + j sin phi_st)
%
%   I = Up/(Zn+Zc+Zm),  U_bus = Up - Zn I,  U_m = Zm I,  T = T_st (U_m/Up)^2
%
% The script compares the exact divider with the approximate formula of the
% chapter, dU = dIp R + dIq X, fed with the catalogue current and with the
% actual one, gives the dip at the 20 kV busbar, and compares direct-on-line
% starting, star-delta starting, a soft starter that limits the current to
% three times the rated current, and a variable-speed drive.
%
% Requires: nothing.
%
% Runs under Octave and Matlab.

clear; close all;

% ---- data -------------------------------------------------------------------
U    = 400;  Up = U/sqrt(3);         % [V]
SkMV = 500e6;                        % short-circuit power of the MV network [VA]
Sn   = 630e3;  uk = 0.06;  Pk = 6.5e3;   % transformer
Pn   = 250e3;  eta = 0.955;  pfn = 0.88; % motor rating
kst  = 7;  pfst = 0.30;  Tst = 2.0;      % locked rotor: I/In, cos phi, T/Tn
nc   = 2;  rc = 0.150;  xc = 0.080;  lc = 0.100;   % cable: per phase, ohm/km, km
TL   = 0.15;                         % load torque of the pump at low speed, per unit

% ---- impedances (a) ----------------------------------------------------------
ZT  = uk*U^2/Sn;  RT = Pk*U^2/Sn^2;  XT = sqrt(ZT^2 - RT^2);
Zn  = RT + 1i*(XT + U^2/SkMV);
Zc  = (rc + 1i*xc)*lc/nc;
In  = Pn/(sqrt(3)*U*eta*pfn);  Ist = kst*In;
Zm  = Up/Ist*(pfst + 1i*sqrt(1 - pfst^2));
fprintf('transformer RT = %.3f mohm, XT = %.3f mohm\n', 1e3*RT, 1e3*XT);
fprintf('network     Zn = %.3f %+.3fj mohm\n', 1e3*real(Zn), 1e3*imag(Zn));
fprintf('cable       Zc = %.3f %+.3fj mohm\n', 1e3*real(Zc), 1e3*imag(Zc));
fprintf('motor       In = %.1f A, Ist = %.0f A, Zm = %.2f %+.2fj mohm\n\n', ...
        In, Ist, 1e3*real(Zm), 1e3*imag(Zm));

% ---- direct on line (b) -----------------------------------------------------
Zt  = Zn + Zc + Zm;
I   = Up/Zt;  Ubus = Up - Zn*I;  Um = Zm*I;
fprintf('total impedance %.2f %+.2fj mohm\n', 1e3*real(Zt), 1e3*imag(Zt));
fprintf('starting current %.0f A (%.3f of Ist)\n', abs(I), abs(I)/Ist);
fprintf('busbar voltage %.1f V (%.1f %%), motor voltage %.1f V (%.1f %%)\n', ...
        abs(Ubus), 100*abs(Ubus)/Up, abs(Um), 100*abs(Um)/Up);
fprintf('starting torque %.2f Tn\n\n', Tst*(abs(Um)/Up)^2);

% ---- approximate formula (c) -------------------------------------------------
sphi = sqrt(1 - pfst^2);
dU   = @(Ia) (Ia*pfst*real(Zn) + Ia*sphi*imag(Zn))/Up;
fprintf('approximate dip at the busbar: with Ist %.1f %%, with I %.1f %%; exact %.1f %%\n', ...
        100*dU(Ist), 100*dU(abs(I)), 100*(1 - abs(Ubus)/Up));
fprintf('dip at the 20 kV busbar %.2f %%\n\n', 100*abs(I)*sphi*(U^2/SkMV)/Up);

% ---- starting methods (e) ----------------------------------------------------
% star-delta: Z_Y = 3 Zm
IY = Up/(Zn + Zc + 3*Zm);  UbY = Up - Zn*IY;  UmY = 3*Zm*IY;
% soft starter: line current limited to 3 In at the power factor at standstill
Ilim = 3*In*exp(-1i*acos(pfst));  UbS = Up - Zn*Ilim;
% drive: 1.1 In at cos phi = 0.95
Idr  = 1.1*In*exp(-1i*acos(0.95));  UbD = Up - Zn*Idr;

fprintf('%-16s %10s %10s %10s %10s\n', 'method', 'I [A]', 'bus [%]', 'motor [%]', 'T/Tn');
fprintf('%-16s %10.0f %10.1f %10.1f %10.2f\n', 'direct on line', abs(I), ...
        100*abs(Ubus)/Up, 100*abs(Um)/Up, Tst*(abs(Um)/Up)^2);
fprintf('%-16s %10.0f %10.1f %10.1f %10.2f\n', 'star-delta', abs(IY), ...
        100*abs(UbY)/Up, 100*abs(UmY)/Up, Tst/3*(abs(UmY)/Up)^2);
fprintf('%-16s %10.0f %10.1f %10.1f %10.2f\n', 'soft starter', abs(Ilim), ...
        100*abs(UbS)/Up, 100*abs(Ilim)/Ist, Tst*(abs(Ilim)/Ist)^2);
fprintf('%-16s %10.0f %10.1f %10s %10s\n', 'drive', abs(Idr), ...
        100*abs(UbD)/Up, 'drive', 'drive');
fprintf('(the pump needs %.2f Tn at low speed; a dip by EN 50160 is a residual voltage below 90 %%)\n', TL);
