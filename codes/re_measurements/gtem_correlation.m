% gtem_correlation.m
% A small equipment measured in a GTEM cell: from the three voltages read at
% the port to the field that an open-area test site would give, and the power
% that the same cell needs to produce a test field.
%
% Emission.  The equipment is turned to three orthogonal orientations and the
% receiver reads V1, V2, V3 (r.m.s.) at the port of the cell.  A current
% element of moment m = I*ell aligned with the TEM field of the cell behaves as
% a shunt current source m*e0y/sqrt(Zc) feeding the two directions of the line
% in parallel, so the voltage at the port is
%
%   V = m*e0y*sqrt(Zc)/2,   hence   m = 2*S/(e0y*sqrt(Zc)),
%   S = sqrt(V1^2 + V2^2 + V3^2),
%
% e0y = E_y/sqrt(P) being the field factor of the cell at the position of the
% equipment.  The dipole of moment m placed at the height ht above a perfect
% ground plane, observed at the distance d by an antenna scanned in height
% between 1 and 4 m, gives
%
%   E_max = g_max * eta0*beta0*m/(4*pi) = g_max * eta0*beta0*S/(2*pi*e0y*sqrt(Zc)),
%
% which is equation (A.7) of IEC 61000-4-20:2022; g_max is the maximum over the
% scan of the two-ray factor, (A.8).  The standard writes the same result as
% E_max = g_max*sqrt(3*eta0*P0/(4*pi)) with P0 = eta0*beta0^2*S^2/(3*pi*e0y^2*Zc),
% which with r.m.s. readings is one half of the power radiated by the dipole:
% the script prints both.
%
% Immunity.  The same field factor gives the forward power for a test field,
% P = (E/e0y)^2, compared here with an anechoic and a reverberation chamber.
%
% Runs under Octave and Matlab.

clear; close all;

c0   = 299792458;
eta0 = 4e-7*pi*c0;

% ---------------- the cell at the position of the equipment
a  = 1.00;                  % width of the outer conductor [m]
h  = 0.50;                  % septum to floor [m]
w  = 0.65;                  % width of the septum [m]
Zc = 50;                    % characteristic impedance [ohm]
y  = h/4;                   % height of the centre of the equipment [m]
g  = (a - w)/2;

n   = (1:2:399)'; M = n*pi/a;                 % series (A.5), on the axis x = 0
e0y = (4/a)*sqrt(Zc)*sum(cosh(M*y)./sinh(M*h).*sin(M*a/2).*besselj(0,M*g));
fprintf('field factor e0y = %.2f sqrt(ohm)/m at y = h/4 (E_y h/V = %.3f)\n', ...
        e0y, e0y*h/sqrt(Zc));

% ---------------- emission: three orientations
f    = 200e6;               % frequency [Hz]
VdB  = [40 35 30];          % readings in the three orientations [dBuV]
ht   = 0.8;                 % height of the equipment on the open site [m]
hr   = linspace(1, 4, 3001);% height scan of the receiving antenna [m]

b0 = 2*pi*f/c0;                               % beta0
V  = 10.^((VdB - 120)/20);
S  = sqrt(sum(V.^2));
mo = 2*S/(e0y*sqrt(Zc));                      % equivalent dipole moment [A m]
Pr = eta0*b0^2*mo^2/(6*pi);                   % power it radiates in free space
P0 = eta0*b0^2*S^2/(3*pi*e0y^2*Zc);           % P0 of the standard, (A.1)
fprintf('\nS = %.1f uV (%.2f dBuV), beta0 = %.3f rad/m\n', S*1e6, 20*log10(S*1e6), b0);
fprintf('equivalent dipole: m = %.3g A m, radiating %.3g W (%.1f dBm)\n', ...
        mo, Pr, 10*log10(Pr*1e3));
fprintf('P0 of the standard = %.3g W, one half of it\n', P0);

for d = [10 3]
  r1 = sqrt(d^2 + (hr - ht).^2);
  r2 = sqrt(d^2 + (hr + ht).^2);
  [gh, ih] = max(abs(exp(-1i*b0*r1)./r1 - exp(-1i*b0*r2)./r2));
  [gv, iv] = max(abs(d^2*exp(-1i*b0*r1)./r1.^3 + d^2*exp(-1i*b0*r2)./r2.^3));
  gm   = max(gh, gv);
  Emax = gm*eta0*b0*S/(2*pi*e0y*sqrt(Zc));              % (A.7)
  Estd = gm*sqrt(3*eta0*P0/(4*pi));                     % (A.6)
  fprintf('d = %2d m: g_max*d = %.2f dB (horizontal, antenna at %.2f m), %.2f dB (vertical, at %.2f m)\n', ...
          d, 20*log10(gh*d), hr(ih), 20*log10(gv*d), hr(iv));
  fprintf('          free space %.1f dBuV/m; over the ground plane E_max = %.1f dBuV/m [(A.6): %.1f]\n', ...
          20*log10(eta0*b0*S/(2*pi*e0y*sqrt(Zc))/d*1e6), 20*log10(Emax*1e6), 20*log10(Estd*1e6));
end

% ---------------- immunity: power for a test field
E = 10;                                       % test field [V/m]
P = (E/e0y)^2;
fprintf('\n%g V/m at the equipment: V = %.2f V, P = %.2f W (%.2f W for 1.8 E)\n', ...
        E, E*sqrt(Zc)/e0y, P, 1.8^2*P);
fprintf('  with E = V/h one would have said %.2f W\n', (E*h)^2/Zc);
fprintf('  TEM cell with h = 0.30 m, mid-height:      %.2f W\n', (E*0.30)^2/Zc);
fprintf('  anechoic chamber, gain 10, 3 m:            %.2f W\n', (E*3)^2/(30*10));
Q = 2000; Vol = 3*2.4*4; lam = c0/1e9;        % reverberation chamber of the chapter
fprintf('  reverberation chamber, Q = 2000, 1 GHz:    %.3f W\n', E^2*2*pi*Vol/(eta0*Q*lam));
