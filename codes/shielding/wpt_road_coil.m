% wpt_road_coil.m
%
% Field of a dynamic wireless charging lane and its shielding (chapter on
% shielding, Exercise "shielding of a wireless power transfer link").
%
% A circular ground coil at the road surface and a coaxial vehicle coil at the
% height h, series compensated at resonance, transfer the power P with equal
% r.m.s. currents in quadrature, P = w M I1 I2.  The script computes
%
%   (a) the mutual inductance (Maxwell's formula, loop_mutual.m), the currents,
%       the moments and the coupling coefficient (self-inductances estimated
%       with mu0 N^2 a (ln(8a/rw) - 2), rw = 2 mm);
%   (b) the field beside the car, as the largest value along a vertical line
%       from the road to 1.5 m, summing exactly the fields of all the turns
%       (loop_field.m), its dipole estimate on the plane of the road, and the
%       distances at which it falls to the ICNIRP 2010 level (27 uT) and to
%       that of Recommendation 1999/519/EC (6.25 uT);
%   (c) the shielding effectiveness of the aluminum floor, an infinite plate
%       in the near field of a magnetic dipole at the distance r,
%       SE = |cosh(m d) + (k + 1/k) sinh(m d)/2|,  k = Z_WH/eta_S, Z_WH = j w mu0 r;
%   (d) a copper ring of radius b laid around the ground coil, closed on itself
%       and with the series capacitor that minimizes the field at 1 m, with the
%       currents of the coils raised to keep the power P.
%
% Requires: loop_mutual.m, loop_field.m, wpt_field_max.m, ring_state.m,
%           wpt_ring_field.m
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

mu0 = 4*pi*1e-7;
f = 85e3;  w = 2*pi*f;  P = 20e3;
g.N1 = 8;   g.a1 = 0.30;            % ground coil
g.N2 = 10;  g.a2 = 0.20;  g.h = 0.20;   % vehicle coil
g.b  = 0.50;  rw = 5e-3;  sigCu = 5.8e7;  % ring: radius, conductor radius
g.zobs = linspace(0, 1.5, 301);     % observation line [m]
dAl = 1e-3;  sigAl = 2.8e7;  rfl = 0.25;  % floor
Bicnirp = 27e-6;  Brec = 6.25e-6;

% ---- (a) coupling and currents ------------------------------------------------
M  = g.N1*g.N2*loop_mutual(g.a1, g.a2, g.h);
I  = sqrt(P/(w*M));
m1 = g.N1*I*pi*g.a1^2;  m2 = g.N2*I*pi*g.a2^2;
rwl = 2e-3;
L1 = mu0*g.N1^2*g.a1*(log(8*g.a1/rwl) - 2);  L2 = mu0*g.N2^2*g.a2*(log(8*g.a2/rwl) - 2);
fprintf('(a) M = %.2f uH, wM = %.3f ohm, k = %.3f (L1 = %.0f uH, L2 = %.0f uH)\n', ...
        1e6*M, w*M, M/sqrt(L1*L2), 1e6*L1, 1e6*L2);
fprintf('    I = %.1f A in each coil; moments %.1f and %.1f A m^2\n', I, m1, m2);
fprintf('    resultant moment, quadrature %.1f A m^2, in phase %.1f A m^2\n\n', ...
        sqrt(m1^2 + m2^2), m1 + m2);

% ---- (b) field beside the car --------------------------------------------------
rr = [0.8 1.0 1.2 1.5];
B0 = wpt_field_max(rr, g, I, -1i*I, 0);
fprintf('(b) field at rho = 0.8, 1.0, 1.2, 1.5 m: %.1f, %.1f, %.1f, %.1f uT\n', 1e6*B0);
fprintf('    dipole at 1 m on the road plane: %.1f uT\n', ...
        1e6*mu0*sqrt(m1^2 + m2^2)/(4*pi*1^3));
d27 = fzero(@(r) wpt_field_max(r, g, I, -1i*I, 0) - Bicnirp, [0.6 3]);
d6  = fzero(@(r) wpt_field_max(r, g, I, -1i*I, 0) - Brec,    [0.6 3]);
fprintf('    distance for 27 uT %.2f m, for 6.25 uT %.2f m\n\n', d27, d6);

% ---- (c) the floor -------------------------------------------------------------
mS   = sqrt(1i*w*mu0*sigAl);  delta = sqrt(2/(w*mu0*sigAl));
etaS = mS/sigAl;  ZW = 1i*w*mu0*rfl;  kk = ZW/etaS;
SE = 20*log10(abs(cosh(mS*dAl) + 0.5*(kk + 1/kk)*sinh(mS*dAl)));
Rd = 20*log10(abs((1 + kk)^2/(4*kk)));  Ad = 8.686*dAl/delta;
fprintf('(c) floor: d/delta = %.2f, R = %.1f dB, A = %.1f dB, SE = %.1f dB\n\n', ...
        dAl/delta, Rd, Ad, SE);

% ---- (d) the ring ----------------------------------------------------------------
Ls  = mu0*g.b*(log(8*g.b/rw) - 2);
dCu = 1/sqrt(pi*f*mu0*sigCu);  Rs = g.b/(rw*dCu*sigCu);
Ms1 = g.N1*loop_mutual(g.b, g.a1, 0);  Ms2 = g.N2*loop_mutual(g.b, g.a2, g.h);
fprintf('(d) ring: Ls = %.2f uH, Rs = %.1f mohm, Ms1 = %.2f uH, Ms2 = %.2f uH\n', ...
        1e6*Ls, 1e3*Rs, 1e6*Ms1, 1e6*Ms2);
% with I1 = I and I2 = -jI everything is proportional to I: the power is
% Re(emf2 conj(I2)) = p1 I^2, emf2 = -jw(M I1 + Ms2 Is), and I = sqrt(P/p1)
ring = @(Cs) ring_state(Cs, w, M, Ms1, Ms2, Ls, Rs, P);
Copt = fminbnd(@(Cs) wpt_ring_field(Cs, 1.0, g, w, M, Ms1, Ms2, Ls, Rs, P), ...
              1.5e-6, 3.5e-6, optimset('TolX', 1e-10));
cases = {'no ring', NaN; 'ring closed', Inf; 'ring with capacitor', Copt};
for c = 1:3
    if c == 1
        s.I1 = I; s.I2 = -1i*I; s.Is = 0; s.Xr = 0;
    else
        s = ring(cases{c,2});
    end
    Bc  = wpt_field_max(rr, g, s.I1, s.I2, s.Is);
    d27 = fzero(@(r) wpt_field_max(r, g, s.I1, s.I2, s.Is) - Bicnirp, [0.6 3]);
    d6  = fzero(@(r) wpt_field_max(r, g, s.I1, s.I2, s.Is) - Brec,    [0.6 3]);
    fprintf('\n%s', cases{c,1});
    if c == 3, fprintf(': Cs = %.2f uF, voltage across it %.0f V', 1e6*Copt, abs(s.Is)/(w*Copt)); end
    fprintf('\n   coil current %.1f A, ring current %.0f A, ring loss %.0f W, reflected reactance %.1f ohm\n', ...
            abs(s.I1), abs(s.Is), Rs*abs(s.Is)^2, s.Xr);
    fprintf('   field at 0.8, 1.0, 1.2, 1.5 m: %.1f, %.1f, %.1f, %.1f uT\n', 1e6*Bc);
    fprintf('   distance for 27 uT %.2f m, for 6.25 uT %.2f m\n', d27, d6);
end
