function [V1, V2, Vs, Is] = terminals(f, th, ps, pol, E0, h, L, Lp, Cp, Z1, Z2, c0)
%TERMINALS  Terminal voltages of a line above a plane excited by a plane wave.
%
%   [V1,V2,VS,IS] = TERMINALS(F,TH,PS,POL,E0,H,L,LP,CP,Z1,Z2,C0) returns
%   the voltages V1 at x = 0 and V2 at x = L of a lossless line of length
%   L, per-unit-length inductance LP and capacitance CP, closed on Z1 at
%   x = 0 and on Z2 at x = L and excited by the distributed sources that
%   SOURCES computes for the arguments F, TH, PS, POL, E0, H and C0.
%
%   The distributed sources are first reduced to the lumped sources VS
%   (longitudinal) and IS (transverse) of the chain-parameter
%   representation of the excited line, which are returned as well.
%
%   Used by line_field_coupling.m.
%
%   See also SOURCES, KERNEL.

    w = 2*pi*f;  Zp = 1i*w*Lp;  Yp = 1i*w*Cp;
    gam = sqrt(Zp*Yp);  Zc = sqrt(Zp/Yp);  Yc = 1/Zc;
    [AE, AV, kx] = sources(f, th, ps, pol, E0, h, c0);
    Ic = kernel(gam, kx, L, 'c');  Isn = kernel(gam, kx, L, 's');
    Vs = AE*Ic - Zc*(Yp*AV)*Isn;            % lumped longitudinal source
    Is = -Yc*AE*Isn + (Yp*AV)*Ic;           % lumped transverse source
    A = cosh(gam*L);  B = Zc*sinh(gam*L);  C = Yc*sinh(gam*L);
    Y1 = 1/Z1;  Y2 = 1/Z2;
    V1 = (Is - Y2*Vs)/(Y2*A + Y2*B*Y1 + C + A*Y1);
    V2 = (A + B*Y1)*V1 + Vs;
end
