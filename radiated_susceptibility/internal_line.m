function [Vi1, Vi2] = internal_line(f, xs, Esx, Jsx, L, Lpi, Cpi, ZL)
%INTERNAL_LINE  Voltages at the ends of the inner line of a shielded cable.
%
%   [VI1,VI2] = INTERNAL_LINE(F,XS,ESX,JSX,L,LPI,CPI,ZL) returns the
%   voltages VI1 at x = 0 and VI2 at x = L of the internal line of a
%   shielded cable of length L, formed by the inner conductor and by the
%   shield, of per-unit-length inductance LPI and capacitance CPI and
%   closed on ZL at both ends, at the frequency F.
%
%   The line is excited by the distributed sources sampled at the
%   abscissae XS: the longitudinal voltage source ESX = Zt'*Is(x) [V/m]
%   and the transverse current source JSX = -Yt'*Vs(x) [A/m], Is and Vs
%   being the current and the voltage of the shield given by
%   EXTERNAL_LINE. The integrals that reduce them to lumped sources are
%   computed by the trapezoidal rule.
%
%   Used by shield_transfer_impedance.m.
%
%   See also EXTERNAL_LINE, ZT_TUBE, ZT_BRAID, ZT_TAPE.

    w = 2*pi*f;  Zp = 1i*w*Lpi;  Yp = 1i*w*Cpi;
    gam = sqrt(Zp*Yp);  Zc = sqrt(Zp/Yp);  Yc = 1/Zc;
    ch = cosh(gam*(L-xs));  sh = sinh(gam*(L-xs));
    Vs = trapz(xs, ch.*Esx - Zc*sh.*Jsx);
    Is = trapz(xs, -Yc*sh.*Esx + ch.*Jsx);
    A = cosh(gam*L);  B = Zc*sinh(gam*L);  C = Yc*sinh(gam*L);  Y = 1/ZL;
    Vi1 = (Is - Y*Vs)/(Y*A + Y*B*Y + C + A*Y);  Vi2 = (A + B*Y)*Vi1 + Vs;
end
