function L = L_strap(l, w, t)
%L_STRAP  Partial self-inductance of a flat strap.
%
%   L = L_STRAP(L,W,T) returns, in henry, the partial
%   self-inductance of a straight strap of length L,
%   width W and thickness T:
%
%     L = mu0*l/(2*pi)*(log(2*l/(w+t)) + 1/2
%         + 0.2235*(w+t)/l)
%
%   (form given in Terman's Radio Engineers' Handbook of
%   the formula of Rosa and Grover for a rectangular bar,
%   valid for l >> w + t).
%
%   See also L_WIRE, GND_IMPEDANCE.

    mu0 = 4*pi*1e-7;
    L = mu0*l/(2*pi).*(log(2*l./(w + t)) + 0.5 ...
        + 0.2235*(w + t)./l);
end
