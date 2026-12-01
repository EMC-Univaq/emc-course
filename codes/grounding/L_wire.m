function L = L_wire(l, r)
%L_WIRE  Partial self-inductance of a straight round wire.
%
%   L = L_WIRE(L,R) returns, in henry, the partial
%   self-inductance of a straight round conductor of
%   length L and radius R, far from its return:
%
%       L = mu0*l/(2*pi)*(log(2*l/r) - 3/4)
%
%   The length is outside the logarithm and the radius
%   inside it, which is why a conductor has about one
%   nanohenry per millimeter whatever its cross-section,
%   and why shortening a bond is worth far more than
%   thickening it.
%
%   See also L_STRAP, GND_IMPEDANCE.

    mu0 = 4*pi*1e-7;
    L = mu0*l/(2*pi).*(log(2*l./r) - 0.75);
end
