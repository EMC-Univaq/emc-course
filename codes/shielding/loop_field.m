function [Brho, Bz] = loop_field(a, z0, I, rho, z)
%LOOP_FIELD  Flux density of a circular loop, exact (elliptic integrals).
%
%   [BRHO,BZ] = LOOP_FIELD(A,Z0,I,RHO,Z) returns the radial and axial
%   components [T] of the flux density at the points (RHO,Z) produced by a
%   circular loop of radius A [m] in the plane z = Z0, carrying the current
%   I [A] (a phasor is allowed). RHO must be > 0.
%
%   Used by wpt_road_coil.m.

    mu0 = 4*pi*1e-7;
    zz = z - z0;  Q = (a + rho).^2 + zz.^2;
    m  = 4*a*rho./Q;
    [K, E] = ellipke(m);
    den = (a - rho).^2 + zz.^2;
    Bz   = mu0*I./(2*pi*sqrt(Q)) .* (K + (a^2 - rho.^2 - zz.^2)./den .* E);
    Brho = mu0*I./(2*pi*sqrt(Q)) .* (zz./rho) .* (-K + (a^2 + rho.^2 + zz.^2)./den .* E);
end
