function I = wire_int(a1, a2, b1, b2, rho)
%WIRE_INT  Double integral of 1/R between two parallel straight cells.
%
%   I = WIRE_INT(A1,A2,B1,B2,RHO) returns
%
%       int_{a1}^{a2} int_{b1}^{b2} dz dz' / sqrt((z-z')^2 + rho^2)
%
%   for two parallel cells that occupy the intervals [A1,A2] and [B1,B2]
%   of the common axial coordinate, at a distance RHO: the distance between
%   the axes for cells on two different wires, the radius for two cells of
%   the same wire (thin-wire approximation). The cells may be side by side,
%   displaced along the axis or coincident.
%
%   Multiplied by mu0/(4*pi) the integral is the partial inductance of the
%   two cells; divided by 4*pi*eps0*(A2-A1)*(B2-B1) it is their coefficient
%   of potential. Chapter 8 of the notes, exercise on the PEEC model of the
%   two-wire line.
%
%   The arguments can be arrays of the same size.

    F = @(u) u.*asinh(u./rho) - sqrt(u.^2 + rho.^2);
    I = F(a2 - b1) - F(a1 - b1) - F(a2 - b2) + F(a1 - b2);
end
