function Z = Zt_tape(f, R0, D, a, alt, gcu, mu0)
%ZT_TAPE  Transfer impedance per unit length of a helically wound tape shield.
%
%   Z = ZT_TAPE(F,R0,D,A,ALT,GCU,MU0) returns, in ohm/m, the transfer
%   impedance at the frequency F of a shield of radius A made of a tape of
%   thickness D wound with the spiral angle ALT [rad]; R0 is the d.c.
%   resistance per unit length of the tube of the same radius and
%   thickness:
%
%       Zt' = R0*u/sinh(u)
%             + R0*( u/tanh(u) + j*(D/delta)^2*A/D )*tan(ALT)^2,
%       u = (1+j)*D/delta,
%
%   delta being the penetration depth in the conductor of conductivity GCU
%   and permeability MU0. The second term, due to the circumferential
%   component of the current that follows the spiral, contains the transfer
%   inductance MU0*tan(ALT)^2/(4*pi) of the tape.
%
%   Used by shield_transfer_impedance.m.
%
%   See also ZT_TUBE, ZT_BRAID, PDEPTH.

    d = pdepth(f, gcu, mu0);  u = (1+1i)*D/d;  t2 = tan(alt)^2;
    Z = R0*u/sinh(u) + R0*(u/tanh(u) + 1i*(D/d)^2*a/D)*t2;
end
