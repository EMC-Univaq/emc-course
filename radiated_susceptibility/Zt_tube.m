function Z = Zt_tube(f, R0, D, gcu, mu0)
%ZT_TUBE  Transfer impedance per unit length of a continuous tubular shield.
%
%   Z = ZT_TUBE(F,R0,D,GCU,MU0) returns, in ohm/m, the transfer impedance
%   at the frequency F of a solid tubular shield of d.c. resistance R0 per
%   unit length and wall thickness D (Schelkunoff),
%
%       Zt' = R0*u/sinh(u),   u = (1+j)*D/delta,
%
%   delta being the penetration depth in the conductor of conductivity GCU
%   and permeability MU0.
%
%   Used by shield_transfer_impedance.m.
%
%   See also ZT_BRAID, ZT_TAPE, PDEPTH.

    u = (1+1i)*D/pdepth(f, gcu, mu0);  Z = R0*u/sinh(u);
end
