function Z = Zt_braid(f, R0, dw, Mp, gcu, mu0)
%ZT_BRAID  Transfer impedance per unit length of a braided shield.
%
%   Z = ZT_BRAID(F,R0,DW,MP,GCU,MU0) returns, in ohm/m, the transfer
%   impedance at the frequency F of a braid of d.c. resistance R0 per unit
%   length made of filaments of diameter DW,
%
%       Zt' = R0*u/sinh(u) + j*2*pi*F*MP,   u = (1+j)*DW/delta,
%
%   the first term being the diffusion through the filaments and MP the
%   inductance per unit length of the holes of the braid; delta is the
%   penetration depth in the conductor of conductivity GCU and
%   permeability MU0.
%
%   Used by shield_transfer_impedance.m.
%
%   See also ZT_TUBE, ZT_TAPE, PDEPTH.

    u = (1+1i)*dw/pdepth(f, gcu, mu0);  Z = R0*u/sinh(u) + 1i*2*pi*f*Mp;
end
