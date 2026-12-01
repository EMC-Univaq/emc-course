function d = pdepth(f, g, mu)
%PDEPTH  Penetration depth of the field in a conductor.
%
%   D = PDEPTH(F,G,MU) returns the penetration (skin) depth
%   1/sqrt(pi*F*G*MU) at the frequency F in a conductor of conductivity G
%   and permeability MU.
%
%   Used by shield_transfer_impedance.m, through ZT_TUBE, ZT_BRAID, ZT_TAPE
%   and ZSE.

    d = 1/sqrt(pi*f*g*mu);
end
