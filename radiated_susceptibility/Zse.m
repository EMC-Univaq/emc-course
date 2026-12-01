function Z = Zse(f, b1, D, gcu, mu0)
%ZSE  Impedance per unit length of the wall of a tubular shield.
%
%   Z = ZSE(F,B1,D,GCU,MU0) returns, in ohm/m, the impedance that the wall
%   of a tubular shield of outer radius B1 and thickness D adds in series
%   to the line formed by the shield and the ground plane,
%
%       Zse' = u/tanh(u)/(2*pi*GCU*B1*D),   u = (1+j)*D/delta,
%
%   delta being the penetration depth in the conductor of conductivity GCU
%   and permeability MU0.
%
%   Used by shield_transfer_impedance.m, through EXTERNAL_LINE.
%
%   See also EXTERNAL_LINE, PDEPTH.

    u = (1+1i)*D/pdepth(f, gcu, mu0);  Z = (1/(2*pi*gcu*b1*D))*u/tanh(u);
end
