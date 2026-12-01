function [Rv, Lp] = assemble_RLp(msh, len, gamma, mu0)
%ASSEMBLE_RLP  DC resistances and partial-inductance
%   matrix of the cells of a conductor.
%
%   [RV,LP] = ASSEMBLE_RLP(MSH,LEN,GAMMA,MU0) returns,
%   for the cells MSH of BUILD_CELLS (bars of length
%   LEN, conductivity GAMMA, permeability MU0), the
%   column RV of DC resistances [Ohm] and the full,
%   symmetric N-by-N partial-inductance matrix LP [H].
%   The computation is vectorized over all N^2 cell
%   pairs; the Hoer-Love formula (LP_HOERLOVE) gives
%   both self and mutual terms. Used by
%   Zint_rect_graded_mesh.m.

N  = msh.N;
Rv = len./(gamma*msh.dy.*msh.dz);
[I, J] = ndgrid(1:N, 1:N);
a  = msh.dy(I(:));  b = msh.dz(I(:));
c  = msh.dy(J(:));  d = msh.dz(J(:));
E  = msh.y0(J(:)) - msh.y0(I(:));
P  = msh.z0(J(:)) - msh.z0(I(:));
Lp = Lp_HoerLove(a, b, c, d, E, P, len, mu0);
Lp = reshape(Lp, N, N);
Lp = (Lp + Lp')/2;                   % enforce symmetry
end
