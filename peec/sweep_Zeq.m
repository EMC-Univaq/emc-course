function [Zeq, Ic] = sweep_Zeq(Rv, Lp, f)
%SWEEP_ZEQ  Equivalent impedance of cells in parallel
%   versus frequency.
%
%   [ZEQ,IC] = SWEEP_ZEQ(RV,LP,F) returns the equivalent
%   impedance ZEQ [Ohm] (same size as F) of the cells
%   with DC resistances RV and partial-inductance matrix
%   LP at the frequencies F [Hz], and the cell currents
%   IC at the last frequency for V = 1 V. All the cells
%   are in parallel and share the same voltage V = 1 V,
%   hence  Yeq = sum_ij inv(Z)_ij = 1'*(Z\1)  (one
%   linear solve per frequency instead of a full matrix
%   inversion). Used by Zint_rect_graded_mesh.m.

N   = numel(Rv);
one = ones(N, 1);
Zeq = zeros(size(f));
for k = 1:numel(f)
    Zm  = diag(Rv) + 1i*2*pi*f(k)*Lp;
    x   = Zm\one;              % cell currents, V = 1 V
    Zeq(k) = 1/sum(x);
    % currents at fmax (for the |J| plot)
    if k == numel(f), Ic = x; end
end
end
