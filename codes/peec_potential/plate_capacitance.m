function [C, kappa, q, xc, yc, w, l] = ...
    plate_capacitance(ex, ey)
%PLATE_CAPACITANCE  Capacitance to infinity of a flat
%                   plate meshed by a tensor product of
%                   panel edges.
%
%   [C,KAPPA,Q,XC,YC,W,L] = PLATE_CAPACITANCE(EX,EY)
%   meshes a zero-thickness plate in the plane z = 0
%   with the panels bounded by the edge vectors EX
%   (along x) and EY (along y), assembles the matrix P
%   with P_MATRIX_PLANAR and holds the plate at
%   V = 1 V. It returns
%     C      capacitance to infinity [F],
%     KAPPA  condition number of P,
%     Q      panel charges at V = 1 V [C] (column),
%     XC,YC  panel centres [m] (columns),
%     W,L    panel sides along x and y [m] (columns).
%   Used by example2_square_plate.m.
%
%   Companion code for "Teaching Capacitance Extraction
%   with PEEC", submitted to IEEE Transactions on
%   Education.

w1 = diff(ex(:)).';   x1 = (ex(1:end-1)+ex(2:end))/2;
l1 = diff(ey(:)).';   y1 = (ey(1:end-1)+ey(2:end))/2;

[X, Y] = ndgrid(x1, y1);
[W, L] = ndgrid(w1, l1);
xc = X(:);  yc = Y(:);  w = W(:);  l = L(:);
zc = zeros(size(xc));

P = p_matrix_planar(xc, yc, zc, w, l);

% All panels belong to the same conductor: A is a
% column of ones and C = A' * P^(-1) * A collapses to
% the scalar below. The plate is held at V = 1 V, so q
% is directly the charge distribution at that
% potential.
q     = P\ones(numel(xc),1);
C     = sum(q);
kappa = cond(P);
end
