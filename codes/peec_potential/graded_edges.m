function e = graded_edges(a, n)
%GRADED_EDGES  Panel edges of a mesh of [-a/2, a/2]
%              refined towards both ends.
%
%   E = GRADED_EDGES(A,N) returns the row vector of the
%   N+1 panel edges x_k = -(A/2) cos(pi k/N), k = 0..N
%   (Chebyshev-Gauss-Lobatto distribution). Near the
%   edges the panel width shrinks as 1/N^2, which is
%   exactly what the 1/sqrt(distance) singularity of
%   the charge density needs. Any other clustering rule
%   (geometric, tanh, ...) works as well: the point is
%   to put the unknowns where the charge is. Used by
%   example2_square_plate.m.
%
%   Companion code for "Teaching Capacitance Extraction
%   with PEEC", submitted to IEEE Transactions on
%   Education.

k = 0:n;
e = -(a/2)*cos(pi*k/n);
end
