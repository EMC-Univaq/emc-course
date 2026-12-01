function e = uniform_edges(a, n)
%UNIFORM_EDGES  Panel edges of a uniform mesh of the
%               segment [-a/2, a/2].
%
%   E = UNIFORM_EDGES(A,N) returns the row vector of the
%   N+1 equispaced panel edges on [-A/2, A/2], i.e. N
%   panels of width A/N. Used by example2_square_plate.m
%   to build the tensor-product mesh of a square plate
%   of side A.
%
%   Companion code for "Teaching Capacitance Extraction
%   with PEEC", submitted to IEEE Transactions on
%   Education.

e = linspace(-a/2, a/2, n+1);
end
