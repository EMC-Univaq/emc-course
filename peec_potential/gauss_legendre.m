function [x, w] = gauss_legendre(n)
%GAUSS_LEGENDRE  Nodes and weights of the N-point
%                Gauss-Legendre rule on [-1,1].
%
%   [X,W] = GAUSS_LEGENDRE(N) returns the N nodes X
%   (ascending) and weights W, both column vectors,
%   computed with the Golub-Welsch algorithm
%   (eigenvalues of the Jacobi matrix). Used by
%   P_GAUSS.
%
%   Companion code for "Teaching Capacitance Extraction
%   with PEEC", submitted to IEEE Transactions on
%   Education.

k = 1:n-1;
b = k./sqrt(4*k.^2 - 1);
[V, D] = eig(diag(b,1) + diag(b,-1));
[x, idx] = sort(diag(D));
w = 2*V(1,idx).'.^2;
x = x(:);  w = w(:);
end
