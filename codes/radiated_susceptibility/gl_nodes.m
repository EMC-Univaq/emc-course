function [x, w] = gl_nodes(n)
%GL_NODES  Gauss-Legendre nodes and weights on [-1,1] (Golub-Welsch).
%
%   [X,W] = GL_NODES(N) returns the N nodes X and weights W of the
%   Gauss-Legendre rule, exact for polynomials of degree 2N-1.
%
%   Used by rs_tl_step_fields.m and lightning_induced_rusck.m.

    k  = 1:n-1;
    b  = k./sqrt(4*k.^2 - 1);
    [V, D] = eig(diag(b,1) + diag(b,-1));
    [x, i] = sort(diag(D));
    w = 2*V(1,i).'.^2;
end
