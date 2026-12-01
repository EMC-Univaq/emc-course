function [Lp, P] = partial_elements_fw(xl, yl, cl, xc, yc, cc, r, f, ng)
%PARTIAL_ELEMENTS_FW  Partial inductances and coefficients of potential of
%                     thin straight wires, static or with retardation.
%
%   [LP,P] = PARTIAL_ELEMENTS_FW(XL,YL,CL,XC,YC,CC,R,F,NG) computes
%
%     Lp(i,j) = mu0/(4 pi) (u_i . u_j) int int exp(-jkR)/R dl_i dl_j
%     P(i,j)  = 1/(4 pi eps0 l_i l_j)   int int exp(-jkR)/R dl_i dl_j
%
%   with k = 2 pi F/c0; F = 0 gives the static partial elements.
%
%   XL, YL  (nb x 2) x and y of the two ends of each inductive cell, one
%           cell per row: [start node, end node];
%   CL      (nb x 1) conductor to which each inductive cell belongs;
%   XC, YC  (nn x 2) the same for the capacitive cells;
%   CC      (nn x 1) conductor of each capacitive cell;
%   R       wire radius, used as reduced-kernel offset for two cells of
%           the same conductor;
%   NG      Gauss-Legendre points per cell (16 gives about 1e-5).
%
%   It calls the two self-contained functions PARTIAL_INDUCTANCES and
%   POTENTIAL_COEFFICIENTS, which hold the two nested for loops.

    Lp = partial_inductances(xl, yl, cl, r, f, ng);
    P  = potential_coefficients(xc, yc, cc, r, f, ng);
end
