function [dLp, dP] = retardation_increments(xl, yl, cl, xc, yc, cc, r, f, ng)
%RETARDATION_INCREMENTS  Frequency-dependent part of the retarded partial
%                        elements of thin straight wires, all pairs at once.
%
%   [DLP,DP] = RETARDATION_INCREMENTS(XL,YL,CL,XC,YC,CC,R,F,NG) returns
%
%     dLp(i,j) = mu0/(4 pi) (u_i . u_j) int int (exp(-jkR) - 1)/R dl_i dl_j
%     dP(i,j)  = 1/(4 pi eps0 l_i l_j)   int int (exp(-jkR) - 1)/R dl_i dl_j
%
%   with k = 2 pi F/c0, so that Lp(F) = Lp0 + dLp and P(F) = P0 + dP, where
%   Lp0 and P0 are the static matrices (PARTIAL_ELEMENTS_FW with F = 0).
%   The kernel is the regular part of the split used by GREEN_SEG_INT; here
%   it is integrated with NG Gauss-Legendre points on both cells, for all
%   the pairs of cells at once (one NG x NG loop on matrices), which makes
%   it fast enough to be called at every frequency of an FFT. Six points
%   give an error below 1e-4 of the largest partial element up to 1 GHz
%   for cells of 3 cm.
%
%   Arguments as in PARTIAL_ELEMENTS_FW. (exp(-jx) - 1) is computed as
%   -2j sin(x/2) exp(-jx/2), which keeps its accuracy for small x.
%   Uses GAUSS_LEGENDRE.

    mu0  = 4*pi*1e-7;
    eps0 = 8.8541878128e-12;
    c0   = 1/sqrt(mu0*eps0);
    k    = 2*pi*f/c0;

    [IL, uL, ~]  = dyn_int(xl, yl, cl, r, k, ng);
    dLp = mu0/(4*pi)*(uL*uL.').*IL;

    [IC, ~, lC] = dyn_int(xc, yc, cc, r, k, ng);
    dP  = IC./(4*pi*eps0*(lC*lC.'));
end


function [I, u, len] = dyn_int(xs, ys, cs, r, k, ng)
%DYN_INT  int int (exp(-jkR) - 1)/R over all pairs of cells.
    n   = size(xs, 1);
    dx  = xs(:,2) - xs(:,1);
    dy  = ys(:,2) - ys(:,1);
    len = hypot(dx, dy);
    u   = [dx dy]./len;                    % unit vectors of the cells

    [t, w] = gauss_legendre(ng);
    s  = (t.' + 1)/2;                      % 1 x ng, in [0, 1]
    px = xs(:,1) + dx*s;                   % n x ng Gauss points
    py = ys(:,1) + dy*s;
    W  = len*(w.'/2);                      % n x ng weights
    a2 = r^2*(cs == cs.');                 % reduced kernel, same wire

    I = zeros(n);
    if k == 0, return; end
    for p = 1:ng
        for q = 1:ng
            R = sqrt((px(:,p) - px(:,q).').^2 + (py(:,p) - py(:,q).').^2 + a2);
            G = -2i*sin(k*R/2).*exp(-1i*k*R/2)./R;
            I = I + (W(:,p)*W(:,q).').*G;
        end
    end
end
