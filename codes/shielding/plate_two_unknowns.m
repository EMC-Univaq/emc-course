function [Is, Dj, xc, dx] = plate_two_unknowns(mur, sig, N, wp, t, ys, xk, yk, Ik, f)
%PLATE_TWO_UNKNOWNS  Currents and carried flux of a thin flat plate.
%
%   [IS,DJ,XC,DX] = PLATE_TWO_UNKNOWNS(MUR,SIG,N,WP,T,YS,XK,YK,IK,F) solves
%   the two-unknown model of a flat plate of width WP, thickness T,
%   relative permeability MUR and conductivity SIG, lying at the height YS,
%   excited at the frequency F by the filaments at (XK,YK) carrying the
%   current phasors IK.  The plate is divided into N strips of width DX
%   centred at XC; on each strip the unknowns are the current IS = K*DX
%   [A] (a single layer of current, which makes H_x jump) and the jump DJ
%   [Wb/m] of the vector potential across the plate (a double layer, the
%   flux carried along the plate):
%
%     A+- = Abar +- D/2,         dA/dy|+- = dAbar/dy -+ mu0 K/2
%     Abar(x)    = A0 - mu0/(2 pi) Int K ln|x-x'| dx'
%     dAbar/dy   = dA0/dy + 1/(2 pi) f.p.Int D/(x-x')^2 dx'
%
%   Across the thickness psi = A + C obeys psi'' = m^2 psi, m = sqrt(j w mu
%   sig), and the two faces are linked by the matrix of a uniform line,
%
%     [psi+ ; psi'+] = [cosh(m t), sinh(m t)/m ; m sinh(m t), cosh(m t)] [psi- ; psi'-]
%
%   with psi' = (mu/mu0) dA/dy (continuity of H_x).  With the zero-net-current
%   constraint this is a system of 2N+1 equations in K, D and the constant C.
%   The integrals over a strip are in closed form:
%
%     G_ij = F(xi-a_j) - F(xi-b_j),  F(u) = u ln|u| - u
%     W_ij = 1/(2 pi) [1/(xi-b_j) - 1/(xi-a_j)]
%
%   For a non-magnetic plate thin compared with the skin depth D is negligible
%   and the result coincides with PLATE_CURRENTS.
%
%   Used by open_shield_flat_line.m.
%
%   See also PLATE_CURRENTS, PLATE_FIELD.

    mu0 = 4*pi*1e-7;  w = 2*pi*f;  mu = mu0*mur;
    dx = wp/N;  xc = (-wp/2 + dx/2) + dx*(0:N-1);  xc = xc(:);
    a = xc - dx/2;  b = xc + dx/2;
    m = sqrt(1i*w*mu*sig);  ch = cosh(m*t);  sh = sinh(m*t);  r = mur;
    Fu = @(u) u.*log(abs(u) + (u == 0)) - u;
    G = Fu(xc - a.') - Fu(xc - b.');
    W = (1/(2*pi))*(1./(xc - b.') - 1./(xc - a.'));
    A0 = zeros(N,1);  A0y = zeros(N,1);
    for k = 1:numel(Ik)
        A0  = A0  - mu0*Ik(k)/(2*pi)*log(hypot(xc - xk(k), ys - yk(k)));
        A0y = A0y - mu0*Ik(k)/(2*pi)*(ys - yk(k))./((xc - xk(k)).^2 + (ys - yk(k))^2);
    end
    E = eye(N);  one = ones(N,1);  zer = zeros(N,1);
    % each face quantity as  MK*K + MD*D + MC*C + c0
    At = {-mu0/(2*pi)*G,  0.5*E, one, A0};
    Ab = {-mu0/(2*pi)*G, -0.5*E, one, A0};
    Pt = {r*(-mu0/2)*E, r*W, zer, r*A0y};
    Pb = {r*( mu0/2)*E, r*W, zer, r*A0y};
    e1 = cell(1,4);  e2 = cell(1,4);
    for q = 1:4
        e1{q} = At{q} - ch*Ab{q} - sh/m*Pb{q};
        e2{q} = Pt{q} - m*sh*Ab{q} - ch*Pb{q};
    end
    Mx  = zeros(2*N+1);  rhs = zeros(2*N+1,1);
    Mx(1:N,     :) = [e1{1}, e1{2}, e1{3}];  rhs(1:N)     = -e1{4};
    Mx(N+1:2*N, :) = [e2{1}, e2{2}, e2{3}];  rhs(N+1:2*N) = -e2{4};
    Mx(2*N+1, 1:N) = dx;
    % equilibration: the columns of K, D and C and the two families of rows
    % differ by many orders of magnitude
    cs = 1./max(abs(Mx), [], 1);  Ms = Mx.*cs;
    rs = 1./max(abs(Ms), [], 2);
    sol = ((rs.*Ms)\(rs.*rhs)).*cs.';
    Is = sol(1:N)*dx;  Dj = sol(N+1:2*N);
end
