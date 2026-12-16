function M = loop_mutual(a1, a2, h)
%LOOP_MUTUAL  Mutual inductance of two coaxial circular loops (Maxwell).
%
%   M = LOOP_MUTUAL(A1,A2,H) returns the mutual inductance [H] of two coaxial
%   single-turn circular loops of radii A1 and A2 [m] at the axial distance
%   H [m]:
%
%     M = mu0 sqrt(a1 a2) [ (2/k - k) K(k) - (2/k) E(k) ],
%     k^2 = 4 a1 a2 / ((a1+a2)^2 + h^2),
%
%   K and E being the complete elliptic integrals of modulus k (ELLIPKE takes
%   the parameter m = k^2).  Multiply by N1*N2 for coils of N1 and N2 turns.
%
%   Used by wpt_road_coil.m.

    mu0 = 4*pi*1e-7;
    m = 4*a1*a2/((a1 + a2)^2 + h^2);  k = sqrt(m);
    [K, E] = ellipke(m);
    M = mu0*sqrt(a1*a2)*((2/k - k)*K - 2/k*E);
end
