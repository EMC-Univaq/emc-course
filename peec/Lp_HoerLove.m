function Lm = Lp_HoerLove(a, b, c, d, E, P, len, mu0)
%LP_HOERLOVE  Exact partial inductance between two
%   parallel rectangular bars (Hoer & Love, 1965).
%
%   LM = LP_HOERLOVE(A,B,C,D,E,P,LEN,MU0) returns the
%   partial inductance [H] between two bars of common
%   length LEN, both directed along x:
%     bar i: cross section A x B, lower-left corner at
%            (0, 0)
%     bar j: cross section C x D, lower-left corner at
%            (E, P)
%   Self partial inductance: C = A, D = B, E = P = 0.
%   All the inputs may be column vectors (one entry per
%   cell pair). Uses FHL. Used by ASSEMBLE_RLP and by
%   Zint_rect_graded_mesh.m.

q = {E - a, E + c - a, E + c, E};
r = {P - b, P + d - b, P + d, P};
s = {-len, 0, len, 0};
acc = zeros(size(E));
for i = 1:4
    for j = 1:4
        for k = 1:4
            sgn = (-1)^(i + j + k + 1);
            sk  = s{k} + zeros(size(E));
            acc = acc + sgn*fHL(q{i}, r{j}, sk);
        end
    end
end
Lm = mu0/(4*pi)*acc./(a.*b.*c.*d);
end
