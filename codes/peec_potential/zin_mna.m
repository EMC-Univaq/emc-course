function Zin = zin_mna(m, f)
%ZIN_MNA  Input impedance of a PEEC model by modified nodal analysis.
%
%   ZIN = ZIN_MNA(M,F) solves, at the frequencies F [Hz], the MNA system of
%   Chapter 8 of the notes, with the resistances neglected,
%
%       [ A        s Lp ] [ V ]   [ 0  ]
%       [ s C      -A.' ] [ I ] = [ Is ]
%
%   with a unit current injected at node M.in(1) and extracted at node
%   M.in(2); all the other nodes are left open. ZIN = V(in(1)) - V(in(2)).
%   M is the structure returned by TWO_WIRE_PEEC.

    nb = size(m.Lp, 1);
    nn = size(m.C, 1);
    Is = zeros(nn, 1);
    Is(m.in(1)) =  1;
    Is(m.in(2)) = -1;
    rhs = [zeros(nb, 1); Is];

    Zin = zeros(size(f));
    for k = 1:numel(f)
        s = 1i*2*pi*f(k);
        M = [m.A,   s*m.Lp;
             s*m.C, -m.A.'];
        x = M\rhs;
        Zin(k) = x(m.in(1)) - x(m.in(2));
    end
end
