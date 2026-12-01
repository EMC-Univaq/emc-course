function v = tl_bounce(t, vs, Zc, TD, RS, RL, where, nterms)
%TL_BOUNCE  Voltage at one end of a lossless line by the lattice diagram.
%
%   V = TL_BOUNCE(T, VS, ZC, TD, RS, RL, WHERE) returns, at the instants T,
%   the voltage at the load end (WHERE = 'L') or at the source end
%   (WHERE = '0') of a lossless line of characteristic impedance ZC and
%   one-way delay TD. The line is fed by a source of e.m.f. VS, a function
%   handle that must return zero for negative arguments, with internal
%   resistance RS, and is closed on the resistance RL (Inf for an open end).
%
%   The result is the sum of the successive reflections,
%
%       v(L,t) = Zc/(Zc+RS)*(1+gL)*sum_k (gS*gL)^k * vs(t-(2k+1)*TD)
%       v(0,t) = Zc/(Zc+RS)*[vs(t) + (1+gS)*gL*sum_k (gS*gL)^k * vs(t-(2k+2)*TD)]
%
%   with gS = (RS-Zc)/(RS+Zc) and gL = (RL-Zc)/(RL+Zc).
%
%   V = TL_BOUNCE(..., NTERMS) uses NTERMS reflections instead of 200.
%
%   See also TL_FDTD, TL_STEP_RESPONSE, TL_SURGE.

    if nargin < 8
        nterms = 200;
    end
    gS = (RS - Zc)/(RS + Zc);
    if isinf(RL)
        gL = 1;
    else
        gL = (RL - Zc)/(RL + Zc);
    end
    a = Zc/(Zc + RS);
    if strcmp(where, 'L')
        v = zeros(size(t));
    else
        v = a*vs(t);
    end
    for k = 0:nterms-1
        w = a*(gS*gL)^k;
        if strcmp(where, 'L')
            v = v + w*(1 + gL)*vs(t - (2*k + 1)*TD);
        else
            v = v + w*(1 + gS)*gL*vs(t - (2*k + 2)*TD);
        end
    end
end
