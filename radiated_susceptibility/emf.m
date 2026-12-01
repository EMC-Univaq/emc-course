function V = emf(f, sgn, nloop, ls, area, H0, c0, mu0)
%EMF  Open-circuit e.m.f. of a chain of loops in a wave travelling along it.
%
%   V = EMF(F,SGN,NLOOP,LS,AREA,H0,C0,MU0) returns the magnitude, in volts,
%   of the open-circuit electromotive force induced at the frequency F in a
%   cascade of NLOOP loops of length LS by a plane wave of magnetic field
%   H0 travelling along the cascade (end-fire incidence). The contribution
%   of the k-th loop, k = 0, 1, ..., is taken with the sign SGN^k: SGN = +1
%   gives the untwisted pair, all the loops being in the same sense, and
%   SGN = -1 the twisted pair, whose loops alternate.
%
%   AREA is the width of the loops, that is the area per unit length (the
%   separation of the two wires for the differential mode, the height
%   above the plane for the common mode); C0 and MU0 are the speed of
%   light and the permeability of vacuum.
%
%   Used by twisted_pair_pickup.m.

    w = 2*pi*f;  b = w/c0;  S = 0;
    for k = 0:nloop-1
      I = (exp(-1i*b*k*ls) - exp(-1i*b*(k+1)*ls))/(1i*b);
      S = S + sgn^k*I;
    end
    V = abs(w*mu0*H0*area*S);
end
