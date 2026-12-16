function B = slab_infinite_B(mur, sig, t, ys, xk, Ik, f, x, y)
%SLAB_INFINITE_B  Flux density above an infinite slab, exact (spectral).
%
%   B = SLAB_INFINITE_B(MUR,SIG,T,YS,XK,IK,F,X,Y) returns the r.m.s.
%   resultant flux density at the point (X,Y), above an infinite slab of
%   thickness T, relative permeability MUR and conductivity SIG, centred at
%   the height YS, produced by filaments at (XK,0) carrying the phasors IK.
%   Each spatial harmonic exp(-k y) cos(k x) of the source is transmitted
%   by the factor T(k), from the continuity of A and of (1/mu) dA/dy on the
%   two faces of the slab, where A'' = (k^2 + j w mu sig) A:
%
%     Bx = -mu0/(2 pi) sum I Int T(k) exp(-k y) cos(k(x-xk)) dk
%     By =  mu0/(2 pi) sum I Int T(k) exp(-k y) sin(k(x-xk)) dk
%
%   Used by open_shield_flat_line.m.

    mu0 = 4*pi*1e-7;  w = 2*pi*f;
    Bx = 0;  By = 0;
    for q = 1:numel(Ik)
        fc = @(k) arrayfun(@(kk) Tk(kk)*exp(-kk*y)*cos(kk*(x - xk(q))), k);
        fs = @(k) arrayfun(@(kk) Tk(kk)*exp(-kk*y)*sin(kk*(x - xk(q))), k);
        Bx = Bx - mu0*Ik(q)/(2*pi)*integral(fc, 1e-9, 60, 'RelTol', 1e-9, 'AbsTol', 1e-12);
        By = By + mu0*Ik(q)/(2*pi)*integral(fs, 1e-9, 60, 'RelTol', 1e-9, 'AbsTol', 1e-12);
    end
    B = sqrt(abs(Bx)^2 + abs(By)^2);

    function T = Tk(k)
        mu = mu0*mur;  gs = sqrt(k^2 + 1i*w*mu*sig);
        y1 = ys - t/2;  y2 = ys + t/2;  E = exp(-gs*t);
        M = [1, -E, -1, 0; k/mu0, -gs/mu*E, gs/mu, 0; 0, 1, E, -1; 0, gs/mu, -gs/mu*E, k/mu0];
        r = [-exp(-k*y1); k*exp(-k*y1)/mu0; 0; 0];
        s = M\r;  T = s(4)*exp(k*y2);
    end
end
