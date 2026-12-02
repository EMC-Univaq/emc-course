function B = pq_flat_B(x0, y0, s, I)
%PQ_FLAT_B  R.m.s. flux density of a flat three-phase set of line currents.
%
%   B = PQ_FLAT_B(X0, Y0, S, I) returns the r.m.s. magnitude [T] of the flux
%   density at (X0, Y0) of three infinite parallel conductors at (-S, 0),
%   (0, 0) and (S, 0) carrying a balanced positive-sequence set of r.m.s.
%   value I, phases a, b, c from left to right.
    mu0 = 4e-7*pi;
    xk = [-s 0 s];  Ik = I*exp(-1i*[0 2*pi/3 -2*pi/3]);
    Bx = 0;  By = 0;
    for k = 1:3
        dx = x0 - xk(k);  dy = y0;  r2 = dx^2 + dy^2;
        Bx = Bx - mu0/(2*pi)*Ik(k)*dy/r2;
        By = By + mu0/(2*pi)*Ik(k)*dx/r2;
    end
    B = sqrt(abs(Bx)^2 + abs(By)^2);
end
