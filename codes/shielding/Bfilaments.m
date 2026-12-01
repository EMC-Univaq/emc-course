function B = Bfilaments(x, y, xk, yk, Ik)
%BFILAMENTS  Flux density of a set of parallel line currents (Biot-Savart).
%
%   B = BFILAMENTS(X,Y,XK,YK,IK) returns the r.m.s. resultant of the
%   magnetic flux density, sqrt(|Bx|^2 + |By|^2), at the points (X,Y)
%   produced in free space by the straight, parallel and infinitely long
%   filaments placed at (XK,YK) and carrying the current phasors IK.
%
%   Used by cylindrical_shield_trefoil.m and open_shield_flat_line.m.
%
%   See also BFILC, BSERIES.

    mu0 = 4*pi*1e-7;  Bx = zeros(size(x));  By = zeros(size(x));
    for k = 1:numel(Ik)
      dx = x-xk(k);  dy = y-yk(k);  r2 = dx.^2+dy.^2;
      Bx = Bx - mu0*Ik(k)/(2*pi)*dy./r2;
      By = By + mu0*Ik(k)/(2*pi)*dx./r2;
    end
    B = sqrt(abs(Bx).^2 + abs(By).^2);
end
