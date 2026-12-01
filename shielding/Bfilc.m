function [Bxc, Byc] = Bfilc(x, y, xk, yk, Ik)
%BFILC  Complex components of the flux density of parallel line currents.
%
%   [BXC,BYC] = BFILC(X,Y,XK,YK,IK) returns the phasors of the two
%   components of the magnetic flux density at the points (X,Y) produced
%   in free space by the straight, parallel and infinitely long filaments
%   placed at (XK,YK) and carrying the current phasors IK. BFILAMENTS
%   returns the resultant of the same field.
%
%   Used by open_shield_flat_line.m.
%
%   See also BFILAMENTS, PLATE_CURRENTS.

    mu0 = 4*pi*1e-7;  Bxc = zeros(size(x));  Byc = zeros(size(x));
    for k = 1:numel(Ik)
      dx = x-xk(k);  dy = y-yk(k);  r2 = dx.^2+dy.^2;
      Bxc = Bxc - mu0*Ik(k)/(2*pi)*dy./r2;
      Byc = Byc + mu0*Ik(k)/(2*pi)*dx./r2;
    end
end
