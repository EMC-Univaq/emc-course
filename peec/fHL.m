function v = fHL(x, y, z)
%FHL  Primitive function of the Hoer-Love sextuple
%   integral.
%
%   V = FHL(X,Y,Z) evaluates, element by element, the
%   primitive whose alternating sum over the 64 corner
%   combinations gives the partial inductance of two
%   parallel bars (vectorized, with guards for the
%   singular limits of the log/atan terms, see LOGTERM
%   and ATANTERM). Used by LP_HOERLOVE.

rho = sqrt(x.^2 + y.^2 + z.^2);
v   = (x.^4 + y.^4 + z.^4 ...
       - 3*(x.^2.*y.^2 + y.^2.*z.^2 + z.^2.*x.^2)) ...
      .*rho/60;
v   = v + logterm(x, y, z, rho) ...
        + logterm(y, x, z, rho) ...
        + logterm(z, x, y, rho);
% the three terms are, in order,
%   -(x*y*z^3/6)*atan(x*y/(z*rho)),
%   -(x*y^3*z/6)*atan(x*z/(y*rho)),
%   -(x^3*y*z/6)*atan(y*z/(x*rho))
v   = v + atanterm(z, x, y, rho) ...
        + atanterm(y, x, z, rho) ...
        + atanterm(x, y, z, rho);
end
