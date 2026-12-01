function tt = atanterm(wv, u, v, rho)
%ATANTERM  Arctangent term of the Hoer-Love primitive.
%
%   TT = ATANTERM(WV,U,V,RHO) returns, element by
%   element,
%     -(u*v*wv^3/6) * atan(u*v/(wv*rho)),
%   where WV is the "cubed" variable and RHO =
%   sqrt(u^2 + v^2 + wv^2), and 0 where WV = 0. Used by
%   FHL.

tt = zeros(size(rho));
m  = wv ~= 0;
tt(m) = -(u(m).*v(m).*wv(m).^3/6) ...
        .*atan(u(m).*v(m)./(wv(m).*rho(m)));
end
