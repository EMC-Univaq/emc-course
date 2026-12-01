function tt = logterm(u, p, q, rho)
%LOGTERM  Logarithmic term of the Hoer-Love primitive.
%
%   TT = LOGTERM(U,P,Q,RHO) returns, element by element,
%     (p^2*q^2/4 - p^4/24 - q^4/24)
%       * u * log((u + rho)/sqrt(p^2 + q^2)),
%   with RHO = sqrt(u^2 + p^2 + q^2), and 0 where the
%   term vanishes (p = q = 0, or u = 0). For u < 0 the
%   identity (u + rho) = den^2/(rho - u) is used to
%   avoid the catastrophic cancellation of u + rho when
%   den << |u|. Used by FHL.

den = sqrt(p.^2 + q.^2);
% cf = 0 when p = q = 0
cf  = p.^2.*q.^2/4 - p.^4/24 - q.^4/24;
tt  = zeros(size(rho));
m   = den > 0 & u > 0;
tt(m) = cf(m).*u(m).*log((u(m) + rho(m))./den(m));
m   = den > 0 & u < 0;
tt(m) = cf(m).*u(m).*log(den(m)./(rho(m) - u(m)));
end
