function P = p_rect(Wi, Li, Wj, Lj, dW, dL, c, epsr)
%P_RECT  Coefficient of potential between two zero-thickness rectangles
%        lying on parallel planes (the self term is a degenerate case).
%
%   P = P_RECT(Wi,Li,Wj,Lj,dW,dL,C,EPSR) returns the coefficient of
%   potential [1/F]
%
%       P_ij = 1/(4*pi*eps) * 1/(Ai*Aj) * int_Si int_Sj 1/|r-r'| dS' dS
%
%   between rectangle i (sides Wi along x, Li along y, centre at the
%   origin of the plane z = 0) and rectangle j (sides Wj, Lj, centre at
%   (dW,dL) of the plane z = C), both embedded in a homogeneous medium
%   of relative permittivity EPSR (default 1).
%
%   The quadruple integral is evaluated in closed form as an alternating
%   sum of the single primitive F(a,b,c) of F_PRIM over the 4x4
%   combinations of the corner-to-corner offsets. Setting
%
%       Wj = Wi, Lj = Li, dW = dL = C = 0
%
%   returns the SELF coefficient of potential of the rectangle, so one
%   routine covers the self term, the mutual term between coplanar
%   rectangles (C = 0) and the mutual term between rectangles on
%   parallel planes.
%
%   All arguments may be arrays of compatible sizes (implicit expansion
%   is used), which makes the assembly of a full P matrix a single call.
%
%   Examples
%       % self coefficient of potential of a 1 mm square patch [1/F]
%       p_rect(1e-3,1e-3,1e-3,1e-3,0,0,0)
%
%       % the same patch and a coplanar copy 3 mm away along x
%       p_rect(1e-3,1e-3,1e-3,1e-3,3e-3,0,0)
%
%   Companion code for "Teaching Capacitance Extraction with PEEC",
%   submitted to IEEE Transactions on Education.

if nargin < 8 || isempty(epsr), epsr = 1; end
eps0 = 8.8541878128e-12;                 % vacuum permittivity [F/m]

% Corner-to-corner offsets and their signs. They follow from
%   int_a^b int_c^d g(x'-x) dx' dx = G(d-a) - G(d-b) - G(c-a) + G(c-b)
% applied twice, once along x and once along y.
a = {dW - Wi/2 - Wj/2, dW + Wi/2 - Wj/2, dW + Wi/2 + Wj/2, dW - Wi/2 + Wj/2};
b = {dL - Li/2 - Lj/2, dL + Li/2 - Lj/2, dL + Li/2 + Lj/2, dL - Li/2 + Lj/2};
s = [1, -1, 1, -1];                      % (-1)^(k+1)

I = 0;
for k = 1:4
    for m = 1:4
        I = I + s(k)*s(m)*f_prim(a{k}, b{m}, c);
    end
end

P = I./(4*pi*eps0*epsr*Wi.*Li.*Wj.*Lj);
end

% =====================================================================
function F = f_prim(a, b, c)
%F_PRIM  Fourth primitive of the Coulomb kernel, such that
%        d^4 F/(da^2 db^2) = 1/sqrt(a^2+b^2+c^2).
rho = sqrt(a.^2 + b.^2 + c.^2);

% bring every argument to the common (expanded) size
a = a + 0*rho;   b = b + 0*rho;   c = c + 0*rho;

F = -(a.^2 + b.^2 - 2*c.^2)/6 .* rho;

% The two logarithmic terms. Their coefficient vanishes together with
% the argument of the logarithm whenever a rectangle degenerates, so the
% terms are evaluated only where they can contribute.
ca = (b.^2 - c.^2)/2 .* a;
m  = ca ~= 0;
F(m) = F(m) + ca(m).*log_apr(a(m), b(m), c(m), rho(m));

cb = (a.^2 - c.^2)/2 .* b;
m  = cb ~= 0;
F(m) = F(m) + cb(m).*log_apr(b(m), a(m), c(m), rho(m));

% The arctangent term is identically zero for coplanar rectangles
% (c = 0) and whenever a or b vanishes.
m = (c ~= 0) & (a ~= 0) & (b ~= 0);
F(m) = F(m) - a(m).*b(m).*c(m).*atan(a(m).*b(m)./(rho(m).*c(m)));
end

% =====================================================================
function y = log_apr(u, v, c, rho)
%LOG_APR  log(u+rho) evaluated without catastrophic cancellation.
%   For u < 0 the sum u+rho is the difference of two nearly equal
%   numbers and loses accuracy exactly when the two rectangles are
%   close, which is the regime of interest. The identity
%       u + rho = (v^2+c^2)/(rho-u)
%   is algebraically equivalent and numerically stable.
y   = zeros(size(u));
pos = u >= 0;
y(pos)  = log(u(pos) + rho(pos));
neg = ~pos;
y(neg)  = log(v(neg).^2 + c(neg).^2) - log(rho(neg) - u(neg));
end
