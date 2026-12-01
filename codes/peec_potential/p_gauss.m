function P = p_gauss(Wi, Li, Wj, Lj, dW, dL, c, n)
%P_GAUSS  Coefficient of potential between two
%         rectangles by brute-force 4-D Gauss-Legendre
%         quadrature.
%
%   P = P_GAUSS(Wi,Li,Wj,Lj,dW,dL,C,N) evaluates with
%   N x N Gauss-Legendre nodes on each panel the same
%   double surface integral that P_RECT computes in
%   closed form, for the same arguments (rectangle i:
%   sides Wi, Li, centre at the origin of z = 0;
%   rectangle j: sides Wj, Lj, centre at (dW,dL) of the
%   plane z = C; vacuum). It returns P in [1/F]. It is
%   accurate only when the two panels do not touch,
%   which is why the validation table of
%   example1_potential_coefficients.m avoids contacting
%   panels.
%
%   Companion code for "Teaching Capacitance Extraction
%   with PEEC", submitted to IEEE Transactions on
%   Education.

eps0 = 8.8541878128e-12;
[x, wq] = gauss_legendre(n);
xi = x*Wi/2;        wxi = wq*Wi/2;
yi = x*Li/2;        wyi = wq*Li/2;
xj = dW + x*Wj/2;   wxj = wq*Wj/2;
yj = dL + x*Lj/2;   wyj = wq*Lj/2;

I = 0;
for p = 1:n
    for q = 1:n
        R = sqrt((xi(p)-xj).^2 + (yi(q)-yj.').^2 ...
                 + c^2);
        I = I + wxi(p)*wyi(q)* ...
            sum(sum((wxj.*wyj.')./R));
    end
end
P = I/(4*pi*eps0*Wi*Li*Wj*Lj);
end
