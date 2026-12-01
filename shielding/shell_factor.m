function S = shell_factor(n, a1, a2, mur, sigma, f)
%SHELL_FACTOR  Shielding factor of a conducting, permeable cylindrical shell.
%
%   S = SHELL_FACTOR(N,A1,A2,MUR,SIGMA,F) returns the complex shielding
%   factor of the N-th circular harmonic of a two-dimensional magneto-
%   quasistatic field produced by sources placed INSIDE a cylindrical shell
%   of inner radius A1, outer radius A2, relative permeability MUR and
%   conductivity SIGMA, at frequency F.
%
%   The factor is defined as the ratio between the vector potential that the
%   same sources would produce outside in free space and the one they produce
%   in the presence of the shell,
%
%       A_out(r,theta) = sum_n ( alpha_n / S_n ) r^(-n) exp(j n theta) ,
%
%   so that S = 1 means no shielding and |S| = 100 means a 40 dB reduction of
%   that harmonic. The solution is the exact one: in the shell the vector
%   potential obeys the modified Bessel equation of order N with
%   gamma = sqrt(j*omega*mu*sigma), and the four constants are fixed by the
%   continuity of A_z and of H_theta = -(1/mu) dA_z/dr at the two surfaces.
%   No thin-wall assumption is made, so the result is valid also when the wall
%   is several skin depths thick, as an iron shield is at 50 Hz.
%
%   With SIGMA = 0 the routine falls back on the magnetostatic solution, in
%   which the shell field is a combination of r^n and r^(-n).
%
%   See also CYLINDRICAL_SHIELD_TREFOIL.

    mu0   = 4*pi*1e-7;
    mu    = mur*mu0;
    omega = 2*pi*f;

    if sigma == 0 || omega == 0
        S = shell_factor_static(n, a1, a2, mur);
        return
    end

    gamma = sqrt(1i*omega*mu*sigma);
    z1 = gamma*a1;   z2 = gamma*a2;

    % Bessel basis in the wall, normalised on the inner surface so that the
    % large exponential factors exp(+-gamma*r) never appear on their own.
    % u(r) = I_n(gamma r)/I_n(gamma a1),  v(r) = K_n(gamma r)/K_n(gamma a1).
    ratI  = @(z) (besseli(n,z,1)/besseli(n,z1,1)) * exp(abs(real(z))-abs(real(z1)));
    ratIp = @(z) (0.5*(besseli(n-1,z,1)+besseli(n+1,z,1))/besseli(n,z1,1)) ...
                 * exp(abs(real(z))-abs(real(z1)));
    ratK  = @(z) (besselk(n,z,1)/besselk(n,z1,1)) * exp(-(z-z1));
    ratKp = @(z) (-0.5*(besselk(n-1,z,1)+besselk(n+1,z,1))/besselk(n,z1,1)) ...
                 * exp(-(z-z1));

    % Unknowns x = [beta ; C ; D ; eps], source amplitude alpha = 1.
    % Region I  (r<a1):  A = alpha*(a2/r)^n + beta*(r/a1)^n
    % Region II (wall):  A = C*u(r) + D*v(r)
    % Region III(r>a2):  A = eps*(a2/r)^n
    alpha = 1;  g = (a2/a1)^n;
    M = zeros(4,4);  b = zeros(4,1);

    % A continuous at a1
    M(1,1) =  1;                       % beta
    M(1,2) = -ratI(z1);                % C
    M(1,3) = -ratK(z1);                % D
    b(1)   = -alpha*g;

    % H_theta continuous at a1:  -(1/mu0)dA/dr |_I = -(1/mu)dA/dr |_II
    % dA_I/dr at a1 = (n/a1)*(-alpha*g + beta)
    M(2,1) =  (n/a1)/mu0;
    M(2,2) = -gamma*ratIp(z1)/mu;
    M(2,3) = -gamma*ratKp(z1)/mu;
    b(2)   =  (n/a1)*alpha*g/mu0;

    % A continuous at a2
    M(3,2) =  ratI(z2);
    M(3,3) =  ratK(z2);
    M(3,4) = -1;                       % eps*(a2/a2)^n = eps
    b(3)   =  0;

    % H_theta continuous at a2;  dA_III/dr at a2 = -n*eps/a2
    M(4,2) =  gamma*ratIp(z2)/mu;
    M(4,3) =  gamma*ratKp(z2)/mu;
    M(4,4) =  (n/a2)/mu0;
    b(4)   =  0;

    x = M\b;
    S = alpha/x(4);
end

function S = shell_factor_static(n, a1, a2, mur)
%   Magnetostatic limit: in the wall A = C*(r/a1)^n + D*(a1/r)^n.
    mu0 = 4*pi*1e-7;  mu = mur*mu0;  alpha = 1;  g = (a2/a1)^n;
    q1 = 1; q2 = (a2/a1)^n;                    % (r/a1)^n at a1, a2
    p1 = 1; p2 = (a1/a2)^n;                    % (a1/r)^n at a1, a2
    M = zeros(4,4); b = zeros(4,1);
    M(1,1) = 1;  M(1,2) = -q1; M(1,3) = -p1;            b(1) = -alpha*g;
    M(2,1) = (n/a1)/mu0; M(2,2) = -(n/a1)*q1/mu; M(2,3) = (n/a1)*p1/mu;
                                                        b(2) = (n/a1)*alpha*g/mu0;
    M(3,2) = q2; M(3,3) = p2; M(3,4) = -1;              b(3) = 0;
    M(4,2) = (n/a2)*q2/mu; M(4,3) = -(n/a2)*p2/mu; M(4,4) = (n/a2)/mu0;
                                                        b(4) = 0;
    x = M\b;  S = alpha/x(4);
end
