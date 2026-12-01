function [V1, V2, I1, I2, X] = mtl_terminals(f, th, ps, E0, h, z, ell, Lp, Cp, Z1, Z2, c0, gt, zg)
%MTL_TERMINALS  Terminal voltages of a multiconductor line above the ground
%   illuminated by a plane wave with vertical polarization.
%
%   [V1,V2,I1,I2,X] = MTL_TERMINALS(F,TH,PS,E0,H,Z,ELL,LP,CP,Z1,Z2,C0,GT,ZG)
%   returns the vectors of the conductor-to-ground voltages V1 at x = 0 and
%   V2 at x = ELL, and of the currents I1 and I2 (oriented along +x), of a
%   line of N conductors at the common height H and at the transverse
%   positions Z (vector of length N), with the per-unit-length matrices LP
%   and CP of the lossless line above a perfect ground. The line is closed
%   on the impedance matrices Z1 at x = 0 and Z2 at x = ELL, so that
%   V1 = -Z1*I1 and V2 = Z2*I2.
%
%   The incident field is a TM (vertical polarization) plane wave of
%   amplitude E0 at the frequency F, from the elevation TH and the azimuth
%   PS (radians; TH = 0, PS = 0 is the wave grazing the ground and
%   travelling along the line), plus the wave reflected by the ground.
%   GT is the ground conductivity: GT = Inf is a perfectly conducting
%   ground (reflection coefficient 1); for a finite GT the reflection
%   coefficient is that of a good conductor and, if ZG is true (default),
%   the earth-return impedance of the complex depth p is added to the
%   series impedance matrix, self and mutual terms.
%
%   The line is solved with the scattered-voltage formulation: the
%   distributed source of conductor j is the tangential incident field at
%   the conductor, Ex(x,H,z_j), which over a perfect ground is the
%   difference Ex(x,H,z_j) - Ex(x,0,z_j) because the second term is zero;
%   the incident voltages Vi = -int_0^H Ey dy enter through the
%   terminations. The lumped sources follow from the modal decomposition
%   of Z'Y' and the closed-form integrals of KERNEL.
%
%   X returns the reflection coefficient Gv, the source amplitudes a (at
%   x = 0), the incident voltages Vi (at x = 0), the lumped sources Vs and
%   Is, the modal propagation constants g, the modal matrix M and the
%   series impedance matrix Zp.
%
%   Used by three_phase_line_coupling.m.
%
%   See also KERNEL.

    if nargin < 13, gt = Inf; end
    if nargin < 14, zg = true; end
    mu0  = 4*pi*1e-7;  eps0 = 1/(mu0*c0^2);
    w = 2*pi*f;  b = w/c0;  st = sin(th);  ct = cos(th);
    z = z(:);  n = numel(z);
    kx = b*ct*cos(ps);  kz = b*ct*sin(ps);
    ph = exp(-1i*kz*z);                     % transverse phase of each conductor

    if isinf(gt)
      Gv = 1;
    else
      er = gt/(1i*w*eps0);  q = sqrt(er - ct^2);
      Gv = (er*st - q)/(er*st + q);         % vertical polarization, good conductor
    end

    % tangential field at the conductors and incident voltages, at x = 0
    a = E0*st*cos(ps)*(exp(1i*b*h*st) - Gv*exp(-1i*b*h*st))*ph;
    if abs(st) < 1e-12
      Vi = -E0*ct*h*(1 + Gv)*ph;
    else
      Vi = -E0*ct*((exp(1i*b*h*st) - 1) + Gv*(1 - exp(-1i*b*h*st)))/(1i*b*st)*ph;
    end

    Zp = 1i*w*Lp;  Yp = 1i*w*Cp;
    if ~isinf(gt) && zg
      p = 1/sqrt(1i*w*gt*mu0);              % complex depth
      [Zj, Zi] = meshgrid(z, z);  dz = Zi - Zj;
      G = log(sqrt((2*h + 2*p)^2 + dz.^2)./sqrt((2*h)^2 + dz.^2));
      Zp = Zp + 1i*w*mu0/(2*pi)*G;          % earth-return impedance
    end

    % modal decomposition: the functions used below are even in g, so the
    % sign that sqrt gives to the propagation constants does not matter
    [M, G2] = eig(Zp*Yp);  g = sqrt(diag(G2));
    Kc = zeros(n,1);  Ks = zeros(n,1);
    for k = 1:n
      Kc(k) = kernel(g(k), kx, ell, 'c');
      Ks(k) = kernel(g(k), kx, ell, 's');
    end
    am = M\a;
    Vs = M*(Kc.*am);                        % int D(ell-x) Es(x) dx
    Is = -Yp*(M*((Ks./g).*am));             % -int C(ell-x) Es(x) dx

    D  = M*diag(cosh(g*ell))/M;
    Sg = M*diag(sinh(g*ell)./g)/M;
    B  = Sg*Zp;  C = Yp*Sg;  A = Yp*D/Yp;

    % chain relation in scattered voltages, Vs1 = V1 - Vi(0), with
    % V1 = -Z1*I1 and V2 = Z2*I2
    Vil = Vi*exp(-1i*kx*ell);
    I1 = ((-D*Z1 - B) - Z2*(C*Z1 + A)) \ (-(-D*Vi + Vs + Vil) + Z2*(C*Vi + Is));
    V1 = -Z1*I1;
    V2 = D*(V1 - Vi) - B*I1 + Vs + Vil;
    I2 = -C*(V1 - Vi) + A*I1 + Is;

    X = struct('Gv', Gv, 'a', a, 'Vi', Vi, 'Vs', Vs, 'Is', Is, 'g', g, 'M', M, 'Zp', Zp);
end
