function [Vx, Ix] = external_line(f, xs, Z1, Z2, E0, h, L, Lpe, Cpe, b1, D, gcu, mu0, c0)
%EXTERNAL_LINE  Current and voltage of the shield of an illuminated cable.
%
%   [VX,IX] = EXTERNAL_LINE(F,XS,Z1,Z2,E0,H,L,LPE,CPE,B1,D,GCU,MU0,C0)
%   returns, at the abscissae XS, the voltage VX between the shield and the
%   plane and the current IX on the shield of a cable of length L at the
%   height H above a perfectly conducting plane. The external line, formed
%   by the outer surface of the shield and by the plane, has per-unit-length
%   inductance LPE and capacitance CPE, to which the impedance of the
%   shield wall (outer radius B1, thickness D, conductivity GCU,
%   permeability MU0) is added in series; it is closed on Z1 at x = 0 and
%   on Z2 at x = L.
%
%   The excitation is a plane wave of amplitude E0 and frequency F, with
%   vertical polarization, grazing the plane and travelling along the cable
%   (end-fire incidence, theta = 0, psi = 0). C0 is the speed of light.
%
%   Used by shield_transfer_impedance.m.
%
%   See also INTERNAL_LINE, KERNEL, ZSE.

    w = 2*pi*f;  Zp = 1i*w*Lpe + Zse(f, b1, D, gcu, mu0);  Yp = 1i*w*Cpe;
    gam = sqrt(Zp*Yp);  Zc = sqrt(Zp/Yp);  Yc = 1/Zc;
    b = w/c0;  AE = 1i*2*E0*b*h;  AV = -2*E0*h;  kx = b;  Js = Yp*AV;
    Vs = AE*kernel(gam,kx,L,'c') - Zc*Js*kernel(gam,kx,L,'s');
    Is = -Yc*AE*kernel(gam,kx,L,'s') + Js*kernel(gam,kx,L,'c');
    A = cosh(gam*L);  B = Zc*sinh(gam*L);  C = Yc*sinh(gam*L);
    Y1 = 1/Z1;  Y2 = 1/Z2;
    V1 = (Is - Y2*Vs)/(Y2*A + Y2*B*Y1 + C + A*Y1);  I1 = -Y1*V1;
    Vx = zeros(size(xs));  Ix = zeros(size(xs));
    for k = 1:length(xs)
      x = xs(k);
      if x > 0
        vs = AE*kernel(gam,kx,x,'c') - Zc*Js*kernel(gam,kx,x,'s');
        is = -Yc*AE*kernel(gam,kx,x,'s') + Js*kernel(gam,kx,x,'c');
      else
        vs = 0;  is = 0;
      end
      Vx(k) = cosh(gam*x)*V1 - Zc*sinh(gam*x)*I1 + vs;
      Ix(k) = -Yc*sinh(gam*x)*V1 + cosh(gam*x)*I1 + is;
    end
end
