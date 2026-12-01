function [Em, hm] = scanmax(f, d, pol, hr, ht, ell, I, c0, eta0)
%SCANMAX  Maximum over a height scan of the field of a dipole above a plane.
%
%   [EM,HM] = SCANMAX(F,D,POL,HR,HT,ELL,I,C0,ETA0) returns the largest
%   electric field EM [V/m] that a receiving antenna scanned over the
%   heights HR reads at the horizontal distance D from a Hertzian dipole of
%   length ELL and current I, placed at the height HT above a perfectly
%   conducting plane and radiating at the frequency F, and the height HM at
%   which the maximum is found. The plane is replaced by the image of the
%   source, so that with
%
%       r1 = sqrt(D^2 + (HR-HT)^2),   r2 = sqrt(D^2 + (HR+HT)^2)
%
%   the field is
%
%       K    *|exp(-j*b*r1)/r1   - exp(-j*b*r2)/r2  |    if POL = 'H'
%       K*D^2*|exp(-j*b*r1)/r1^3 + exp(-j*b*r2)/r2^3|    otherwise (vertical)
%
%   with b = 2*pi*F/C0 and K = ETA0*b*ELL*I/(4*pi); C0 and ETA0 are the
%   speed of light and the wave impedance of vacuum. In the vertical case
%   the factor D/r_i enters twice: once as the sin(theta_i) of the dipole
%   field, once because a vertical antenna reads only the vertical
%   component of a field that is normal to its own ray.
%
%   Used by distance_ratio_3_10.m.

    b  = 2*pi*f/c0;
    K  = eta0*b*ell*I/(4*pi);
    r1 = sqrt(d^2 + (hr-ht).^2);
    r2 = sqrt(d^2 + (hr+ht).^2);
    if pol == 'H'
      Ee = K  *abs(exp(-1i*b*r1)./r1   - exp(-1i*b*r2)./r2  );
    else
      Ee = K*d^2*abs(exp(-1i*b*r1)./r1.^3 + exp(-1i*b*r2)./r2.^3);
    end
    [Em, k] = max(Ee);
    hm = hr(k);
end
