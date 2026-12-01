function B = Bseries(x, y, an, bn, S)
%BSERIES  Flux density of a series of circular harmonics outside a shield.
%
%   B = BSERIES(X,Y,AN,BN,S) returns the r.m.s. resultant of the magnetic
%   flux density, sqrt(|Bx|^2 + |By|^2), at the points (X,Y) for the vector
%   potential
%
%       A_z(r,th) = sum_n r^(-n)/S(n) *
%                   [ AN(n) exp(j n th) + BN(n) exp(-j n th) ]
%
%   AN and BN being the multipole coefficients of the sources and S the
%   shielding factors of the harmonics n = 1, 2, ..., numel(AN). With S
%   equal to one for every harmonic the field is the one of the sources in
%   free space.
%
%   Used by cylindrical_shield_trefoil.m.
%
%   See also SHELL_FACTOR, BFILAMENTS.

    r  = hypot(x,y);  th = atan2(y,x);  n = (1:numel(an)).';
    Br = zeros(size(x));  Bt = zeros(size(x));
    for k = 1:numel(an)
      nk = n(k);  A = an(k)/S(k);  Bk = bn(k)/S(k);
      Br = Br + r.^(-nk-1).*( 1i*nk*A*exp(1i*nk*th) - 1i*nk*Bk*exp(-1i*nk*th) );
      Bt = Bt + nk*r.^(-nk-1).*( A*exp(1i*nk*th) + Bk*exp(-1i*nk*th) );
    end
    B = sqrt(abs(Br).^2 + abs(Bt).^2);      % rms resultant (Br,Bt is a rotation of Bx,By)
end
