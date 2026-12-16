function Lm = Lmat(x, h, r, mu0)
%LMAT  Per-unit-length inductance matrix of wires over a ground plane.
%
%   LM = LMAT(X, H, R, MU0) returns the N-by-N matrix [H/m] of the
%   per-unit-length inductances of N parallel wires above a perfectly
%   conducting plane, which is the reference conductor. Every entry is
%   computed from the images of the wires in the plane (wide-separation
%   approximation, valid for radii small compared with the heights and
%   with the separations):
%
%       l_ii = (mu0/2/pi)*log(2*h_i/r_i)
%       l_ij = (mu0/4/pi)*log( ((xi-xj)^2+(hi+hj)^2) / ((xi-xj)^2+(hi-hj)^2) )
%
%   X     horizontal positions of the wire axes [m], vector of N elements
%   H     heights of the wire axes above the plane [m]
%   R     radii of the wires [m]
%   MU0   permeability of the medium [H/m]
%
%   Used by crosstalk_remedies.m and motor_cable_4_20mA.m.

  n = numel(x); Lm = zeros(n,n);
  for i = 1:n
    Lm(i,i) = mu0/(2*pi)*log(2*h(i)/r(i));
    for j = i+1:n
      num = (x(i)-x(j))^2 + (h(i)+h(j))^2;
      den = (x(i)-x(j))^2 + (h(i)-h(j))^2;
      Lm(i,j) = mu0/(4*pi)*log(num/den);
      Lm(j,i) = Lm(i,j);
    end
  end
end
