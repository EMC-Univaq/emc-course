function C = xt_cmat_partition(x, h, r, xp, Hp, N, eps0)
%XT_CMAT_PARTITION  Capacitance matrix of wires over a plane, with a partition.
%
%   C = XT_CMAT_PARTITION(X,H,R,XP,HP,N,EPS0) returns the N-by-N Maxwell
%   capacitance matrix [F/m] of parallel wires above a perfectly conducting
%   plane (the reference conductor), in the presence of a grounded vertical
%   partition of height HP standing on the plane at the abscissa XP.
%   The wires and the N segments of the partition are line charges; the
%   plane is replaced by their images, so that the potential coefficients
%   are
%       p_ij = log(D'_ij/D_ij)/(2*pi*eps0)
%   with D_ij the distance between the axes, D'_ij the distance from the
%   image, and D_ii = r_i (a segment of height d has equivalent radius d/4).
%   The partition is at zero potential. With HP = 0 there is no partition
%   and the result coincides with eps0*mu0*inv(Lmat).
%
%   X, H, R  positions, heights and radii of the wires [m]
%   XP, HP   abscissa and height of the partition [m]
%   N        number of segments of the partition
%   EPS0     permittivity of the medium [F/m]
%
%   Used by motor_cable_4_20mA.m.

  nw = numel(x);
  px = x(:);  py = h(:);  pr = r(:);
  if Hp > 0
    d  = Hp/N;
    px = [px; xp*ones(N,1)];
    py = [py; ((1:N)' - 0.5)*d];
    pr = [pr; d/4*ones(N,1)];
  end
  n = numel(px);  P = zeros(n,n);
  for i = 1:n
    for j = 1:n
      if i == j
        dd = pr(i);
      else
        dd = hypot(px(i)-px(j), py(i)-py(j));
      end
      di = hypot(px(i)-px(j), py(i)+py(j));
      P(i,j) = log(di/dd)/(2*pi*eps0);
    end
  end
  Cf = inv(P);
  C  = Cf(1:nw, 1:nw);
end
