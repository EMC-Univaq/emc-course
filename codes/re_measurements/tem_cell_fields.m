% tem_cell_fields.m
% Cross-section of a TEM cell and of a GTEM cell, solved by finite differences.
%
% The cell is a rectangular coaxial line: outer conductor a wide and H high,
% septum (zero thickness) w wide at the height h above the floor, gap
% g = (a-w)/2 between its edges and the side walls.  For the two-port Crawford
% cell the septum is in the middle (H = 2h); for the GTEM cell it sits at
% three quarters of the height.  With the septum at 1 V and the outer conductor
% at 0 V the script solves the Laplace equation on a square grid and prints
%
%   - the characteristic impedance Zc = eta0*eps0/C, from the stored energy on
%     two grids and extrapolated,
%     against the closed form obtained by adding the capacitances of the two
%     halves (Tippet and Chang),
%       Zc = eta0 / sum_i 2*[ a/(2*h_i) - (2/pi)*log(sinh(pi*g/(2*h_i))) ];
%   - the primary field on the axis, E_y*h/V, at a quarter, half and three
%     quarters of the height: it is 1 only half-way up;
%   - the field factor e0y = E_y/sqrt(P) against the series (A.5) of
%     IEC 61000-4-20:2022;
%   - spread and standard deviation of the primary field over the area that
%     the largest equipment admitted by the standard can occupy (0.6 w wide,
%     from 0.05 h to 0.38 h above the floor), on the five points prescribed
%     for the validation (corners and centre) and on every point of the area,
%     to be compared with the 2.61 dB that the standard accepts;
%   - the cut-off frequencies of the first TE modes, from the eigenvalues of
%     the Laplacian with Neumann conditions on the walls and on the septum,
%     extrapolated like the capacitance, and the share of their electric energy
%     that lies under the septum within 0.3 w of the axis.
%
% Runs under Octave and Matlab.

clear; close all;

c0   = 299792458;
eta0 = 4e-7*pi*c0;

%            name                      a     H     h     w      d
cells = { 'square TEM cell',          1.00, 1.00, 0.50, 0.840, 0.0100 ;
          'GTEM cross-section',       1.50, 1.00, 0.75, 0.975, 0.0125 };

for q = 1:size(cells,1)
  name = cells{q,1}; a = cells{q,2}; H = cells{q,3};
  h = cells{q,4};    w = cells{q,5}; d = cells{q,6};
  g = (a - w)/2;
 for pass = 1:2                % grid d, then d/2: the capacitance is extrapolated
  if pass == 2, d = d/2; end
  nx = round(a/d); ny = round(H/d); js = round(h/d); i0 = round(g/d);

  % ---------------- Laplace equation, potential at the nodes
  ex = ones(nx+1,1); ey = ones(ny+1,1);
  Tx = spdiags([-ex 2*ex -ex], -1:1, nx+1, nx+1);
  Ty = spdiags([-ey 2*ey -ey], -1:1, ny+1, ny+1);
  A  = kron(speye(ny+1), Tx) + kron(Ty, speye(nx+1));   % node (i,j) -> j*(nx+1)+i+1
  fixed = false(nx+1, ny+1); val = zeros(nx+1, ny+1);
  fixed([1 nx+1], :) = true; fixed(:, [1 ny+1]) = true;
  fixed(i0+1:nx+1-i0, js+1) = true; val(i0+1:nx+1-i0, js+1) = 1;
  fr = ~fixed(:);
  phi = val(:);
  phi(fr) = A(fr,fr) \ (-A(fr,~fr)*phi(~fr));
  phi = reshape(phi, nx+1, ny+1);                        % phi(i,j): x index, y index

  % ---------------- characteristic impedance
  C(pass) = sum(sum(diff(phi,1,1).^2)) + sum(sum(diff(phi,1,2).^2));   % C/eps0, V = 1

  % ---------------- TE modes: Neumann Laplacian on the cells
  nc = nx*ny;
  Dx = kron(speye(ny), spdiags([-ones(nx,1) ones(nx,1)], [0 1], nx-1, nx));
  Dy = kron(spdiags([-ones(ny,1) ones(ny,1)], [0 1], ny-1, ny), speye(nx));
  keep = true(nx, ny-1); keep(i0+1:nx-i0, js) = false;     % no link through the septum
  Dy = Dy(keep(:), :);
  K  = (Dx'*Dx + Dy'*Dy)/d^2;
  [V, L] = eigs(K, 4, -1);
  [kc2, o] = sort(diag(L)); V = V(:,o);
  fc(pass,:) = (c0*sqrt(max(kc2,0))/(2*pi))';
  xc = ((1:nx)' - 0.5)*d - a/2; yc = ((1:ny) - 0.5)*d;
  [XC, YC] = ndgrid(xc, yc);
 end
  Zc = eta0/(2*C(2) - C(1));   % error of first order in d, from the edges of the septum
  fc = 2*fc(2,:) - fc(1,:);    % same extrapolation for the cut-off frequencies
  half = @(hh) 2*(a/(2*hh) - (2/pi)*log(sinh(pi*g/(2*hh))));
  Zcf  = eta0/(half(h) + half(H-h));

  % ---------------- primary field on the axis and field factor
  ic = nx/2 + 1;                                         % x = 0
  Ey = zeros(nx+1, ny+1);
  Ey(:,2:ny) = -(phi(:,3:ny+1) - phi(:,1:ny-1))/(2*d);
  Ex = zeros(nx+1, ny+1);
  Ex(2:nx,:) = -(phi(3:nx+1,:) - phi(1:nx-1,:))/(2*d);
  m  = (1:2:399)'; M = m*pi/a;
  e0y = @(y) (4/a)*sqrt(Zc)*sum(cosh(M*y)./sinh(M*h).*sin(M*a/2).*besselj(0,M*g));

  fprintf('\n%s: a = %.3f, H = %.3f, h = %.3f, w = %.3f (w/a = %.3f), g = %.4f\n', ...
          name, a, H, h, w, w/a, g);
  fprintf('  Zc: finite differences %.2f and %.2f ohm on the two grids, %.2f ohm extrapolated;\n', ...
          eta0/C(1), eta0/C(2), Zc);
  fprintf('      closed form %.2f ohm\n', Zcf);
  for fy = [0.25 0.50 0.75]
    j = round(fy*h/d) + 1;
    fprintf('  y = %.2f h: E_y h/V = %.3f; e0y*h = %.3f (FD), %.3f (series A.5) sqrt(ohm)\n', ...
            fy, abs(Ey(ic,j))*h, abs(Ey(ic,j))*sqrt(Zc)*h, e0y(fy*h)*h);
  end

  % ---------------- uniformity over the usable area
  x = ((0:nx)' - nx/2)*d; y = (0:ny)*d;
  I = abs(x) <= 0.3*w + 1e-9; J = (y >= 0.05*h - 1e-9) & (y <= 0.38*h + 1e-9);
  EdB = 20*log10(abs(Ey(I,J))*h);
  ix = round([-0.3*w 0.3*w]/d) + ic; jy = round([0.05*h 0.38*h]/d) + 1;
  E5 = 20*log10(abs([reshape(Ey(ix,jy),1,4), Ey(ic, round(0.215*h/d)+1)])*h);
  fprintf('  area of the largest EUT (0.6 w, 0.05 h to 0.38 h): %.2f to %.2f dB about V/h;\n', ...
          min(EdB(:)), max(EdB(:)));
  fprintf('      sigma = %.2f dB on the five validation points, %.2f dB on every point\n', ...
          std(E5), std(EdB(:)));
  fprintf('  largest secondary component there: %.1f dB below the primary one\n', ...
          -max(max(20*log10(abs(Ex(I,J))./abs(Ey(I,J))))));

  for n = 2:3
    ex2 = (Dx*V(:,n)).^2; ey2 = (Dy*V(:,n)).^2;
    xl = (XC(1:nx-1,:) + XC(2:nx,:))/2; yl = YC(1:nx-1,:);
    inx = abs(xl(:)) < 0.3*w & yl(:) > 0.05*h & yl(:) < 0.95*h;
    xm = XC(:,1:ny-1); ym = (YC(:,1:ny-1) + YC(:,2:ny))/2;
    xm = xm(keep(:)); ym = ym(keep(:));
    iny = abs(xm) < 0.3*w & ym > 0.05*h & ym < 0.95*h;
    share = (sum(ex2(inx)) + sum(ey2(iny)))/(sum(ex2) + sum(ey2));
    fprintf('  TE mode %d: cut-off %.1f MHz (c0/2a = %.1f MHz); %.0f %% of its electric energy under the septum\n', ...
            n-1, fc(n)/1e6, c0/(2*a)/1e6, 100*share);
  end
end
