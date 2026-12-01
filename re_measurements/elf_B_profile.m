% elf_B_profile.m
% The 50 Hz flux density measured across a double-circuit overhead line,
% against the field computed from the line.
%
% The six values of B are the measurement.  The line is not known: neither the
% dimensions of the tower, nor the arrangement of the phases, nor the current
% during the campaign.  The script therefore ASSUMES a geometry typical of a
% 150 kV double-circuit lattice tower (conductors at 3.0, 3.6 and 3.0 m from
% the axis, on cross-arms 4.2 m apart) and asks what the measurement can tell
% about the rest.
%
% Model.  The conductors are straight, parallel and infinitely long; the earth
% is not magnetic and at 50 Hz its eddy currents are negligible at these
% distances, so that each conductor gives the field of the Biot-Savart law,
%
%     B = mu0*I/(2*pi*r),  normal to the radius r,
%
% and the phasors of the six conductors are added component by component.  The
% probe reads the resultant, B = sqrt(|Bx|^2 + |By|^2).
%
% 1. For four cases (the two circuits with the same phases on facing
%    cross-arms, with the phases of one circuit reversed, and one circuit only
%    in service, on either side) the current I and the height h of the lowest
%    conductors above the probe are found by least squares.  I enters linearly, so for each h it
%    is known in closed form, and h is scanned.
% 2. The same line at its rated current: field on the traverse, and largest
%    horizontal distance from the axis at which the flux density reaches 3 uT
%    at any height (the 'distanza di prima approssimazione').
% 3. Axes of the ellipse described by the field vector: what a single-axis
%    probe would have read.
% 4. The laws of decay far from the line.
%
% Runs under Octave and Matlab.

clear; close all;

mu0 = 4e-7*pi;

% ---------------- the measurement
d  = [ 0     5     10    12    20    25   ];   % distance from the line axis [m]
Bm = [ 0.820 0.810 0.750 0.648 0.248 0.164];   % r.m.s. flux density [uT]

% ---------------- the assumed line
xa = [3.0 3.6 3.0];           % half-length of the cross-arms, from the lowest [m]
dv = 4.2;                     % vertical spacing of the cross-arms [m]
Ir = 870;                     % rated current of each circuit [A]
al = exp(1i*2*pi/3);
R = 1; S = al^2; T = al;      % phasors of a balanced set
%  phases of the left and of the right circuit, from the lowest conductor,
%  and currents of the two circuits per unit
cases = { 'A  same phases on facing cross-arms   ', [R S T], [R S T], [1 1];
          'B  phases of one circuit reversed     ', [R S T], [T S R], [1 1];
          'C  only the circuit on the traverse side', [R S T], [R S T], [0 1];
          'C'' only the circuit on the other side  ', [R S T], [R S T], [1 0] };

% components of the flux density [uT] at (x, y), y measured from the lowest
% conductors; pl, pr are the phasors of the two circuits, c their currents
bx = @(x, y, pl, pr, c) 1e6*mu0/(2*pi)*( ...
   - c(1)*pl(1)*(y - 0*dv)./((x + xa(1)).^2 + (y - 0*dv).^2) ...
   - c(1)*pl(2)*(y - 1*dv)./((x + xa(2)).^2 + (y - 1*dv).^2) ...
   - c(1)*pl(3)*(y - 2*dv)./((x + xa(3)).^2 + (y - 2*dv).^2) ...
   - c(2)*pr(1)*(y - 0*dv)./((x - xa(1)).^2 + (y - 0*dv).^2) ...
   - c(2)*pr(2)*(y - 1*dv)./((x - xa(2)).^2 + (y - 1*dv).^2) ...
   - c(2)*pr(3)*(y - 2*dv)./((x - xa(3)).^2 + (y - 2*dv).^2) );
by = @(x, y, pl, pr, c) 1e6*mu0/(2*pi)*( ...
     c(1)*pl(1)*(x + xa(1))./((x + xa(1)).^2 + (y - 0*dv).^2) ...
   + c(1)*pl(2)*(x + xa(2))./((x + xa(2)).^2 + (y - 1*dv).^2) ...
   + c(1)*pl(3)*(x + xa(3))./((x + xa(3)).^2 + (y - 2*dv).^2) ...
   + c(2)*pr(1)*(x - xa(1))./((x - xa(1)).^2 + (y - 0*dv).^2) ...
   + c(2)*pr(2)*(x - xa(2))./((x - xa(2)).^2 + (y - 1*dv).^2) ...
   + c(2)*pr(3)*(x - xa(3))./((x - xa(3)).^2 + (y - 2*dv).^2) );
res = @(x, y, pl, pr, c) sqrt(abs(bx(x,y,pl,pr,c)).^2 + abs(by(x,y,pl,pr,c)).^2);

hh = 5:0.01:30;               % heights tried [m]
[X, Y] = meshgrid(0:0.05:45, -40:0.05:50);
xp = 0:0.5:40;                % abscissae of the curves of the figure [m]
tab = zeros(numel(xp), 8);

for q = 1:size(cases,1)
  pl = cases{q,2}; pr = cases{q,3}; c = cases{q,4};

  % ---------------- 1. least squares on I and h
  best = Inf;
  for h = hh
    m = res(d, -h, pl, pr, c);              % uT per ampere at the six points
    I = (m*Bm')/(m*m');
    e = sqrt(mean((I*m - Bm).^2));
    if e < best, best = e; hf = h; If = I; end
  end
  m = res(d, -hf, pl, pr, c);
  fprintf('\n%s\n', cases{q,1});
  fprintf('  h = %.2f m, I = %.1f A, r.m.s. residual %.3f uT (%.0f %% of the mean reading)\n', ...
          hf, If, best, 100*best/mean(Bm));
  fprintf('  model  [uT]:'); fprintf(' %6.3f', If*m); fprintf('\n');
  fprintf('  model - meas.:'); fprintf(' %+5.0f%%', 100*(If*m - Bm)./Bm); fprintf('\n');
  fprintf('  on the axis %.2f nT/A\n', 1e3*m(1));

  % ---------------- 2. rated current
  Bx = Ir*res(0:0.01:60, -hf, pl, pr, c); xx = 0:0.01:60;
  fprintf('  at %d A: %.2f uT on the axis;', Ir, Bx(1));
  if any(Bx >= 3), fprintf(' above 3 uT up to %.1f m\n', max(xx(Bx >= 3)));
  else,            fprintf(' never above 3 uT at the height of the probe\n'); end
  B3 = Ir*res(X, Y, pl, pr, c) >= 3;                % coarse grid, 5 cm
  x3 = max(X(B3)); y3 = Y(B3); y3 = y3(X(B3) == x3); y3 = y3(1);
  [X2, Y2] = meshgrid(x3 - 0.1:0.002:x3 + 0.1, y3 - 0.5:0.01:y3 + 0.5);   % refined
  B3 = Ir*res(X2, Y2, pl, pr, c) >= 3;
  fprintf('  3 uT is reached, at some height, up to %.2f m from the axis\n', max(X2(B3)));

  % ---------------- 3. ellipse of the field vector
  A = abs(bx(d,-hf,pl,pr,c)).^2 + abs(by(d,-hf,pl,pr,c)).^2;
  C = abs(bx(d,-hf,pl,pr,c).^2 + by(d,-hf,pl,pr,c).^2);
  fprintf('  minor/major axis:'); fprintf(' %.2f', sqrt((A - C)./(A + C)));
  fprintf('\n  resultant/major :'); fprintf(' %.3f', sqrt(2*A./(A + C))); fprintf('\n');

  % ---------------- 4. far from the line
  r = 120;
  fprintf('  at %d m: B r^2 = %.0f nT m^2/A, B r^3 = %.0f nT m^3/A\n', r, ...
          1e3*res(r,0,pl,pr,c)*r^2, 1e3*res(r,0,pl,pr,c)*r^3);

  tab(:, 2*q-1) = If*res(xp, -hf, pl, pr, c);
  tab(:, 2*q)   = Ir*res(xp, -hf, pl, pr, c);
end
fprintf('\ndipole moment: mu0*|p|/(2 pi) = %.0f nT m^2/A for one circuit, %.0f for case A\n', ...
        1e9*mu0/(2*pi)*sqrt(3*dv^2 + (xa(2) - xa(1))^2), 1e9*mu0/(2*pi)*2*sqrt(3)*dv);

% ---------------- what a known height would have given
fprintf('\ncurrent estimated if h were known\n   h [m]    A      B\n');
for h = 10:2:18
  mA = res(d, -h, cases{1,2}, cases{1,3}, cases{1,4});
  mB = res(d, -h, cases{2,2}, cases{2,3}, cases{2,4});
  fprintf('   %4.0f   %4.0f A %4.0f A\n', h, (mA*Bm')/(mA*mA'), (mB*Bm')/(mB*mB'));
end

% ---------------- table of the figure
fprintf('\n%% x [m]; cases A, B, C: fitted profile and profile at the rated current [uT]\n');
for k = 1:numel(xp)
  fprintf('%5.1f', xp(k)); fprintf(' %7.3f', tab(k,1:6)); fprintf('\n');
end

figure; plot(xp, tab(:,[1 3 5]), d, Bm, 'ko'); grid on;
xlabel('distance from the line axis [m]', 'Interpreter', 'latex');
ylabel('$B$ [$\mu$T]', 'Interpreter', 'latex');
legend({'A', 'B', 'C', 'measured'}, 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
