% height_scan_images.m
% Why the standards prescribe a scan of the receiving antenna between 1 and 4 m.
%
% An elementary dipole of length ell carrying the current I sits at the height
% hs above a perfectly conducting plane; the receiving antenna is at the
% horizontal distance Dh and at the height ha.  The plane is replaced by the
% image of the source, so the field is the sum of a direct and of a reflected
% ray, of lengths
%
%   r1 = sqrt(Dh^2 + (ha-hs)^2),   r2 = sqrt(Dh^2 + (ha+hs)^2)
%
% The sign of the image follows the orientation of the dipole: equal current for
% a dipole normal to the plane, opposite current for a dipole parallel to it.
%
% Dipole parallel to the plane and transverse to the direction of observation:
% both rays leave it broadside and their fields are parallel to the dipole,
% hence to a horizontally polarised antenna,
%
%   E_H = K*( exp(-j*b*r1)/r1 - exp(-j*b*r2)/r2 )
%
% Dipole normal to the plane: each ray leaves it at the angle theta_i from its
% axis, with sin(theta_i) = Dh/r_i, and its field E_theta is normal to the ray,
% not to the plane. A vertically polarised antenna reads the vertical component
% E_theta*sin(theta_i), so that the factor Dh/r_i enters twice,
%
%   E_V = K*Dh^2*( exp(-j*b*r1)/r1^3 + exp(-j*b*r2)/r2^3 )
%
% with K = eta0*beta0*ell*I/(4*pi). Only the far-field terms are kept; the
% script also evaluates the complete field of the two dipoles, to show how
% little the terms in 1/r^2 and 1/r^3 change. Levels are r.m.s. values.
%
% The script prints the numbers quoted in the exercise and draws the field
% against the height of the antenna.
%
% Written for MATLAB; it also runs under GNU Octave. The figures use the LaTeX
% interpreter.

clear; close all;

c0   = 299792458;            % speed of light [m/s]
mu0  = 4*pi*1e-7;            % permeability of vacuum [H/m]
eta0 = mu0*c0;               % wave impedance of vacuum [ohm]

% ---------------- data
hs   = 0.8;                  % height of the source [m] (standard table)
Dh   = 3.0;                  % horizontal distance to the antenna [m]
ell  = 1.0;                  % length of the equivalent dipole [m]
ha   = linspace(1,4,601);    % height of the receiving antenna [m]

% harmonics of the first exercise: 150 MHz and 350 MHz, with the r.m.s. value
% of the total common-mode current of the cable (board_versus_cable.m)
flist = [150e6 350e6];
Ilist = [116.3e-6 97.8e-6];

dBuV = @(x) 20*log10(x/1e-6);

for q = 1:2
  f = flist(q);  I = Ilist(q);
  lam = c0/f;  b = 2*pi/lam;  K = eta0*b*ell*I/(4*pi);
  r1  = sqrt(Dh^2 + (ha-hs).^2);
  r2  = sqrt(Dh^2 + (ha+hs).^2);
  dr  = r2 - r1;

  EV  = K*Dh^2*abs( exp(-1j*b*r1)./r1.^3 + exp(-1j*b*r2)./r2.^3 );
  EH  = K*     abs( exp(-1j*b*r1)./r1    - exp(-1j*b*r2)./r2    );
  EV0 = K*Dh^2./r1.^3;       % same source, no plane
  EH0 = K     ./r1;          % same source, no plane

  % complete field of the elementary dipole, for comparison
  %   E_r     = eta0*I*ell*cos(th)/(2*pi*r^2)*(1 + 1/(j*b*r))*exp(-j*b*r)
  %   E_theta = j*K*sin(th)/r*(1 + 1/(j*b*r) - 1/(b*r)^2)*exp(-j*b*r)
  g1  = 1 + 1./(1j*b*r1) - 1./(b*r1).^2;   g2 = 1 + 1./(1j*b*r2) - 1./(b*r2).^2;
  Er1 = eta0*I*ell*((ha-hs)./r1)./(2*pi*r1.^2).*(1 + 1./(1j*b*r1)).*exp(-1j*b*r1);
  Er2 = eta0*I*ell*((ha+hs)./r2)./(2*pi*r2.^2).*(1 + 1./(1j*b*r2)).*exp(-1j*b*r2);
  Et1 = 1j*K*(Dh./r1)./r1.*g1.*exp(-1j*b*r1);
  Et2 = 1j*K*(Dh./r2)./r2.*g2.*exp(-1j*b*r2);
  EVc = abs( Er1.*(ha-hs)./r1 - Et1.*Dh./r1 + Er2.*(ha+hs)./r2 - Et2.*Dh./r2 );
  EHc = K*abs( g1.*exp(-1j*b*r1)./r1 - g2.*exp(-1j*b*r2)./r2 );

  fprintf('\n================ f = %.0f MHz, lambda = %.2f m, I = %.1f uA r.m.s.\n', f/1e6, lam, I*1e6);
  fprintf('path difference r2-r1: %.3f m at ha = 1 m, %.3f m at ha = 4 m\n', dr(1), dr(end));
  fprintf('   that is beta*(r2-r1) = %.2f rad and %.2f rad\n', b*dr(1), b*dr(end));
  fprintf('the reflected ray is weaker than the direct one, at ha = 1 m, by %.1f dB (H) and %.1f dB (V)\n', ...
          20*log10(r2(1)/r1(1)), 60*log10(r2(1)/r1(1)));
  fprintf('free-space field of the same source at ha = 1 m: %.1f dBuV/m (V), %.1f dBuV/m (H)\n', ...
          dBuV(EV0(1)), dBuV(EH0(1)));
  fprintf('with the plane, at ha = 1 m: %.1f dBuV/m (V), %.1f dBuV/m (H); at ha = 4 m: %.1f (V), %.1f (H)\n', ...
          dBuV(EV(1)), dBuV(EH(1)), dBuV(EV(end)), dBuV(EH(end)));

  [mV, iV] = max(EV);  [mH, iH] = max(EH);
  [nV, jV] = min(EV);  [nH, jH] = min(EH);
  fprintf('vertical  : max %.1f dBuV/m at ha = %.2f m; min %.1f dBuV/m at ha = %.2f m\n', ...
          dBuV(mV), ha(iV), dBuV(nV), ha(jV));
  fprintf('horizontal: max %.1f dBuV/m at ha = %.2f m; min %.1f dBuV/m at ha = %.2f m\n', ...
          dBuV(mH), ha(iH), dBuV(nH), ha(jH));
  fprintf('the plane adds %.1f dB (V) and %.1f dB (H) at the maximum of the scan\n', ...
          dBuV(mV)-dBuV(EV0(iV)), dBuV(mH)-dBuV(EH0(iH)));
  for m = [0.5 1 1.5]
    k = find(abs(dr - m*lam) == min(abs(dr - m*lam)), 1);
    if abs(dr(k) - m*lam) < 0.004
      fprintf('r2-r1 = %.1f lambda at ha = %.2f m, where r1 = %.3f m and r2 = %.3f m\n', m, ha(k), r1(k), r2(k));
    end
  end

  for h0 = [1.0 2.0 3.0 4.0]
    k = find(abs(ha-h0) == min(abs(ha-h0)), 1);
    fprintf('measuring only at ha = %.1f m: %.1f dBuV/m (V), %.1f dBuV/m (H)', ...
            h0, dBuV(EV(k)), dBuV(EH(k)));
    fprintf('  -> %.1f dB (V) and %.1f dB (H) below the maximum of the scan\n', ...
            dBuV(mV)-dBuV(EV(k)), dBuV(mH)-dBuV(EH(k)));
  end
  fprintf('largest difference between the two polarisations over the scan: %.1f dB\n', ...
          max(abs(dBuV(EV)-dBuV(EH))));
  fprintf('maximum of the scan: V %.1f dBuV/m, H %.1f dBuV/m, difference %.1f dB\n', ...
          dBuV(mV), dBuV(mH), dBuV(mV)-dBuV(mH));
  fprintf('adding the moduli of the two E_theta instead of their vertical components: %.1f dBuV/m at 1 m, %.1f at 4 m\n', ...
          dBuV(K*Dh*abs(exp(-1j*b*r1(1))/r1(1)^2 + exp(-1j*b*r2(1))/r2(1)^2)), ...
          dBuV(K*Dh*abs(exp(-1j*b*r1(end))/r1(end)^2 + exp(-1j*b*r2(end))/r2(end)^2)));
  fprintf('complete field instead of the far-field terms: at most %.2f dB (V) and %.2f dB (H) over the scan,\n', ...
          max(abs(dBuV(EVc)-dBuV(EV))), max(abs(dBuV(EHc)-dBuV(EH))));
  fprintf('   %+.2f dB (V) and %+.2f dB (H) on the maximum of the scan\n', ...
          dBuV(max(EVc))-dBuV(mV), dBuV(max(EHc))-dBuV(mH));

  % ---- coordinates for the pgfplots figure
  s = 1:12:601;
  fprintf('\nE_V [dBuV/m] against ha:\n'); fprintf('(%.3f,%.3f) ', [ha(s); dBuV(EV(s))]); fprintf('\n');
  fprintf('\nE_H [dBuV/m] against ha:\n'); fprintf('(%.3f,%.3f) ', [ha(s); dBuV(EH(s))]); fprintf('\n');
  fprintf('\nE_V without plane [dBuV/m]:\n'); fprintf('(%.3f,%.3f) ', [ha(s); dBuV(EV0(s))]); fprintf('\n');
  fprintf('\nE_H without plane [dBuV/m]:\n'); fprintf('(%.3f,%.3f) ', [ha(s); dBuV(EH0(s))]); fprintf('\n');

  figure;
  plot(ha, dBuV(EV), 'k-', ha, dBuV(EH), 'k--', ha, dBuV(EV0), 'k:', ha, dBuV(EH0), 'k-.', 'LineWidth', 1.2);
  grid on;
  xlabel('$h_a$ [m]', 'Interpreter', 'latex');
  ylabel('$E$ [dB$\mu$V/m]', 'Interpreter', 'latex');
  legend({'normal, with plane', 'parallel, with plane', 'normal, no plane', 'parallel, no plane'}, ...
         'Interpreter', 'latex', 'Location', 'southwest');
  title(sprintf('$f=%.0f$ MHz', f/1e6), 'Interpreter', 'latex');
  set(gca, 'TickLabelInterpreter', 'latex');
end
