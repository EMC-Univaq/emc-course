% braid_parameters.m
% Characteristic parameters of braided shields of radius a = 1 cm made of
% filaments of diameter dw = 0.16 mm, N = 10 per bundle, braid angle
% 30 deg, for nf = 16, 24, 36, 48 bundles (table of the typical
% parameters of braided shields), and their transfer impedance normalized
% to the d.c. resistance, with that of a tube of thickness dw (figure of
% the transfer impedance of braided shields).
%
%   F   = N*dw*nf/(4*pi*a*cos(alpha))     fill factor
%   K   = 2*F - F^2                       optical coverage
%   R0' = 4/(pi*dw^2*N*nf*gamma*cos(alpha))   d.c. resistance
%   M'  = pi*mu0/(6*nf)*(1-K)^(3/2)*chi   hole inductance (Vance)
%   fc  = R0'/(2*pi*M')
%
% Requires: chi_vance.m, Zt_braid.m, pdepth.m
%
% Written for MATLAB; it also runs under GNU Octave.

clear; close all;

mu0 = 4*pi*1e-7;  gcu = 5.8e7;
a = 1e-2;  dw = 0.16e-3;  N = 10;  alpha = 30*pi/180;
nfv = [16 24 36 48];
chi = chi_vance(alpha);
fprintf('chi(%g deg) = %.4f\n', alpha*180/pi, chi);
fprintf('  nf     F      K    R0 [mohm/m]  M [nH/m]  fc [MHz]\n');
R0 = zeros(size(nfv));  Mp = R0;
for k = 1:numel(nfv)
  nf = nfv(k);
  F = N*dw*nf/(4*pi*a*cos(alpha));  K = F*(2 - F);
  R0(k) = 4/(pi*dw^2*N*nf*gcu*cos(alpha));
  Mp(k) = pi*mu0/(6*nf)*(1 - K)^1.5*chi;
  fprintf('  %2d   %.2f   %.2f    %6.2f      %6.2f    %6.3f\n', nf, F, K, ...
          1e3*R0(k), 1e9*Mp(k), R0(k)/(2*pi*Mp(k))/1e6);
end

% normalized transfer impedance, braids with nf = 24, 36, 48 and tube
f = logspace(4, 9, 131);
z = zeros(4, numel(f));
for k = 2:4
  for i = 1:numel(f)
    z(k-1,i) = abs(Zt_braid(f(i), R0(k), dw, Mp(k), gcu, mu0))/R0(k);
  end
end
u = (1+1i)*dw*sqrt(pi*f*gcu*mu0);      % (1+j) dw/delta
z(4,:) = abs(u./sinh(u));
[zm, im] = min(z(3,:));
fprintf('nf = 48: minimum %.2f R0 at %.2f MHz\n', zm, f(im)/1e6);

figure;
loglog(f, z(1,:), 'k-', f, z(2,:), 'k--', f, z(3,:), '-', ...
       f, z(4,:), ':', 'LineWidth', 1.2);
grid on; axis([1e4 1e9 1e-4 1e3]);
xlabel('$f$ [Hz]', 'Interpreter', 'latex');
ylabel('$|Z_t''|/R_{0,a}''$', 'Interpreter', 'latex');
legend({'$n_f=24$', '$n_f=36$', '$n_f=48$', 'tube'}, ...
       'Interpreter', 'latex', 'Location', 'southwest');
set(gca, 'TickLabelInterpreter', 'latex');
