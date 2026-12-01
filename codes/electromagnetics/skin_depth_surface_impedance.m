% skin_depth_surface_impedance.m
%
% Chapter 2, worked exercise on the sheet current field: the frequency above
% which a flat conductor stops being a conductor and becomes a current sheet,
% its surface impedance, and the resistance that follows.
%
% Inside a good conductor the diffusion equation obtained from Maxwell's
% equations and from J = gamma*E has solutions proportional to exp(-k*z) with
%
%   k = sqrt(j*omega*mu*gamma) = (1+j)/delta_s,
%   delta_s = sqrt(2/(omega*mu*gamma))
%
% so that the amplitude decays and the phase rotates over
% the same length delta_s.  For a flat conductor of
% thickness t, wide compared with t, driven symmetrically
% on its two faces, E_x(z) = E_0*cosh(k*z)/cosh(k*t/2)
% and the internal impedance per square is
%
%   Z_sq = E_0/I' = (k/(2*gamma))*coth(k*t/2)
%
% whose limits are 1/(gamma*t) for t << delta_s and
% (1+j)/(2*gamma*delta_s) for t >> delta_s.  Writing
% u = t/(2*delta_s),
%
%   Z_sq/R_dc_sq = (1+j)*u*coth((1+j)*u),   R_dc_sq = 1/(gamma*t)
%
% so that the real part is the ratio R_ac/R_dc and the
% imaginary part is the internal reactance in the same
% units.  The surface impedance of a conductor thick
% compared with delta_s is
%
%   Z_s = (1+j)/(gamma*delta_s) = (1+j)*R_s
%
% The script prints the numbers of the exercise that follow from these
% one-dimensional expressions and the coordinates of the black curves of the
% pgfplots figure.  The resistance of the isolated strip of part (d), in which
% the current also moves towards the edges, comes from a two-dimensional
% solution of the field over the cross-section: it is not computed here, and
% its three values for the copper trace enter below as data.
%
% Runs under Octave and Matlab.

clear; close all;

mu0 = 4*pi*1e-7;              % permeability of vacuum [H/m]

% ---- materials, as in the table of the chapter on shielding ----
name  = {'copper', 'aluminium', 'steel'};
gam   = [5.8e7   2.8e7   2.2e6];      % conductivity [S/m]
mur   = [1       1       5e3];        % relative permeability
thk   = [35e-6   1e-3    1e-3];       % thickness of the conductor [m]

wid   = 20e-3;                % width of the strip [m]
len   = 100e-3;               % length of the strip [m]

delta_s = @(f, g, m) 1./sqrt(pi*f*m*mu0.*g);
Rs      = @(f, g, m) 1./(g.*delta_s(f, g, m));

fprintf('strip %g mm wide, %g mm long\n', wid*1e3, len*1e3);

% ---- (a) penetration depth, f at which t = delta_s ----
fprintf('\n(a) penetration depth\n');
for k = 1:3
  fprintf('  %-10s gamma = %7.2e S/m, mu_r = %5g, t = %7.3f mm\n', ...
         name{k}, gam(k), mur(k), thk(k)*1e3);
  for f = [50 1e3 1e6 1e8]
    fprintf(['       f = %9.3g Hz :', ...
             ' delta_s = %10.4g mm,', ...
             ' t/delta_s = %8.3f\n'], ...
            f, delta_s(f, gam(k), mur(k))*1e3, ...
            thk(k)/delta_s(f, gam(k), mur(k)));
  end
  % delta_s = t  and  delta_s = t/2
  f_t  = 1/(pi*mur(k)*mu0*gam(k)*thk(k)^2);
  f_t2 = 4*f_t;
  fprintf('       delta_s = t   at f = %12.4g Hz\n', ...
          f_t);
  fprintf('       delta_s = t/2 at f = %12.4g Hz\n', ...
          f_t2);
end

% ---- (b) surface resistance and surface impedance ----
fprintf(['\n(b) surface resistance', ...
         ' R_s = 1/(gamma*delta_s) [mohm/square]\n']);
for f = [50 1e6 1e8]
  fprintf('   f = %9.3g Hz :', f);
  for k = 1:3
    fprintf('  %-10s %10.4g', name{k}, Rs(f, gam(k), mur(k))*1e3);
  end
  fprintf('\n');
end
f = 1e8; k = 1;
fprintf(['   copper at %g MHz: delta_s = %.3f um,', ...
         ' R_s = %.4f mohm/sq,'], ...
        f/1e6, delta_s(f,gam(k),mur(k))*1e6, ...
        Rs(f,gam(k),mur(k))*1e3);
fprintf(' |Z_s| = %.4f mohm/sq, arg = %.1f deg\n', ...
       sqrt(2)*Rs(f,gam(k),mur(k))*1e3, 45);

% ---- (c) exact internal impedance of the flat conductor ----
fprintf('\n(c) exact internal impedance, Z_sq/R_dc_sq = (1+j)u coth((1+j)u)\n');
zfun = @(u) (1+1i)*u.*coth((1+1i)*u);
for k = 1:3
  Rdcsq = 1/(gam(k)*thk(k));
  Rdc   = len/(gam(k)*wid*thk(k));
  fprintf('  %-10s R_dc_sq = %10.4g mohm/sq, R_dc of the strip = %10.4g mohm\n', ...
         name{k}, Rdcsq*1e3, Rdc*1e3);
  for f = [50 1e6 1e8]
    u  = thk(k)/(2*delta_s(f, gam(k), mur(k)));
    z  = zfun(u);
    fprintf('       f = %9.3g Hz : u = %9.4g, R_ac/R_dc = %9.4f, X/R_dc = %9.4f\n', ...
           f, u, real(z), imag(z));
  end
end

% ---- (d), (e) the resistance of the copper strip and the voltage at 1 A ----
fprintf('\n(d),(e) copper strip, %g mm wide and %g mm long, carrying 1 A rms\n', ...
       wid*1e3, len*1e3);
k = 1; Rdcsq = 1/(gam(k)*thk(k)); Rdc = Rdcsq*len/wid;
ff  = [50 1e6 1e8];
r2D = [1.0000 1.6622 6.2538];  % R/R_dc of the isolated strip, 2D field solution (data)
for n = 1:3
  u  = thk(k)/(2*delta_s(ff(n), gam(k), mur(k)));
  fprintf('   f = %9.3g Hz : R = %7.4g mohm with the current even over the width,', ...
         ff(n), real(zfun(u))*Rdc*1e3);
  fprintf(' %7.4g mohm for the isolated strip\n', r2D(n)*Rdc*1e3);
end
% comparison with the external inductance of a bond of the same size
Lstrap = 56e-9;               % 20 mm wide, 100 mm long strap, chapter on grounding
f = 1e8; Rstrip = r2D(3)*Rdc;
fprintf('   at %g MHz: R = %.4g mohm against omega*L = %.4g ohm (L = %g nH)\n', ...
       f/1e6, Rstrip*1e3, 2*pi*f*Lstrap, Lstrap*1e9);
fprintf('   ratio omega*L / R = %.4g = %.1f dB\n', ...
       2*pi*f*Lstrap/Rstrip, 20*log10(2*pi*f*Lstrap/Rstrip));

% ---- (e) the same thickness read as a shield ----
fprintf(['\n(e) a copper foil 0.15 mm thick read as', ...
         ' a shield (A_dB = 8.69 d/delta_s)\n']);
d = 0.15e-3;
for f = [1e6 1e8]
  fprintf(['   f = %9.3g Hz : d/delta_s = %8.3f,', ...
           ' A_dB = %8.1f dB\n'], f, ...
          d/delta_s(f,gam(1),mur(1)), ...
          8.686*d/delta_s(f,gam(1),mur(1)));
end

% ---- coordinates of the pgfplots figure ----
fp = logspace(1, 9, 161);
fprintf(['\n--- pgfplots coordinates, panel (a):', ...
         ' delta_s [mm] versus f [Hz] ---\n']);
for k = 1:3
  fprintf('\n%s:\n', name{k});
  fprintf('(%.4g,%.4g) ', ...
          [fp; delta_s(fp, gam(k), mur(k))*1e3]);
  fprintf('\n');
end
fprintf('\n--- pgfplots coordinates, panel (b): R_ac/R_dc versus f [Hz] ---\n');
for k = 1:3
  u = thk(k)./(2*delta_s(fp, gam(k), mur(k)));
  fprintf('\n%s (t = %.3f mm):\n', name{k}, thk(k)*1e3);
  fprintf('(%.4g,%.4g) ', [fp; real(zfun(u))]);
  fprintf('\n');
end

figure;
subplot(2,1,1);
for k = 1:3
  loglog(fp, delta_s(fp,gam(k),mur(k))*1e3); hold on;
end
grid on; ylabel('$\delta_s$ [mm]', 'Interpreter', 'latex');
legend(name, 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
subplot(2,1,2);
for k = 1:3
  u = thk(k)./(2*delta_s(fp,gam(k),mur(k)));
  loglog(fp, real(zfun(u))); hold on;
end
grid on; xlabel('$f$ [Hz]', 'Interpreter', 'latex');
ylabel('$R_{\mathrm{ac}}/R_{\mathrm{dc}}$', 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
