% cylindrical_shield_trefoil.m
% Lateral profile of the magnetic flux density produced by a trefoil
% three-phase line enclosed in a cylindrical aluminum or iron shield.
%
% MODEL.  The line is three filamentary currents of 400 A rms at 50 Hz,
% positive sequence, at the vertices of an equilateral triangle of side
% s = 2*48 mm (single-core cables of outer radius 48 mm, laid in contact).
% The field outside the shield is written as a series of circular harmonics
%
%     A_z(r,th) = sum_n r^(-n) [ a_n exp(j n th) + b_n exp(-j n th) ]
%
% whose coefficients a_n, b_n follow from the multipole expansion of the
% three line currents.  Each harmonic is attenuated by the shield by the
% complex factor S_n computed by SHELL_FACTOR, which is the EXACT solution of
% the magneto-quasistatic problem for a cylindrical shell of inner radius a1,
% outer radius a2, permeability mur and conductivity sigma: inside the wall
% A_z obeys the modified Bessel equation of order n with
% gamma = sqrt(j*omega*mu*sigma), and the four constants are fixed by the
% continuity of A_z and H_th at the two surfaces.  Nothing is assumed about
% the ratio between the wall thickness and the skin depth, which matters here
% because the iron wall is 8.4 skin depths thick at 50 Hz while the aluminum
% one is only 0.22.
%
% The plotted quantity is the rms resultant B = sqrt(|Bx|^2+|By|^2), the same
% quantity used in the two preceding figures of the section.
%
% The script prints the numbers quoted in the text, runs the checks on the
% limiting cases, and redraws the figure "Lateral profiles of magnetic flux
% density for the trefoil line with cylindrical Al or Fe shield".
%
% Requires: shell_factor.m, Bseries.m, Bfilaments.m
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

mu0   = 4*pi*1e-7;
f     = 50;                     % [Hz]
I     = 400;                    % rms phase current [A]
rc    = 48e-3;                  % outer radius of one cable [m]
s     = 2*rc;                   % spacing between cable axes [m]
rho0  = s/sqrt(3);              % circumradius of the trefoil [m]
d     = 3e-3;                   % wall thickness [m]
yobs  = 2.0;                    % height of the observation line [m]
xobs  = linspace(-2,2,161);     % [m]
Nh    = 14;                     % harmonics retained

sigAl = 2.8e7;  murAl = 1;
sigFe = 1.0e7;  murFe = 4000;

fprintf('trefoil: s = %.1f mm, circumradius rho0 = %.2f mm, I = %g A rms, f = %g Hz\n', ...
        1e3*s, 1e3*rho0, I, f);
fprintf('skin depth: Al %.2f mm (d/delta = %.2f), Fe %.3f mm (d/delta = %.2f)\n\n', ...
        1e3*sqrt(2/(2*pi*f*mu0*murAl*sigAl)), d/sqrt(2/(2*pi*f*mu0*murAl*sigAl)), ...
        1e3*sqrt(2/(2*pi*f*mu0*murFe*sigFe)), d/sqrt(2/(2*pi*f*mu0*murFe*sigFe)));

% ---- source: three filaments, positive sequence --------------------------
th0 = [pi/2, pi/2+2*pi/3, pi/2+4*pi/3];          % one cable on top
Ik  = I*exp(-1i*2*pi*(0:2)/3);
xk  = rho0*cos(th0);  yk = rho0*sin(th0);

% multipole coefficients (sum_k I_k = 0, so the ln r term is absent)
nn = (1:Nh).';
an = zeros(Nh,1);  bn = zeros(Nh,1);
for n = 1:Nh
  an(n) = mu0/(4*pi*n)*rho0^n*sum(Ik.*exp(-1i*n*th0));
  bn(n) = mu0/(4*pi*n)*rho0^n*sum(Ik.*exp( 1i*n*th0));
end

% ---- field from the series, with an arbitrary set of shielding factors:
%      Bseries.m; field of the filaments by the Biot-Savart law: Bfilaments.m

% ================= checks on the model ====================================
fprintf('--- checks -------------------------------------------------------\n');
one = ones(Nh,1);
B0s = Bseries(xobs, yobs*ones(size(xobs)), an, bn, one);
B0f = Bfilaments(xobs, yobs*ones(size(xobs)), xk, yk, Ik);
fprintf('1. unshielded: %d-harmonic series against Biot-Savart, max rel. error %.2e\n', ...
        Nh, max(abs(B0s-B0f)./B0f));

% the same routine must reproduce the trefoil curve of the preceding figures
rho3 = 0.30/sqrt(3);  I3 = 100*exp(-1i*2*pi*(0:2)/3);
x3 = rho3*cos(th0); y3 = rho3*sin(th0);
fprintf('2. trefoil, s = 30 cm, 100 A, B at 1 m above the axis = %.3f uT\n', ...
        1e6*Bfilaments(0,1,x3,y3,I3));
fprintf('   (the value of the figure "B at 1 m versus spacing" of this section)\n');

a = 0.30;  a1 = a-d/2;  a2 = a+d/2;
fprintf('3. sigma = 0, mur = 1 (no shield at all)     |S_1| = %.6f  (1)\n', ...
        abs(shell_factor(1,a1,a2,1,0,f)));
fprintf('4. wall thickness -> 0, aluminum             |S_1| = %.6f  (1)\n', ...
        abs(shell_factor(1,a-1e-12,a+1e-12,1,sigAl,f)));
fprintf('5. iron, f -> 0 (magnetostatic shielding)    |S_1| = %.3f\n', ...
        abs(shell_factor(1,a1,a2,murFe,sigFe,1e-9)));
fprintf('   thin-shell formula 1 + mur*d/(2a)               = %.3f\n', 1+murFe*d/(2*a));
fprintf('6. aluminum at 50 Hz                         |S_1| = %.3f\n', ...
        abs(shell_factor(1,a1,a2,murAl,sigAl,f)));
fprintf('   thin-shell formula |1 + j*w*sigma*d*mu0*a/2|    = %.3f\n', ...
        abs(1+1i*2*pi*f*sigAl*d*mu0*a/2));
fprintf('7. iron at 50 Hz, absorption only 8.686*d/delta    = %.1f dB\n', ...
        8.686*d/sqrt(2/(2*pi*f*mu0*murFe*sigFe)));
fprintf('   |S_1| of the exact solution                     = %.1f dB\n', ...
        20*log10(abs(shell_factor(1,a1,a2,murFe,sigFe,f))));
fprintf('------------------------------------------------------------------\n\n');

% ================= the six shielded cases =================================
cases = { 'Al', murAl, sigAl, 0.15;  'Al', murAl, sigAl, 0.30;  'Al', murAl, sigAl, 1.00;
          'Fe', murFe, sigFe, 0.15;  'Fe', murFe, sigFe, 0.30;  'Fe', murFe, sigFe, 1.00 };

fprintf('%-6s %6s %10s %10s %10s %10s %14s %12s %12s\n','shield','a [m]','|S_1|','|S_1| dB', ...
        '|S_2| dB','thin dB','B(0) [uT]','B(0)unsh/B(0)','SE(0) dB');
prof = zeros(size(cases,1), numel(xobs));
for c = 1:size(cases,1)
  mur = cases{c,2};  sig = cases{c,3};  a = cases{c,4};
  S = zeros(Nh,1);
  for n = 1:Nh, S(n) = shell_factor(n, a-d/2, a+d/2, mur, sig, f); end
  prof(c,:) = Bseries(xobs, yobs*ones(size(xobs)), an, bn, S);
  [~,i0] = min(abs(xobs));
  % thin-wall limit of the first harmonic: induced currents (non-magnetic
  % wall) or magnetostatic flux sheet (magnetic wall)
  if mur == 1, Sthin = abs(1 + 1i*2*pi*f*mu0*sig*d*a/2); else, Sthin = abs(1 + mur*d/(2*a)); end
  fprintf('%-6s %6.2f %10.4g %10.1f %10.1f %10.1f %14.4g %12.4g %12.1f\n', ...
      cases{c,1}, a, abs(S(1)), 20*log10(abs(S(1))), 20*log10(abs(S(2))), 20*log10(Sthin), ...
      1e6*prof(c,i0), B0s(i0)/prof(c,i0), 20*log10(B0s(i0)/prof(c,i0)));
end
[~,i0] = min(abs(xobs));
fprintf('\nunshielded B at x = 0, y = %.1f m : %.4g uT ; at x = 2 m : %.4g uT\n', ...
        yobs, 1e6*B0s(i0), 1e6*B0s(end));

% --- figure --------------------------------------------------------------
try, fig_style(); catch, end
figure(1); clf;
semilogy(xobs, 1e6*B0s, 'k-', 'LineWidth', 1.6); hold on;
sty = {'--','-.',':','--','-.',':'};
for c = 1:size(cases,1)
  semilogy(xobs, 1e6*prof(c,:), sty{c}, 'Color', [0 0 0]);
end
grid on; xlabel('$x\ [\mathrm{m}]$'); ylabel('$B\ [\mu\mathrm{T}]$');
legend([{'no shield'}, cellfun(@(m,a) sprintf('%s(%d)',m,round(100*a)), ...
        cases(:,1)', cases(:,4)', 'UniformOutput', false)], 'Location','southwest');
try, save_fig('cylindrical_shield_trefoil'); catch, end

% --- pgfplots coordinates ------------------------------------------------
fid = fopen('cylindrical_shield_trefoil.pgf','w');
fprintf(fid,'%% no shield\n\\addplot coordinates {');
fprintf(fid,'(%.4g,%.5g) ', [xobs; 1e6*B0s]);  fprintf(fid,'};\n\\addlegendentry{no shield}\n');
for c = 1:size(cases,1)
  fprintf(fid,'%% %s a = %g m\n\\addplot coordinates {', cases{c,1}, cases{c,4});
  fprintf(fid,'(%.4g,%.5g) ', [xobs; 1e6*prof(c,:)]);
  fprintf(fid,'};\n\\addlegendentry{%s(%d)}\n', cases{c,1}, round(100*cases{c,4}));
end
fclose(fid);
fprintf('\npgfplots coordinates written to cylindrical_shield_trefoil.pgf\n');
