% open_shield_flat_line.m
% Lateral profile of the magnetic flux density produced by a flat three-phase
% line screened by an OPEN shield, that is by a single flat plate laid above
% the conductors.
%
% MODEL.  The line is three filamentary currents of 100 A rms at 50 Hz,
% positive sequence, in a row at y = 0 with a spacing s = 30 cm, the same
% circuit as in the two preceding figures of the section.  The plate is
% w = 2 m wide, t = 3 mm thick, of infinite length, and lies at y = 10 cm.
%
% A closed shell is described by its circular harmonics; an open plate is not,
% and the induced current distribution has to be found.  Since the plate is
% thin compared with its width, the unknown is reduced to the current per unit
% width J(x) flowing along z, and the tangential electric field on the plate,
% E_z = -j*omega*A_z, is related to it by the surface impedance of a slab of
% thickness t excited from both sides,
%
%     Zs = gamma / ( 2*sigma*tanh(gamma*t/2) ),   gamma = sqrt(j*w*mu*sigma),
%
% which tends to the d.c. sheet resistance 1/(sigma*t) when t << delta and to
% the impedance of two parallel skin layers, gamma/(2*sigma), when t >> delta.
% Writing A_z as the sum of the source term and of the two-dimensional
% logarithmic potential of the induced currents gives the integral equation
%
%     Zs*J(x) + j*w*[ A_src(x) - mu0/(2*pi) Int J(x') ln|x-x'| dx' + C ] = 0 ,
%     Int J(x') dx' = 0   (the plate is isolated),
%
% which is discretised into N strips of equal width; the constant C, the gauge
% of the two-dimensional potential, is the extra unknown that goes with the
% zero-net-current constraint, and the self term of the logarithmic kernel is
% the mean of ln|x-x'| over a strip, ln(dx) - 3/2.  This is the same partial
% element idea used in the chapter on equivalent circuit models.
%
% What the model leaves out is the deviation of the flux by the magnetisation
% of the iron plate.  The omission is legitimate here because at 50 Hz the
% skin depth in iron with mur = 4000 is 0.36 mm against a thickness of 3 mm:
% the field reaches only a thin skin of the plate, the bulk is not magnetised,
% and the response of the material is entirely described by its surface
% impedance.
%
% The plotted quantity is the rms resultant B = sqrt(|Bx|^2+|By|^2).
%
% The script prints the numbers quoted in the text, runs the checks on the
% limiting cases, and redraws the figure "Lateral profiles of magnetic flux
% density for the flat line with an open shield".
%
% Requires: Bfilaments.m, Bfilc.m, plate_currents.m
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

mu0  = 4*pi*1e-7;
f    = 50;  w = 2*pi*f;
I    = 100;                       % rms phase current [A]
s    = 0.30;                      % spacing of the flat line [m]
wp   = 2.0;                       % width of the plate [m]
t    = 3e-3;                      % thickness of the plate [m]
ys   = 0.10;                      % height of the plate [m]
yobs = 1.0;                       % height of the observation line [m]
xobs = linspace(-1,1,161);
N    = 400;                       % strips

sigAl = 2.8e7;  murAl = 1;
sigFe = 1.0e7;  murFe = 4000;

xk = [-s 0 s];  yk = [0 0 0];
Ik = I*exp(-1i*2*pi*(0:2)/3);

fprintf('flat line: s = %g m, I = %g A rms, f = %g Hz\n', s, I, f);
fprintf('plate: %g m wide, %g mm thick, at y = %g m, %d strips\n', wp, 1e3*t, ys, N);
fprintf('skin depth: Al %.2f mm (t/delta = %.2f), Fe %.3f mm (t/delta = %.2f)\n\n', ...
    1e3*sqrt(2/(w*mu0*murAl*sigAl)), t/sqrt(2/(w*mu0*murAl*sigAl)), ...
    1e3*sqrt(2/(w*mu0*murFe*sigFe)), t/sqrt(2/(w*mu0*murFe*sigFe)));

% ---- field of a set of filaments: resultant, Bfilaments.m, and complex
%      components, Bfilc.m
% ---- solve for the induced currents: plate_currents.m -------------------

dxs = wp/N;  xc = (-wp/2 + dxs/2) + dxs*(0:N-1);
Zsf = @(mur,sig) sqrt(1i*w*mu0*mur*sig)/(2*sig*tanh(sqrt(1i*w*mu0*mur*sig)*t/2));

ZAl = Zsf(murAl,sigAl);  ZFe = Zsf(murFe,sigFe);
fprintf('surface impedance   Al  %.4g %+.4gj ohm/square   |Zs| = %.4g\n', real(ZAl), imag(ZAl), abs(ZAl));
fprintf('                    Fe  %.4g %+.4gj ohm/square   |Zs| = %.4g\n', real(ZFe), imag(ZFe), abs(ZFe));
fprintf('   (d.c. sheet resistance 1/(sigma*t): Al %.4g, Fe %.4g ohm/square)\n\n', ...
        1/(sigAl*t), 1/(sigFe*t));

% ================= checks =================================================
fprintf('--- checks -------------------------------------------------------\n');
B0 = Bfilaments(xobs, yobs*ones(size(xobs)), xk, yk, Ik);
fprintf('1. unshielded B at x = 0, y = 1 m = %.4f uT\n', 1e6*B0(81));
fprintf('   (the value of the figure "lateral profile without shield" of this section)\n');

Iz = plate_currents(Zsf(1,1), N, wp, ys, xk, yk, Ik, f);      % sigma = 1 S/m
Bz = Bfilaments(xobs, yobs*ones(size(xobs)), [xk xc], [yk ys*ones(1,N)], [Ik(:).' Iz(:).']);
fprintf('2. sigma -> 0 (1 S/m): max |B/B_unshielded - 1| = %.2e\n', ...
        max(abs(Bz./B0-1)));

Ip = plate_currents(0, N, wp, ys, xk, yk, Ik, f);             % perfect conductor
xe = xc(1:end-1) + dxs/2;                       % strip boundaries: no filament there
[~,by ] = Bfilc(xe, ys*ones(size(xe)), [xk xc], [yk ys*ones(1,N)], [Ik(:).' Ip(:).']);
[~,bys] = Bfilc(xe, ys*ones(size(xe)), xk, yk, Ik);
fprintf('3. Zs = 0 (perfect conductor): max |B_normal| on the plate / max |B_normal,src| = %.2e\n', ...
        max(abs(by))/max(abs(bys)));
fprintf('   (the normal component must vanish on a perfectly conducting sheet)\n');
fprintf('4. net induced current  Al %.2e A,  Fe %.2e A  (must be zero)\n', ...
        abs(sum(plate_currents(ZAl,N,wp,ys,xk,yk,Ik,f))), ...
        abs(sum(plate_currents(ZFe,N,wp,ys,xk,yk,Ik,f))));
for Nt = [100 200 400 800]
  It = plate_currents(ZAl, Nt, wp, ys, xk, yk, Ik, f);
  dt = wp/Nt;  xt = (-wp/2+dt/2)+dt*(0:Nt-1);
  Bt = Bfilaments(0, yobs, [xk xt], [yk ys*ones(1,Nt)], [Ik(:).' It(:).']);
  fprintf('5. mesh convergence: N = %4d  ->  B(0) = %.6f uT\n', Nt, 1e6*Bt);
end
Ia = plate_currents(ZAl,N,wp,ys,xk,yk,Ik,f);
fprintf('6. power dissipated in the aluminium plate %.4g W/m (must be > 0)\n', ...
        sum(real(ZAl/dxs)*abs(Ia).^2));
fprintf('------------------------------------------------------------------\n\n');

% ================= the two shielded cases =================================
prof = zeros(2, numel(xobs));  lab = {'iron','aluminium'};
Zl   = {ZFe, ZAl};
for c = 1:2
  Ic = plate_currents(Zl{c}, N, wp, ys, xk, yk, Ik, f);
  prof(c,:) = Bfilaments(xobs, yobs*ones(size(xobs)), [xk xc], [yk ys*ones(1,N)], [Ik(:).' Ic(:).']);
  fprintf('%-10s : total induced current per unit length %.3g A (rms), max |J| = %.4g A/m\n', ...
          lab{c}, sum(abs(Ic)), max(abs(Ic))/dxs);
  fprintf('%-10s : B(0) = %.4f uT, shielding factor at x = 0 : %.2f (%.1f dB)\n', ...
          lab{c}, 1e6*prof(c,81), B0(81)/prof(c,81), 20*log10(B0(81)/prof(c,81)));
  fprintf('%-10s : B(+-1 m) = %.4f uT, shielding factor %.2f\n\n', ...
          lab{c}, 1e6*prof(c,1), B0(1)/prof(c,1));
end
fprintf('unshielded: B(0) = %.3f uT, B(+-1 m) = %.3f uT\n', 1e6*B0(81), 1e6*B0(1));

% --- figure --------------------------------------------------------------
try, fig_style(); catch, end
figure(1); clf;
plot(xobs, 1e6*B0, 'k-', 'LineWidth', 1.6); hold on;
plot(xobs, 1e6*prof(1,:), 'k--');
plot(xobs, 1e6*prof(2,:), 'k-.');
grid on; xlabel('$x\ [\mathrm{m}]$'); ylabel('$B\ [\mu\mathrm{T}]$');
legend({'no shield','iron','aluminium'}, 'Location','southwest');
try, save_fig('open_shield_flat_line'); catch, end

% --- pgfplots coordinates ------------------------------------------------
fid = fopen('open_shield_flat_line.pgf','w');
nm = {'no shield','iron plate','aluminium plate'};
dat = [1e6*B0; 1e6*prof];
for c = 1:3
  fprintf(fid,'%% %s\n\\addplot coordinates {', nm{c});
  fprintf(fid,'(%.4g,%.5g) ', [xobs; dat(c,:)]);
  fprintf(fid,'};\n\\addlegendentry{%s}\n', nm{c});
end
fclose(fid);
fprintf('\npgfplots coordinates written to open_shield_flat_line.pgf\n');
