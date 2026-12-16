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
% ONE UNKNOWN (plate_currents.m).  Since the plate is thin compared with its
% width, the unknown is reduced to the current per unit width J(x), related to
% the tangential electric field E_z = -j*omega*A_z by the surface impedance of
% a slab of thickness t excited from both sides,
%
%     Zs = gamma / ( 2*sigma*tanh(gamma*t/2) ),   gamma = sqrt(j*w*mu*sigma),
%
% and A_z is the sum of the source term and of the logarithmic potential of
% the induced currents:
%
%     Zs*J(x) + j*w*[ A_src(x) - mu0/(2*pi) Int J(x') ln|x-x'| dx' + C ] = 0 ,
%     Int J(x') dx' = 0   (the plate is isolated).
%
% The model assumes that the plate carries current but no flux along itself,
% so that A_z is the same on its two faces.  This is true for aluminum, a
% fifth of a skin depth thick, and FALSE for iron: with mur = 4000 the flux
% enters the lower face and runs along the plate inside a skin of 0.36 mm,
% and the one-unknown model underestimates the shielding of the iron plate
% by more than 10 dB.
%
% TWO UNKNOWNS (plate_two_unknowns.m, plate_field.m).  On each strip the
% unknowns are the current K (a single layer, which makes H_x jump) and the
% jump D of A_z across the plate (a double layer, the flux carried); the two
% faces are linked through the thickness by the cosh/sinh matrix of a uniform
% line of propagation constant gamma.  For aluminum the two models agree; for
% iron only the second is right, as the comparison with the exact solution
% of the infinite slab (slab_infinite_B.m) and with a full two-dimensional
% finite-difference solution (iron 2.03 uT, aluminum 1.22 uT at the point
% above the middle conductor, computed separately) shows.
%
% The plotted quantity is the rms resultant B = sqrt(|Bx|^2+|By|^2).
%
% The script prints the numbers quoted in the text and in the tables "the
% open plate ... computed in different ways" and "the two mechanisms in the
% iron plate", runs the checks on the limiting cases, and redraws the figure
% "Lateral profile of the flux density 1 m above the flat three-phase circuit
% ... open shield" with the two-unknown model.
%
% Requires: Bfilaments.m, Bfilc.m, plate_currents.m, plate_two_unknowns.m,
%           plate_field.m, slab_infinite_B.m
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
fprintf('6. power dissipated in the aluminum plate %.4g W/m (must be > 0)\n', ...
        sum(real(ZAl/dxs)*abs(Ia).^2));
fprintf('------------------------------------------------------------------\n\n');

% ================= one unknown against two unknowns ======================
N2 = 800;  dx2 = wp/N2;
fprintf('--- B at x = 0, y = 1 m [uT] ------------------------------------\n');
fprintf('%-34s %10s %10s\n', '', 'aluminum', 'iron');
B1 = zeros(1,2);  B2 = zeros(1,2);  mats = [murAl sigAl; murFe sigFe];
for c = 1:2
    Ic = plate_currents(Zsf(mats(c,1),mats(c,2)), N, wp, ys, xk, yk, Ik, f);
    B1(c) = Bfilaments(0, yobs, [xk xc], [yk ys*ones(1,N)], [Ik(:).' Ic(:).']);
    [Is2, Dj2, xc2] = plate_two_unknowns(mats(c,1), mats(c,2), N2, wp, t, ys, xk, yk, Ik, f);
    B2(c) = plate_field(0, yobs, xk, yk, Ik, xc2, ys, dx2, Is2, Dj2);
end
fprintf('%-34s %10.3f %10.3f\n', 'no plate', 1e6*B0(81), 1e6*B0(81));
fprintf('%-34s %10.3f %10.3f\n', 'w = 2 m, one unknown', 1e6*B1);
fprintf('%-34s %10.3f %10.3f\n', 'w = 2 m, two unknowns', 1e6*B2);
for ww = [5 20]
    Nw = 1000*(ww == 5) + 2000*(ww == 20);  Bw = zeros(1,2);
    for c = 1:2
        [Isw, Djw, xcw, dxw] = plate_two_unknowns(mats(c,1), mats(c,2), Nw, ww, t, ys, xk, yk, Ik, f);
        Bw(c) = plate_field(0, yobs, xk, yk, Ik, xcw, ys, dxw, Isw, Djw);
    end
    fprintf('%-34s %10.3f %10.4f\n', sprintf('w = %d m, two unknowns', ww), 1e6*Bw);
end
fprintf('%-34s %10.3f %10.4f\n', 'infinite slab, exact', ...
        1e6*slab_infinite_B(murAl, sigAl, t, ys, xk, Ik, f, 0, yobs), ...
        1e6*slab_infinite_B(murFe, sigFe, t, ys, xk, Ik, f, 0, yobs));
fprintf('\n--- the two mechanisms in the iron plate (w = 2 m, two unknowns) -\n');
cases = {'conductivity only (mur = 1)', 1, sigFe; 'permeability only (sigma -> 0)', murFe, 1e-3; ...
         'both', murFe, sigFe};
for c = 1:3
    [Isc, Djc, xcc] = plate_two_unknowns(cases{c,2}, cases{c,3}, N2, wp, t, ys, xk, yk, Ik, f);
    Bc = plate_field(0, yobs, xk, yk, Ik, xcc, ys, dx2, Isc, Djc);
    fprintf('%-32s B = %.3f uT, SE = %.1f dB\n', cases{c,1}, 1e6*Bc, 20*log10(B0(81)/Bc));
end
fprintf('%-32s B = %.3f uT, SE = %.1f dB\n\n', 'one-unknown model', 1e6*B1(2), 20*log10(B0(81)/B1(2)));

% ================= profiles with the two-unknown model ======================
prof = zeros(2, numel(xobs));  lab = {'iron','aluminum'};  ord = [2 1];
for c = 1:2
    q = ord(c);
    [Isc, Djc, xcc] = plate_two_unknowns(mats(q,1), mats(q,2), N2, wp, t, ys, xk, yk, Ik, f);
    prof(c,:) = plate_field(xobs, yobs*ones(size(xobs)), xk, yk, Ik, xcc, ys, dx2, Isc, Djc);
    [Bm, im] = max(prof(c,:));
    fprintf('%-10s : worst value of the profile %.3f uT at x = %.3f m, %.1f dB below the unshielded maximum\n', ...
            lab{c}, 1e6*Bm, xobs(im), 20*log10(max(B0)/Bm));
    fprintf('%-10s : B(-1 m) = %.3f uT, B(+1 m) = %.3f uT\n', lab{c}, 1e6*prof(c,1), 1e6*prof(c,end));
end
fprintf('unshielded: B(0) = %.3f uT, B(+-1 m) = %.3f uT\n', 1e6*B0(81), 1e6*B0(1));

% --- figure --------------------------------------------------------------
try, fig_style(); catch, end
figure(1); clf;
semilogy(xobs, 1e6*B0, 'k-', 'LineWidth', 1.6); hold on;
semilogy(xobs, 1e6*prof(1,:), 'k--');
semilogy(xobs, 1e6*prof(2,:), 'k:');
grid on; xlim([-1 1]); ylim([0.3 20]);
xlabel('$x\ [\mathrm{m}]$'); ylabel('$B\ [\mu\mathrm{T}]$');
legend({'no shield','iron plate','aluminum plate'}, 'Location','south', 'Orientation','horizontal');
try, save_fig('open_shield_flat_line'); catch, end

% --- pgfplots coordinates ------------------------------------------------
fid = fopen('open_shield_flat_line.pgf','w');
nm = {'no shield','iron plate','aluminum plate'};
dat = [1e6*B0; 1e6*prof];
for c = 1:3
  fprintf(fid,'%% %s\n\\addplot coordinates {', nm{c});
  fprintf(fid,'(%.4g,%.5g) ', [xobs; dat(c,:)]);
  fprintf(fid,'};\n\\addlegendentry{%s}\n', nm{c});
end
fclose(fid);
fprintf('\npgfplots coordinates written to open_shield_flat_line.pgf\n');
