%% =======================================================
%  Internal impedance of a conductor with RECTANGULAR
%  cross section discretized with a NON-UNIFORM
%  (edge/corner-refined) mesh.
%
%  Companion code for the paper
%  "Partial Inductances: ..." (IEEE Trans. on Education)
%
%  The cross section (w x t) is discretized with a
%  graded mesh: the cell size is minimum at the four
%  edges/corners (where the current crowds at high
%  frequency because of the skin effect) and grows
%  geometrically towards the center of the cross
%  section. This captures the skin effect accurately
%  while using far fewer cells than a uniform mesh with
%  the same minimum cell size.
%
%  Each elementary bar (cell) i is described by its DC
%  resistance
%     R_i = len/(gamma*dy_i*dz_i)
%  and by self/mutual partial inductances L_pij computed
%  with the exact Hoer-Love closed-form expression for
%  two parallel rectangular bars (valid also for cells
%  of DIFFERENT cross section, as required by the
%  non-uniform mesh).
%
%  The equivalent impedance is obtained as in the paper:
%     Z(s) = diag(R) + s*Lp,   V_i = V (parallel
%     connection)
%     Yeq(s) = sum_i sum_j inv(Z)_ij = 1'*(Z\1),
%     Zeq = 1/Yeq
%  and finally
%     R(w) = real(Zeq),  L(w) = imag(Zeq)/w.
%
%  A uniform mesh with the same minimum cell size is
%  also solved and used as reference to show that the
%  graded mesh achieves the same accuracy with a much
%  smaller number of unknowns.
%
%  Uses the function files graded_grid.m,
%  build_cells.m, assemble_RLp.m, Lp_HoerLove.m (with
%  fHL.m, logterm.m, atanterm.m), Lp_self_Ruehli.m,
%  sweep_Zeq.m, plot_mesh.m and set_latex_axes.m of
%  this folder.
% ========================================================
clear; close all; clc;

%% ------------------------- Input data -----------------
mu0    = 4*pi*1e-7;      % vacuum permeability [H/m]
gamma  = 5.8e7;          % copper conductivity [S/m]

w      = 0.5e-3;         % cross-section width  [m]
t      = 0.5e-3;         % cross-section thickness [m]
len    = 5e-3;           % conductor length [m]

fmin   = 1e3;            % minimum frequency [Hz]
fmax   = 10e6;           % maximum frequency [Hz]
Nf     = 31;             % number of frequency samples
f      = logspace(log10(fmin), log10(fmax), Nf);

% edge cell size = kdelta*delta(fmax), kdelta < 1
kdelta = 0.5;
% geometric grading ratio (>1) towards the center
rg     = 1.4;

% Skin depth at the maximum frequency -> minimum (edge)
% cell size
delta_max = 1/sqrt(pi*mu0*gamma*fmax);
dmin      = kdelta*delta_max;

fprintf('Skin depth at %.3g MHz: %.3g um\n', ...
        fmax/1e6, delta_max*1e6);
fprintf('Edge (minimum) cell size: %.3g um\n\n', ...
        dmin*1e6);

%% ---------------- Non-uniform (graded) mesh -----------
% 1-D graded grids along y and z; their tensor product
% automatically yields the smallest cells at the four
% corners, elongated small cells along the edges and
% large cells in the center.
ye  = graded_grid(w, dmin, rg);
ze  = graded_grid(t, dmin, rg);
msh = build_cells(ye, ze);

fprintf('Graded mesh : %d x %d = %d cells\n', ...
        numel(ye)-1, numel(ze)-1, msh.N);

%% ---------------- Uniform reference mesh --------------
% Same minimum cell size everywhere (this is the mesh
% one would need without grading in order to resolve
% the skin depth at fmax).
Ny_u  = ceil(w/dmin);
Nz_u  = ceil(t/dmin);
ye_u  = linspace(0, w, Ny_u+1);
ze_u  = linspace(0, t, Nz_u+1);
msh_u = build_cells(ye_u, ze_u);

fprintf('Uniform mesh: %d x %d = %d cells\n', ...
        Ny_u, Nz_u, msh_u.N);
fprintf('Cell reduction factor: %.1f\n\n', msh_u.N/msh.N);

%% ---------------- Validation of the Lp formulas -------
% (a) Self partial inductance: Hoer-Love (this code) vs
%     Ruehli closed form used in the paper. Paper
%     example: 10 x 1 x 0.05 mm -> 6.96 nH.
Ls_R  = Lp_self_Ruehli(10e-3, 1e-3, 0.05e-3, mu0);
Ls_HL = Lp_HoerLove(1e-3, 0.05e-3, 1e-3, 0.05e-3, ...
                    0, 0, 10e-3, mu0);
fprintf('Validation (self Lp, bar 10 x 1 x 0.05 mm):\n');
fprintf('  Ruehli closed form : %.4f nH\n', Ls_R*1e9);
fprintf('  Hoer-Love formula  : %.4f nH\n', Ls_HL*1e9);

% (b) Mutual partial inductance of two distant bars vs
%     the filament approximation (two parallel
%     filaments through the bar centers).
dd    = 0.2e-3;   aa = 10e-6;
Lm_HL  = Lp_HoerLove(aa, aa, aa, aa, dd, 0, len, mu0);
Lm_fil = mu0/(2*pi)*len*(log(len/dd ...
         + sqrt((len/dd)^2+1)) ...
         + dd/len - sqrt((dd/len)^2+1));
fprintf(['Validation (mutual Lp, two 10 um bars, ', ...
         'd = 0.2 mm):\n']);
fprintf('  Hoer-Love formula  : %.4f nH\n', Lm_HL*1e9);
fprintf('  Filament formula   : %.4f nH\n\n', Lm_fil*1e9);

%% ---------------- Assembly and frequency sweep --------
fprintf(['Assembling and solving (graded mesh, ', ...
         'N = %d) ...\n'], msh.N);
tic;
[Rv, Lp]   = assemble_RLp(msh, len, gamma, mu0);
ta_g = toc;                % assembly time, graded
tic;
[Zeq, Ic]  = sweep_Zeq(Rv, Lp, f);
ts_g = toc;                % sweep time, graded
tg = ta_g + ts_g;
fprintf('  done in %.1f s\n', tg);

fprintf(['Assembling and solving (uniform mesh, ', ...
         'N = %d) ...\n'], msh_u.N);
tic;
[Rv_u, Lp_u] = assemble_RLp(msh_u, len, gamma, mu0);
ta_u = toc;                % assembly time, uniform
tic;
[Zeq_u, ~]   = sweep_Zeq(Rv_u, Lp_u, f);
ts_u = toc;                % sweep time, uniform
tu = ta_u + ts_u;
fprintf('  done in %.1f s\n\n', tu);

% Resistance and inductance vs frequency (paper, eq.
% R(w), L(w))
Rf   = real(Zeq);    Lf   = imag(Zeq)  ./(2*pi*f);
Rf_u = real(Zeq_u);  Lf_u = imag(Zeq_u)./(2*pi*f);

R_DC = len/(gamma*w*t);  % DC resistance (uniform current)

errR = max(abs(Rf - Rf_u)./Rf_u);
errL = max(abs(Lf - Lf_u)./Lf_u);
rmsR = sqrt(mean(((Rf - Rf_u)./Rf_u).^2));
rmsL = sqrt(mean(((Lf - Lf_u)./Lf_u).^2));
fprintf(['Graded vs uniform (mesh-convergence ', ...
         'check): R rms %.3f %%, L rms %.3f %%\n'], ...
        rmsR*100, rmsL*100);
fprintf(['Timings [s]: graded  assembly %.2f  ', ...
         'sweep %.2f | uniform assembly %.1f  ', ...
         'sweep %.1f\n'], ...
        ta_g, ts_g, ta_u, ts_u);
fprintf(['Dense storage Z (complex): graded ', ...
         '%.2f MB, uniform %.1f MB\n'], ...
        msh.N^2*16/1e6, msh_u.N^2*16/1e6);
fprintf(['R_DC = %.4g mOhm,  ', ...
         'R(graded, fmin) = %.4g mOhm\n'], ...
        R_DC*1e3, Rf(1)*1e3);
fprintf(['Max deviation graded vs uniform:  ', ...
         'R: %.2f %%   L: %.2f %%\n'], ...
        errR*100, errL*100);
fprintf(['CPU time: graded %.1f s,  uniform %.1f s ', ...
         '(speed-up %.1fx)\n'], ...
        tg, tu, tu/tg);

%% ---------------- Plots -------------------------------
% All the figures use the LaTeX interpreter. The
% internal font sizes are chosen so that the PRINTED
% sizes in the paper are identical for all the figures
% (ticks ~7.5 pt, labels ~9.2 pt on the printed page, as
% in the cylindrical-conductor figures): the R/L plots
% keep 13/16 pt on the default 420 pt canvas included at
% 8.5 cm, while the mesh and |J| figures compensate for
% their different inclusion widths (5.8 cm and 8.5 cm
% of tightly-cropped PNGs, respectively).
% R and L versus frequency (EPS)
FS_TICK = 13;    FS_LAB = 16;
% mesh figure (PNG at 5.8 cm)
FS_TICK_M = 11;  FS_LAB_M = 13.5;
% |J| map (PNG at 8.5 cm)
FS_TICK_J = 15;  FS_LAB_J = 18.5;

% (1) The two meshes, stacked vertically
figure('Color','w','Position',[50 50 460 760]);
subplot(2,1,1); plot_mesh(msh);
title(sprintf('Graded mesh, $N = %d$', msh.N), ...
      'Interpreter','latex','FontSize',FS_LAB_M);
set_latex_axes(gca, FS_TICK_M, FS_LAB_M);
subplot(2,1,2); plot_mesh(msh_u);
title(sprintf('Uniform mesh, $N = %d$', msh_u.N), ...
      'Interpreter','latex','FontSize',FS_LAB_M);
set_latex_axes(gca, FS_TICK_M, FS_LAB_M);
exportgraphics(gcf, 'Mesh_rect_graded_vs_uniform.png', ...
               'Resolution', 200);

% (2) Resistance vs frequency
figure('Color','w');
loglog(f, Rf_u*1e3, 'b-', 'LineWidth', 1.5);
hold on; grid on;
loglog(f, Rf*1e3,  'ro', 'MarkerSize', 5);
loglog(f, R_DC*ones(size(f))*1e3, 'k--', ...
       'LineWidth', 1);
xlabel('Frequency [Hz]', 'Interpreter','latex', ...
       'FontSize',FS_LAB);
ylabel('Resistance [m$\Omega$]', ...
       'Interpreter','latex','FontSize',FS_LAB);
legend({sprintf('Uniform mesh ($N = %d$)', msh_u.N), ...
        sprintf('Graded mesh ($N = %d$)',  msh.N), ...
        '$R_{DC}$'}, ...
       'Interpreter','latex','FontSize',FS_TICK, ...
       'Location','northwest');
set_latex_axes(gca, FS_TICK, FS_LAB);
exportgraphics(gcf, 'R_rect_graded.png', ...
               'Resolution', 200);
print('-depsc2', 'R_rect_graded.eps');

% (3) Inductance vs frequency
figure('Color','w');
semilogx(f, Lf_u*1e9, 'b-', 'LineWidth', 1.5);
hold on; grid on;
semilogx(f, Lf*1e9,  'ro', 'MarkerSize', 5);
xlabel('Frequency [Hz]', 'Interpreter','latex', ...
       'FontSize',FS_LAB);
ylabel('Inductance [nH]', 'Interpreter','latex', ...
       'FontSize',FS_LAB);
legend({sprintf('Uniform mesh ($N = %d$)', msh_u.N), ...
        sprintf('Graded mesh ($N = %d$)',  msh.N)}, ...
       'Interpreter','latex','FontSize',FS_TICK, ...
       'Location','northeast');
set_latex_axes(gca, FS_TICK, FS_LAB);
exportgraphics(gcf, 'L_rect_graded.png', ...
               'Resolution', 200);
print('-depsc2', 'L_rect_graded.eps');

% (4) Current density magnitude at fmax (skin effect
% visualization). The cell values are interpolated on a
% fine regular grid and rendered with interpolated
% shading, so that the individual cells are not visible
% in the color map.
% |I_i|/A_i, V = 1 V applied
Jmag = abs(Ic)./(msh.dy.*msh.dz);
Jn   = Jmag/max(Jmag);
yc   = msh.y0 + msh.dy/2;     % cell centers
zc   = msh.z0 + msh.dz/2;
Fi   = scatteredInterpolant(yc, zc, Jn, ...
                            'natural', 'nearest');
[Yq, Zq] = meshgrid(linspace(0, w, 400), ...
                    linspace(0, t, 400));
Jq   = Fi(Yq, Zq);
figure('Color','w');
pcolor(Yq*1e3, Zq*1e3, Jq); shading interp;
axis equal tight;
xlabel('y [mm]', 'Interpreter','latex', ...
       'FontSize',FS_LAB_J);
ylabel('z [mm]', 'Interpreter','latex', ...
       'FontSize',FS_LAB_J);
title(sprintf('$|J|$ (normalized) at $f = %.3g$ MHz', ...
              fmax/1e6), ...
      'Interpreter','latex','FontSize',FS_LAB_J);
cb = colorbar;
set(cb, 'TickLabelInterpreter','latex', ...
    'FontSize',FS_TICK_J);
set_latex_axes(gca, FS_TICK_J, FS_LAB_J);
exportgraphics(gcf, 'J_rect_graded_fmax.png', ...
               'Resolution', 200);

fprintf('\nFigures saved in %s\n', pwd);
