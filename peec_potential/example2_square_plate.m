%% =======================================================
%  Example 2 - Capacitance of an isolated square plate
%
%  Companion code for "Teaching Capacitance Extraction
%  with PEEC" (submitted to IEEE Transactions on
%  Education), Section VI.
%
%  A zero-thickness square plate of side a is held at
%  V = 1 V and its capacitance to infinity is extracted
%  with the PEEC pipeline
%
%      v = P q  ->  q = P^(-1) A V  ->  Q = A' q
%               ->  C = A' P^(-1) A
%
%  which for a single conductor reduces to
%  C = 1' * (P \ 1). The plate is the smallest problem
%  in which every ingredient of the method is exercised
%  at once: the self coefficients on the diagonal, the
%  mutual coefficients between coplanar panels off the
%  diagonal, and the equipotential constraint that turns
%  P into a capacitance.
%
%  The example is also the natural place to show WHY the
%  mesh matters. The surface charge density of a plate at
%  constant potential is singular at the edges (it
%  behaves as 1/sqrt(distance from the edge)), so a
%  uniform mesh converges slowly, whereas a mesh refined
%  towards the edges reaches the same accuracy with far
%  fewer unknowns. This is the electric-field counterpart
%  of the graded cross-sectional mesh used for skin
%  effect in the companion paper on partial inductances.
%
%  Reference value: the "unit square plate" is a
%  classical benchmark of numerical electrostatics; the
%  best available estimate is
%      C = 0.36679 * 4 pi eps0 * a
%  (40.81 pF for a = 1 m), see F. H. Read, J. Comput.
%  Phys. 133, 1-5 (1997), consistent with the earlier
%  values 0.3667-0.3670 of Reitan-Higgins (1951) and Goto
%  et al. (1992). The PEEC sequences below converge
%  monotonically to it.
%
%  Uses the function files uniform_edges.m,
%  graded_edges.m, plate_capacitance.m (which calls
%  p_matrix_planar.m and p_rect.m), patch_map.m and
%  draw_mesh.m of this folder.
%
%  Runtime: about 16 minutes in Octave (the finest mesh
%  has 4096 unknowns).
%  Figures saved in ./figures.
% ========================================================
clear; close all; clc;
paperStyle();

eps0 = 8.8541878128e-12;  % vacuum permittivity [F/m]
a    = 1.0;               % plate side [m]
% normalization: C = kappa_C * 4 pi eps0 a
Cnorm = 4*pi*eps0*a;
Cref  = 0.36679*Cnorm;    % literature value (Read, 1997)

%% ------------------------------------------------------
%  Mesh sequences
%  ------------------------------------------------------
% panels per side (21, 22: the uniform mesh crosses 1 %)
nlist = [4 6 8 12 16 20 21 22 26 32 40 52 64];

Cu = zeros(size(nlist));  Nu = zeros(size(nlist));
ku = zeros(size(nlist));
Cg = zeros(size(nlist));  Ng = zeros(size(nlist));
kg = zeros(size(nlist));

fprintf(['--- capacitance of an isolated square ', ...
         'plate, a = %.3g m ---------\n'], a);
fprintf('%5s %8s %14s %10s %14s %10s\n', ...
        'n', 'unknowns', ...
        'C uniform [pF]', 'cond(P)', ...
        'C graded [pF]', 'cond(P)');

for i = 1:numel(nlist)
    n = nlist(i);

    % ---- uniform mesh ---------------------------------
    e = uniform_edges(a, n);
    [Cu(i), ku(i)] = plate_capacitance(e, e);
    Nu(i) = n^2;

    % ---- edge-refined (Chebyshev-Lobatto) mesh --------
    e = graded_edges(a, n);
    [Cg(i), kg(i), qg, xg, yg, wg, lg] = ...
        plate_capacitance(e, e);
    Ng(i) = n^2;

    fprintf('%5d %8d %14.4f %10.1e %14.4f %10.1e\n', ...
            n, n^2, Cu(i)*1e12, ku(i), ...
            Cg(i)*1e12, kg(i));
end
fprintf('\n');

%% ------------------------------------------------------
%  Comparison with the literature value
%  ------------------------------------------------------
fprintf(['--- comparison with the reference value ', ...
         '--------------------------\n']);
fprintf(['reference C_ref = 0.36679 * 4 pi eps0 a', ...
         ' = %.3f pF\n'], Cref*1e12);
fprintf(['finest graded mesh  (%4d unknowns): ', ...
         '%.4f pF (%+.3f %%)\n'], ...
        Ng(end), Cg(end)*1e12, ...
        100*(Cg(end)-Cref)/Cref);
fprintf(['finest uniform mesh (%4d unknowns): ', ...
         '%.4f pF (%+.3f %%)\n'], ...
        Nu(end), Cu(end)*1e12, ...
        100*(Cu(end)-Cref)/Cref);
% observed order of convergence in the number of
% unknowns, from the last three meshes of each
% sequence: |C - Cref| ~ N^(-p)
pu = -polyfit(log(Nu(end-2:end)), ...
              log(abs(Cu(end-2:end)-Cref)), 1);
pg = -polyfit(log(Ng(end-2:end)), ...
              log(abs(Cg(end-2:end)-Cref)), 1);
fprintf(['observed convergence order in N_p  : ', ...
         '%.2f (uniform), %.2f (graded)\n\n'], ...
        pu(1), pg(1));
Cinf = Cref;

% unknowns needed by each mesh to stay within 1 % of
% the reference value
tol = 1;
iu = find(100*abs(Cu-Cinf)/Cinf < tol, 1, 'first');
ig = find(100*abs(Cg-Cinf)/Cinf < tol, 1, 'first');
fprintf(['--- cost of the %g %% accuracy target ', ...
         '----------------------------\n'], tol);
if isempty(iu)
    fprintf(['uniform mesh : not reached with up ', ...
             'to %d unknowns\n'], Nu(end));
else
    fprintf('uniform mesh : %d unknowns (n = %d)\n', ...
            Nu(iu), nlist(iu));
end
fprintf('graded  mesh : %d unknowns (n = %d)\n', ...
        Ng(ig), nlist(ig));
if ~isempty(iu)
    fprintf('saving       : %.1fx fewer unknowns\n\n', ...
            Nu(iu)/Ng(ig));
else
    fprintf('\n');
end

%% ------------------------------------------------------
%  Figures
%  ------------------------------------------------------
f1 = figure('Units','centimeters', ...
            'Position',[2 2 9 7.5]);
loglog(Nu, 100*abs(Cu-Cinf)/Cinf, 'o-', ...
       Ng, 100*abs(Cg-Cinf)/Cinf, 's--');
hold on;
yline(1, ':', 'LineWidth', 1.2, ...
      'HandleVisibility','off');
grid on; box on;
xlabel('Number of unknowns $N_p$');
ylabel('Relative error on $C$ [\%]');
legend({'uniform mesh', 'edge-refined mesh'}, ...
       'Location','southwest');
save_fig(f1, 'plate_convergence');

% charge density of the finest graded mesh: q_j/A_j,
% normalized to the mean density Q/a^2 and shown on a
% logarithmic colour scale (the corner panels carry a
% density one order of magnitude above the mean, which
% a linear scale would flatten)
f2 = figure('Units','centimeters', ...
            'Position',[2 2 9 7.5]);
sigma  = qg./(wg.*lg);
sigma0 = sum(qg)/a^2;
patch_map(xg, yg, wg, lg, log10(sigma/sigma0));
axis equal tight; box on;
xlabel('$x/a$'); ylabel('$y/a$');
clim([-0.4 1.2]);
cb = colorbar; cb.Label.Interpreter = 'latex';
cb.Label.String = ...
    '$\log_{10}(\sigma/\sigma_{\rm mean})$';
save_fig(f2, 'plate_charge_density');

% cut of the charge density along the centre line
% y = 0, against the edge singularity
% sigma ~ 1/sqrt(a/2 - |x|)
f4 = figure('Units','centimeters', ...
            'Position',[2 2 9 7.5]);
sel = abs(yg) == min(abs(yg));
[xs, is] = sort(xg(sel));  ss = sigma(sel);
ss = ss(is);
semilogy(xs/a, ss/sigma0, 'o-');
grid on; box on;
xlabel('$x/a$ (centre line $y=0$)');
ylabel('$\sigma/\sigma_{\rm mean}$');
save_fig(f4, 'plate_charge_cut');

% the two meshes side by side
f3 = figure('Units','centimeters', ...
            'Position',[2 2 12 6]);
subplot(1,2,1); draw_mesh(uniform_edges(a,20));
title('uniform');
subplot(1,2,2); draw_mesh(graded_edges(a,20));
title('edge-refined');
save_fig(f3, 'plate_meshes');

fprintf('Figures saved in ./figures\n');
