%% =======================================================
%  Example 1 - The coefficient of potential of a
%              rectangular panel
%
%  Companion code for "Teaching Capacitance Extraction
%  with PEEC" (submitted to IEEE Transactions on
%  Education), Section V.
%
%  The script answers three questions that students
%  invariably ask when they first meet the double
%  surface integral
%
%      P_ij = 1/(4 pi eps) 1/(Ai Aj)
%             * int_Si int_Sj 1/R dS' dS
%
%   (a) is the closed-form expression really equal to
%       the integral?
%       -> P_RECT is compared with a 4-D Gauss-Legendre
%          quadrature of the same integral, and with the
%          charge-conservation identity obtained by
%          splitting a panel into four sub-panels;
%
%   (b) how large is the self term, and why can it not
%       be guessed?
%       -> the exact self coefficient of a square panel
%          is compared with the two shortcuts students
%          spontaneously propose (a point charge at the
%          centre, and a disk of equal area);
%
%   (c) when may the double integral be replaced by the
%       potential of a point charge sitting at the panel
%       centre?
%       -> the error of that approximation is mapped
%          versus the normalized centre-to-centre
%          distance, which produces a quantitative
%          meshing rule of thumb.
%
%  Uses the function files p_rect.m, p_gauss.m and
%  gauss_legendre.m of this folder.
%
%  Runtime: under a minute. Figure saved in ./figures.
% ========================================================
clear; close all; clc;
paperStyle();

eps0 = 8.8541878128e-12;  % vacuum permittivity [F/m]

%% ------------------------------------------------------
%  (a1) Closed form versus 4-D Gauss-Legendre quadrature
%  ------------------------------------------------------
%  Every length is normalized to the side of the
%  reference panel, so the numbers below are geometry
%  independent.
%  name                  Wi Li Wj Lj dW    dL    c
cases = { ...
'coplanar, gap = 0.5a', 1, 1, 1, 1, 1.5,  0,   0; ...
'coplanar, diagonal',   1, 1, 1, 1, 1.0,  1.0, 0; ...
'coplanar, gap = 4a',   1, 1, 1, 1, 5.0,  3.0, 0; ...
'parallel, coincident', 1, 1, 1, 1, 0,    0,   1.0; ...
'parallel, offset',     1, 2, 3, 1, 0.7, -1.3, 0.4; ...
'parallel, far',        1, 1, 1, 1, 2.0,  3.0, 4.0; ...
'unequal panels', 0.3, 2.0, 1.7, 0.4, 2.2, 1.1, 0.9};

fprintf(['--- (a1) closed form vs 4-D ', ...
         'Gauss-Legendre quadrature -----------\n']);
fprintf('%-22s %18s %18s %10s\n', 'configuration', ...
        'closed form [1/F]', ...
        'quadrature [1/F]', 'rel. err.');
errmax = 0;
for i = 1:size(cases,1)
    [nm, Wi, Li, Wj, Lj, dW, dL, c] = cases{i,:};
    Pc = p_rect(Wi, Li, Wj, Lj, dW, dL, c);
    Pq = p_gauss(Wi, Li, Wj, Lj, dW, dL, c, 48);
    e  = abs(Pc-Pq)/abs(Pq);
    errmax = max(errmax, e);
    fprintf('%-22s %18.10e %18.10e %10.1e\n', ...
            nm, Pc, Pq, e);
end
fprintf('largest relative deviation: %.1e\n\n', errmax);

%% ------------------------------------------------------
%  (a2) Charge-conservation (subdivision) identity
%  ------------------------------------------------------
%  Splitting a panel of area A into M sub-panels of area
%  A_m must leave the average potential unchanged when
%  the charge density is uniform:
%
%      A^2 P(A) = sum_m sum_n A_m A_n P_mn .
%
%  This is a strong joint check of the self and of the
%  mutual formula, because it mixes them in a single
%  identity.
a = 1;  h = a/2;
xc = [-h  h -h  h]/2;
yc = [-h -h  h  h]/2;
Psub = 0;
for m = 1:4
    for n = 1:4
        Psub = Psub + (h*h)*(h*h)* ...
               p_rect(h, h, h, h, xc(n)-xc(m), ...
                      yc(n)-yc(m), 0);
    end
end
Psub    = Psub/a^4;
Pdirect = p_rect(a, a, a, a, 0, 0, 0);
fprintf(['--- (a2) subdivision identity (1 panel vs ', ...
         '2x2 sub-panels) -------\n']);
fprintf('single panel       : %.12e 1/F\n', Pdirect);
fprintf('four sub-panels    : %.12e 1/F\n', Psub);
fprintf('relative deviation : %.1e\n\n', ...
        abs(Pdirect-Psub)/Pdirect);

%% ------------------------------------------------------
%  (b) The self term and the two shortcuts that do not
%      work
%  ------------------------------------------------------
%  For a square panel of side a the exact self
%  coefficient is
%      P_self = kappa/(4 pi eps a),   kappa = 2.9732...
%  A point charge at the centre gives a divergent
%  result. The usual shortcut replaces the panel by a
%  uniformly charged disk of the same area A = a^2, i.e.
%  of radius r_eq = a/sqrt(pi), but the outcome depends
%  on WHICH potential of the disk is used:
%    - potential at the centre of the disk:
%        V = 2 q/(4 pi eps r_eq)
%    - potential averaged over the disk:
%        V = (16/(3 pi)) q/(4 pi eps r_eq)
%  Only the second one is the quantity defined by P_ij,
%  because the Galerkin testing averages the potential
%  over the observation panel.
kappa_exact   = 4*pi*eps0*p_rect(1,1,1,1,0,0,0);
% centre value  -> 2/r_eq
kappa_disk_c  = 2*sqrt(pi);
% averaged      -> (16/(3 pi))/r_eq
kappa_disk_a  = 16/(3*sqrt(pi));
P1mm = p_rect(1e-3,1e-3,1e-3,1e-3,0,0,0);
fprintf(['--- (b) self coefficient of a square ', ...
         'panel of side a ------------\n']);
fprintf(['exact                          : ', ...
         '4 pi eps a P = %.7f\n'], kappa_exact);
fprintf(['equal-area disk, averaged      : ', ...
         '4 pi eps a P = %.7f  (%+.2f %%)\n'], ...
        kappa_disk_a, ...
        100*(kappa_disk_a-kappa_exact)/kappa_exact);
fprintf(['equal-area disk, centre value  : ', ...
         '4 pi eps a P = %.7f  (%+.1f %%)\n'], ...
        kappa_disk_c, ...
        100*(kappa_disk_c-kappa_exact)/kappa_exact);
fprintf('point charge at the centre     : divergent\n');
fprintf(['one isolated 1 mm square panel : ', ...
         'P = %.4e 1/F, C = 1/P = %.1f fF\n\n'], ...
        P1mm, 1e15/P1mm);

%% ------------------------------------------------------
%  (c) When is a panel far enough to behave as a point
%      charge?
%  ------------------------------------------------------
%  Two equal square panels of side a, centre-to-centre
%  distance d, in three relative arrangements. The
%  reference is the point-charge (monopole)
%  approximation P_pt = 1/(4 pi eps d).
% d/a
d   = logspace(log10(1), log10(20), 400).';
Ppt = 1./(4*pi*eps0*d);

% coplanar, along a side
Pcop = p_rect(1,1,1,1, d,         0,         0);
% coplanar, diagonal
Pdia = p_rect(1,1,1,1, d/sqrt(2), d/sqrt(2), 0);
% face to face
Ppar = p_rect(1,1,1,1, 0,         0,         d);

err = 100*abs([Pcop Pdia Ppar] - Ppt)./[Pcop Pdia Ppar];

fprintf(['--- (c) accuracy of the point-charge ', ...
         'approximation --------------\n']);
lab = {'coplanar (along a side)', ...
       'coplanar (diagonal)', 'face to face'};
% the thresholds are interpolated between the grid
% points (the error decreases monotonically with d), so
% they do not depend on the grid
for k = 1:3
    d1  = exp(interp1(log(err(:,k)), log(d), log(1)));
    d01 = exp(interp1(log(err(:,k)), log(d), ...
                      log(0.1)));
    fprintf(['%-24s: err < 1%% for d/a > %4.2f , ', ...
             'err < 0.1%% for d/a > %4.2f\n'], ...
            lab{k}, d1, d01);
end
fprintf('\n');

f1 = figure('Units','centimeters', ...
            'Position',[2 2 9 7.5]);
loglog(d, err(:,1), '-', d, err(:,2), '--', ...
       d, err(:,3), '-.');
hold on;
yline(1, ':', 'LineWidth', 1.2, ...
      'HandleVisibility','off');
grid on; box on;
xlabel('Centre distance $d/a$');
ylabel('Point-charge error [\%]');
legend({'coplanar, along a side', ...
        'coplanar, diagonal', 'face to face'}, ...
       'Location','southwest');
xlim([1 20]); ylim([1e-3 1e2]);
save_fig(f1, 'P_pointcharge_error');

fprintf(['Figure saved in ./figures ', ...
         '(P_pointcharge_error.eps/.png)\n']);
