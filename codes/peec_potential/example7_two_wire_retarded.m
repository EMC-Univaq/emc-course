%% =======================================================================
%  Example 7 - Two-wire line with nx cells per wire: partial elements
%              from the Green's function, with and without retardation
%
%  Chapter 8 of the notes, extension of the exercise on the PEEC model of
%  the two-wire line (section "The two-wire line with many cells and the
%  retarded Green's function").
%
%  The two wires of Examples 5 and 6 (r = 0.5 mm, d = 5 mm, l = 1 m). The
%  origin of the x-y reference is the left end of wire 1, which lies on
%  the x axis; wire 2 lies on the line y = d. Each wire is cut into nx
%  inductive cells; the capacitive cells are centered on the nodes and
%  staggered by half a cell. The script
%
%   1. builds the node coordinates and the matrices xl1, yl1, xl2, yl2
%      (ends of the inductive cells), stacked into xl, yl (2nx x 2), and
%      the same for the capacitive cells, xc, yc (2(nx+1) x 2);
%   2. computes Lp and P with two nested for loops by numerical
%      integration of the Green's function exp(-jkR)/R, first static
%      (k = 0) and checked against the closed form, then with the
%      exponential at a few frequencies;
%   3. shows why the singular part is integrated in closed form (plain
%      Gauss-Legendre on the two cells fails for close cells);
%   4. measures the effect of the exponential on single coefficients and
%      on two combinations: the partial inductance of one whole wire
%      (an antenna) and the loop inductance of the line.
%
%  Uses PARTIAL_INDUCTANCES, POTENTIAL_COEFFICIENTS, GAUSS_LEGENDRE, WIRE_INT,
%  PAPERSTYLE, SAVE_FIG. Runtime: some seconds. Figure saved in ./figures.
% ========================================================================
clear; close all; clc;
paperStyle();

mu0  = 4*pi*1e-7;
eps0 = 8.8541878128e-12;
c0   = 1/sqrt(mu0*eps0);

l  = 1;          % length of the wires [m]
r  = 0.5e-3;     % radius [m]
d  = 5e-3;       % distance between the axes [m]
nx = 10;         % inductive cells per wire
ng = 16;         % Gauss-Legendre points per cell

%% ---------------------------------------------------------------------
%  1. Geometry
%  ---------------------------------------------------------------------
h  = l/nx;                                % length of an inductive cell

% nodes of wire 1 (on the x axis) and of wire 2 (on y = d)
x1 = linspace(0, l, nx+1).';   y1 = zeros(nx+1, 1);
x2 = linspace(0, l, nx+1).';   y2 = d*ones(nx+1, 1);

% inductive cells: one row per cell, [left end, right end]
xl1 = [x1(1:nx) x1(2:nx+1)];   yl1 = [y1(1:nx) y1(2:nx+1)];
xl2 = [x2(1:nx) x2(2:nx+1)];   yl2 = [y2(1:nx) y2(2:nx+1)];
xl  = [xl1; xl2];              yl  = [yl1; yl2];          % 2nx x 2
cl  = [ones(nx,1); 2*ones(nx,1)];                         % conductor

% capacitive cells: [x - h/2, x + h/2] around each node, clipped to the
% wire (half cells at the two ends)
xc1 = [max(x1 - h/2, 0) min(x1 + h/2, l)];   yc1 = [y1 y1];
xc2 = [max(x2 - h/2, 0) min(x2 + h/2, l)];   yc2 = [y2 y2];
xc  = [xc1; xc2];              yc  = [yc1; yc2];          % 2(nx+1) x 2
cc  = [ones(nx+1,1); 2*ones(nx+1,1)];

fprintf('nx = %d: %d inductive cells, %d capacitive cells\n', ...
        nx, size(xl,1), size(xc,1));
fprintf('first cells of wire 1:  xl = [%g %g], [%g %g]  y = %g\n', ...
        xl(1,:), xl(2,:), yl(1,1));
fprintf('first cells of wire 2:  xl = [%g %g], [%g %g]  y = %g\n', ...
        xl(nx+1,:), xl(nx+2,:), yl(nx+1,1));
fprintf('capacitive cells of wire 1: [%g %g], [%g %g], ..., [%g %g]\n\n', ...
        xc(1,:), xc(2,:), xc(nx+1,:));

%% ---------------------------------------------------------------------
%  2. Static partial elements and check against the closed form
%  ---------------------------------------------------------------------
Lp0 = partial_inductances(xl, yl, cl, r, 0, ng);       % static
P0  = potential_coefficients(xc, yc, cc, r, 0, ng);

Lex = zeros(size(Lp0));  Pex = zeros(size(P0));
for i = 1:2*nx
    for j = 1:2*nx
        rho = d;  if cl(i) == cl(j), rho = r; end
        Lex(i,j) = mu0/(4*pi)*wire_int(xl(i,1), xl(i,2), ...
                                       xl(j,1), xl(j,2), rho);
    end
end
for i = 1:2*nx+2
    for j = 1:2*nx+2
        rho = d;  if cc(i) == cc(j), rho = r; end
        Pex(i,j) = wire_int(xc(i,1), xc(i,2), xc(j,1), xc(j,2), rho) ...
                   /(4*pi*eps0*diff(xc(i,:))*diff(xc(j,:)));
    end
end
fprintf('static, ng = %d: max relative error  Lp %.1e,  P %.1e\n', ng, ...
        max(abs(Lp0(:) - Lex(:))./abs(Lex(:))), ...
        max(abs(P0(:) - Pex(:))./abs(Pex(:))));
fprintf(['whole wire Lp = %.1f nH, loop L = %.1f nH ' ...
         '(one cell per wire: 1458.9 and 919.2 nH)\n\n'], ...
        sum(sum(Lp0(1:nx,1:nx)))*1e9, ...
        2*sum(sum(Lp0(1:nx,1:nx) - Lp0(1:nx,nx+1:end)))*1e9);

%% ---------------------------------------------------------------------
%  3. Why the singular part is integrated in closed form
%  ---------------------------------------------------------------------
pairs = {'self cell',       [0 0; h 0],   [0 0; h 0],     r;
         'facing cell',     [0 0; h 0],   [0 d; h d],     0;
         'three cells off', [0 0; h 0],   [3*h d; 4*h d], 0};
fprintf('plain Gauss-Legendre on both cells, relative error:\n');
fprintf('%-16s %10s %10s %10s\n', '', 'ng = 4', 'ng = 16', 'ng = 64');
for p = 1:size(pairs, 1)
    Si = pairs{p,2};  Sj = pairs{p,3};  a = pairs{p,4};
    rho = hypot(Sj(1,2) - Si(1,2), a);
    Iex = wire_int(Si(1,1), Si(2,1), Sj(1,1), Sj(2,1), rho);
    e = zeros(1, 3);  nlist = [4 16 64];
    for q = 1:3
        e(q) = plain_gauss(Si, Sj, a, nlist(q))/Iex - 1;
    end
    fprintf('%-16s %10.1e %10.1e %10.1e\n', pairs{p,1}, e);
end
fprintf('\n');

%% ---------------------------------------------------------------------
%  4. Effect of the exponential
%  ---------------------------------------------------------------------
flist = [10 30 100 300]*1e6;
fprintf('%8s %7s | %-24s | %-24s\n', 'f [MHz]', 'kl', ...
        'whole wire: Re Lp, R', 'loop: Re L, R');
for f = flist
    w = 2*pi*f;
    Lp = partial_inductances(xl, yl, cl, r, f, ng);
    Lw = sum(sum(Lp(1:nx,1:nx)));
    Ll = 2*sum(sum(Lp(1:nx,1:nx) - Lp(1:nx,nx+1:end)));
    fprintf('%8.0f %7.3f | %8.1f nH %10.3g ohm | %8.2f nH %10.3g ohm\n', ...
            f/1e6, w/c0*l, real(Lw)*1e9, -w*imag(Lw), ...
            real(Ll)*1e9, -w*imag(Ll));
end

% single coefficients at 30 MHz, relative to the static value
f  = 30e6;
Lp = partial_inductances(xl, yl, cl, r, f, ng);
P  = potential_coefficients(xc, yc, cc, r, f, ng);
ent = {'self, (1,1)', 1, 1;  'adjacent, (1,2)', 1, 2;
       'facing, (1,nx+1)', 1, nx+1;  'far end, (1,nx)', 1, nx};
fprintf('\nLp at %g MHz: (Re - Re0)/Re0 and Im/Re0\n', f/1e6);
for e = 1:size(ent, 1)
    i = ent{e,2};  j = ent{e,3};
    fprintf('%-18s %+10.2e %+10.2e\n', ent{e,1}, ...
            (real(Lp(i,j)) - Lp0(i,j))/Lp0(i,j), imag(Lp(i,j))/Lp0(i,j));
end
fprintf('%-18s %+10.2e %+10.2e\n', 'P self, (1,1)', ...
        (real(P(1,1)) - P0(1,1))/P0(1,1), imag(P(1,1))/P0(1,1));

%% ---------------------------------------------------------------------
%  Figure: radiation resistance of one wire and of the loop
%  ---------------------------------------------------------------------
fs = logspace(6, log10(300e6), 25);
Rw = zeros(size(fs));  Rl = zeros(size(fs));
for q = 1:numel(fs)
    w  = 2*pi*fs(q);
    Lp = partial_inductances(xl, yl, cl, r, fs(q), ng);
    Rw(q) = -w*imag(sum(sum(Lp(1:nx,1:nx))));
    Rl(q) = -w*imag(2*sum(sum(Lp(1:nx,1:nx) - Lp(1:nx,nx+1:end))));
end
fig = figure('Units', 'centimeters', 'Position', [2 2 16 10]);
loglog(fs/1e6, Rw, '-');  hold on;
loglog(fs/1e6, Rl, '--');
grid on;
xlabel('$f$ [MHz]');
ylabel('$-\omega\,\mathrm{Im}\{L\}$ [$\Omega$]');
legend('one wire, $\sum L_{p}$', 'loop, $L$', 'Location', 'northwest');
save_fig(fig, 'two_wire_retarded_R');


function I = plain_gauss(Si, Sj, a, ng)
%PLAIN_GAUSS  Static double integral of 1/R by Gauss-Legendre on both
%   cells, without any treatment of the (near) singularity.
    [t, w] = gauss_legendre(ng);
    s  = (t + 1)/2;
    p  = Si(1,:) + s*(Si(2,:) - Si(1,:));   wp = w*norm(diff(Si))/2;
    q  = Sj(1,:) + s*(Sj(2,:) - Sj(1,:));   wq = w*norm(diff(Sj))/2;
    R  = sqrt((p(:,1) - q(:,1).').^2 + (p(:,2) - q(:,2).').^2 + a^2);
    I  = wp.'*(1./R)*wq;
end
