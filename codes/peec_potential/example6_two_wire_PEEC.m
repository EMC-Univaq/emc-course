%% =======================================================================
%  Example 6 - PEEC model of the two-wire line
%
%  Chapter 8 of the notes, exercise on the PEEC model of the two-wire line
%  (section "Analysis of the equivalent circuit model").
%
%  The two wires of Example 5 (r = 0.5 mm, d = 5 mm, l = 1 m), open at the
%  far end and driven at the near end by a current source between the
%  wires. The PEEC model with one cell per wire has four nodes, two
%  inductive branches with their mutual partial inductance and the partial
%  capacitances of the four half wires. Its input impedance, from the MNA
%  system, is compared with that of the open transmission line with the
%  same L and C,
%
%      Zin = -j Zc cot(omega l/c0) ,   Zc = sqrt(L/C)
%
%  and then the wires are cut into N cells to show the convergence to the
%  line, although the PEEC model contains no propagation delay.
%
%  Uses TWO_WIRE_PEEC, ZIN_MNA, WIRE_INT, PAPERSTYLE, SAVE_FIG.
%  Runtime: a few seconds. Figure saved in ./figures.
% ========================================================================
clear; close all; clc;
paperStyle();

eps0 = 8.8541878128e-12;      % vacuum permittivity [F/m]
mu0  = 4*pi*1e-7;             % vacuum permeability [H/m]
c0   = 1/sqrt(mu0*eps0);      % speed of light [m/s]

l = 1;  r = 0.5e-3;  d = 5e-3;

%% ---------------------------------------------------------------------
%  Reference transmission line: L and C of Example 5
%  ---------------------------------------------------------------------
P11 = wire_int(0, l, 0, l, r)/(4*pi*eps0*l^2);
P12 = wire_int(0, l, 0, l, d)/(4*pi*eps0*l^2);
C   = 1/(2*(P11 - P12));
L   = 2*mu0*eps0*l^2*(P11 - P12);
Zc  = sqrt(L/C);
Zline = @(f) -1i*Zc*cot(2*pi*f*l/c0);
fq  = c0/(4*l);                           % quarter-wave resonance
fprintf(['reference line: C = %.2f pF, L = %.1f nH, Zc = %.1f ohm, ' ...
         'c0/(4l) = %.2f MHz\n\n'], C*1e12, L*1e9, Zc, fq/1e6);

%% ---------------------------------------------------------------------
%  PEEC model with one cell per wire
%  ---------------------------------------------------------------------
m1 = two_wire_peec(1, l, r, d);
fprintf('--- one cell per wire: nodes 1, 2 on wire 1, 3, 4 on wire 2 ---\n');
Lp = m1.Lp*1e9;   Cp = m1.Cp*1e12;       % [nH], [pF]
fprintf('Lp11 = Lp22 = %.1f nH, Lp12 = %.1f nH\n', Lp(1,1), Lp(1,2));
fprintf('Cp13 = Cp24 = %.3f pF  (between the wires at each end)\n', Cp(1,3));
fprintf('Cpkk        = %.3f pF  (each node to infinity)\n', Cp(1,1));
fprintf('Cp12 = Cp34 = %.3f pF  (the two halves of the same wire)\n', Cp(1,2));
fprintf('Cp14 = Cp23 = %.3f pF  (across the diagonal)\n', Cp(1,4));
fprintf('low frequency: 2(Cp13 + Cp14) + Cp11 = %.2f pF (C = %.2f pF)\n', ...
        2*(Cp(1,3) + Cp(1,4)) + Cp(1,1), C*1e12);
fprintf('shunt at each end: Cp13 + Cp11/2 = %.2f pF (C/2 = %.2f pF)\n\n', ...
        Cp(1,3) + Cp(1,1)/2, C/2*1e12);

%% ---------------------------------------------------------------------
%  Table: input impedance, PEEC with one cell against the line
%  ---------------------------------------------------------------------
ftab = [1 10 30]*1e6;
Zp = zin_mna(m1, ftab);
Zl = Zline(ftab);
fprintf('%8s %16s %16s %10s\n', 'f [MHz]', 'PEEC, 1 cell', 'line', 'error');
for k = 1:numel(ftab)
    Xp = imag(Zp(k));   Xl = imag(Zl(k));
    fprintf('%8.0f %13.1f ohm %13.1f ohm %9.2f %%\n', ftab(k)/1e6, ...
            Xp, Xl, 100*(Xp - Xl)/Xl);
end

%% ---------------------------------------------------------------------
%  First zero of Zin (quarter-wave resonance) and convergence with N
%  ---------------------------------------------------------------------
Nlist = [1 2 3 5 10];
fz    = zeros(size(Nlist));
X30   = zeros(size(Nlist));
for i = 1:numel(Nlist)
    mN    = two_wire_peec(Nlist(i), l, r, d);
    fz(i) = first_zero(@(f) imag(zin_mna(mN, f)), 40e6, 140e6);
    X30(i) = imag(zin_mna(mN, 30e6));
end
fprintf('\n%4s %18s %12s %18s %10s\n', 'N', 'first zero [MHz]', 'error', ...
        'X(30 MHz) [ohm]', 'error');
X30l = imag(Zl(3));                      % line at 30 MHz
for i = 1:numel(Nlist)
    fprintf('%4d %18.2f %11.2f%% %18.1f %9.2f%%\n', Nlist(i), fz(i)/1e6, ...
            100*(fz(i) - fq)/fq, X30(i), 100*(X30(i) - X30l)/X30l);
end
fprintf('%4s %18.2f %12s %18.1f\n', 'line', fq/1e6, '', X30l);

%% ---------------------------------------------------------------------
%  Figure: input reactance from 1 to 100 MHz
%  ---------------------------------------------------------------------
f   = linspace(1e6, 100e6, 991);
m10 = two_wire_peec(10, l, r, d);
fig = figure('Units', 'centimeters', 'Position', [2 2 16 10]);
plot(f/1e6, imag(Zline(f)), 'k-'); hold on;
plot(f/1e6, imag(zin_mna(m1, f)), '--');
plot(f/1e6, imag(zin_mna(m10, f)), ':');
plot([1 100], [0 0], 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
ylim([-1500 1500]); grid on;
xlabel('$f$ [MHz]');
ylabel('$X_{in}$ [$\Omega$]');
legend('line', 'PEEC, $N=1$', 'PEEC, $N=10$', 'Location', 'northwest');
save_fig(fig, 'two_wire_peec_zin');


function fz = first_zero(X, f1, f2)
%FIRST_ZERO  First frequency in [f1, f2] at which the reactance X(f)
%   crosses zero from negative to positive (a series resonance).
    fg = linspace(f1, f2, 401);
    xg = X(fg);
    k  = find(xg(1:end-1) < 0 & xg(2:end) >= 0, 1);
    fz = fzero(X, fg([k k+1]));
end
