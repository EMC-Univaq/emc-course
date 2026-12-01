%% =======================================================================
%  Example 3 - Two parallel plates: from P to the Maxwell capacitance
%              matrix and to the partial-capacitance circuit
%
%  Companion code for "Teaching Capacitance Extraction with PEEC"
%  (submitted to IEEE Transactions on Education), Section VI.
%
%  Two identical square plates of side a, separated by a gap d, form the
%  simplest multi-conductor system. The script walks through the whole
%  PEEC capacitance pipeline with the equipotential (aggregation) matrix
%  A of size N_p x 2:
%
%      v = P q ,   v = A V ,   Q = A' q    ->    C = A' P^(-1) A
%
%  and then converts the Maxwell matrix C into the partial capacitances
%  of the equivalent circuit,
%
%      C_p,ii = sum_k C_ik   (capacitance of conductor i to infinity)
%      C_p,ij = -C_ij        (capacitance between conductors i and j)
%
%  Sweeping the gap d/a shows three things students should see once:
%
%   (i)   for d << a the mutual partial capacitance C_p,12 tends to the
%         textbook parallel-plate value eps0 a^2/d (fringing included
%         automatically, with no "fringing correction" to remember);
%   (ii)  for d >> a the two plates decouple: C_p,12 -> 0 and the
%         diagonal terms tend to the capacitance of the isolated plate of
%         Example 2, C_p,11 -> 0.3668 * 4 pi eps0 a;
%   (iii) the Maxwell matrix has NEGATIVE off-diagonal terms and is
%         diagonally dominant; the partial capacitances are all positive
%         and are what one draws in the circuit.
%
%  The two-conductor system is also used to show that the PEEC result is
%  independent of the reference: the circuit obtained with C is the
%  same whether one works with absolute potentials (reference at
%  infinity) or with the voltage between the plates.
%
%  Runtime: about 3 minutes. Figures saved in ./figures.
% ========================================================================
clear; close all; clc;
paperStyle();

eps0 = 8.8541878128e-12;      % vacuum permittivity [F/m]
a    = 10e-3;                 % plate side [m]
n    = 24;                    % panels per side on each plate (graded)
dlist = a*logspace(-2, 1, 25);   % gap sweep, d/a from 0.01 to 10

Ciso = 0.36679*4*pi*eps0*a; % isolated plate, Example 2

%% ---------------------------------------------------------------------
%  Mesh of one plate (edge refined, see Example 2)
%  ---------------------------------------------------------------------
k  = 0:n;
e  = -(a/2)*cos(pi*k/n);
w1 = diff(e);   x1 = (e(1:end-1)+e(2:end))/2;
[X, Y] = ndgrid(x1, x1);
[W, L] = ndgrid(w1, w1);
xc = X(:);  yc = Y(:);  w = W(:);  l = L(:);
Np1 = numel(xc);              % panels per plate

% both plates share the same (x,y) mesh; plate 1 at z = 0, plate 2 at z = d
xc2 = [xc; xc];  yc2 = [yc; yc];  w2 = [w; w];  l2 = [l; l];
A   = [ones(Np1,1) zeros(Np1,1); zeros(Np1,1) ones(Np1,1)];   % aggregation

fprintf('--- two square plates, a = %.3g mm, %d panels per plate ----------\n', ...
        a*1e3, Np1);
fprintf('%8s %12s %12s %12s %12s %12s\n', 'd/a', 'C11 [pF]', 'C12 [pF]', ...
        'Cp11 [pF]', 'Cp12 [pF]', 'eps a^2/d');

C11 = zeros(size(dlist));  C12 = C11;  Cp11 = C11;  Cp12 = C11;
for i = 1:numel(dlist)
    d  = dlist(i);
    zc2 = [zeros(Np1,1); d*ones(Np1,1)];

    P = p_matrix_planar(xc2, yc2, zc2, w2, l2);

    % Maxwell capacitance matrix: C = A' P^(-1) A, computed without
    % forming the inverse explicitly
    Cm = A.'*(P\A);
    Cm = (Cm + Cm.')/2;

    % partial capacitances
    Cp = -Cm;
    Cp(1:size(Cm,1)+1:end) = sum(Cm, 2);

    C11(i) = Cm(1,1);   C12(i) = Cm(1,2);
    Cp11(i) = Cp(1,1);  Cp12(i) = Cp(1,2);

    if mod(i-1, 4) == 0 || i == numel(dlist)
        fprintf('%8.3f %12.4f %12.4f %12.4f %12.4f %12.4f\n', d/a, ...
                Cm(1,1)*1e12, Cm(1,2)*1e12, Cp(1,1)*1e12, Cp(1,2)*1e12, ...
                eps0*a^2/d*1e12);
    end
end
fprintf('\n');

%% ---------------------------------------------------------------------
%  Asymptotic checks
%  ---------------------------------------------------------------------
Cpp = eps0*a^2./dlist;                         % ideal parallel plate
fprintf('--- limits ------------------------------------------------------\n');
fprintf('d/a = %.3g : Cp12/(eps a^2/d) = %.4f  (fringing adds %+.1f %%)\n', ...
        dlist(1)/a, Cp12(1)/Cpp(1), 100*(Cp12(1)/Cpp(1)-1));
fprintf('d/a = %.3g : Cp12/(eps a^2/d) = %.4f\n', dlist(9)/a, Cp12(9)/Cpp(9));
fprintf('d/a = %.3g : Cp11 = %.4f pF, isolated plate = %.4f pF (%+.2f %%)\n', ...
        dlist(end)/a, Cp11(end)*1e12, Ciso*1e12, 100*(Cp11(end)/Ciso-1));
fprintf('d/a = %.3g : Cp12/Cp11 = %.3f, Cp12/Cpp = %.3f\n\n', ...
        dlist(end)/a, Cp12(end)/Cp11(end), Cp12(end)/Cpp(end));

% Palmer's classical fringing formula for the parallel-plate capacitor,
% C = eps a^2/d [1 + d/(pi a) (1 + ln(2 pi a/d))]^2 ... as quoted for
% square plates, used here only as an engineering cross-check.
Cpalmer = eps0*a^2./dlist.*(1 + dlist/(pi*a).*(1 + log(2*pi*a./dlist))).^2;
fprintf('Palmer formula at d/a = %.3g: %.4f pF (PEEC Cp12 = %.4f pF)\n', ...
        dlist(1)/a, Cpalmer(1)*1e12, Cp12(1)*1e12);
fprintf('Palmer formula at d/a = %.3g: %.4f pF (PEEC Cp12 = %.4f pF)\n\n', ...
        dlist(5)/a, Cpalmer(5)*1e12, Cp12(5)*1e12);

%% ---------------------------------------------------------------------
%  Energy and reference independence (one gap, for the text)
%  ---------------------------------------------------------------------
d = 0.1*a;
zc2 = [zeros(Np1,1); d*ones(Np1,1)];
P  = p_matrix_planar(xc2, yc2, zc2, w2, l2);
Cm = A.'*(P\A);  Cm = (Cm+Cm.')/2;
Cp = -Cm;  Cp(1:3:end) = sum(Cm,2);

fprintf('--- d/a = 0.1: Maxwell matrix and partial capacitances ----------\n');
fprintf('C  = [%9.4f %9.4f ; %9.4f %9.4f] pF\n', Cm.'*1e12);
fprintf('Cp = [%9.4f %9.4f ; %9.4f %9.4f] pF\n', Cp.'*1e12);
fprintf('Cp11 = Cp22 = %.4f pF (each plate to infinity)\n', Cp(1,1)*1e12);
fprintf('Cp12 = %.4f pF (between the plates), ideal eps a^2/d = %.4f pF\n', ...
        Cp(1,2)*1e12, eps0*a^2/d*1e12);

% differential drive V = [+1/2 ; -1/2]: the charge on plate 1 is
% Q1 = C11/2 - C12/2, and the capacitance "seen" between the plates is
% Q1/(V1-V2) = (C11 - C12)/2 = Cp12 + Cp11/2, i.e. the series of the two
% capacitances to infinity in parallel with Cp12 - the circuit answer.
V = [0.5; -0.5];
Q = Cm*V;
fprintf('differential drive: Q1/(V1-V2) = %.4f pF = Cp12 + Cp11/2 = %.4f pF\n', ...
        Q(1)/(V(1)-V(2))*1e12, (Cp(1,2)+Cp(1,1)/2)*1e12);
q  = P\(A*V);
We = 0.5*q.'*P*q;
fprintf('energy: 1/2 q^T P q = %.4e J, 1/2 V^T C V = %.4e J\n\n', We, 0.5*V.'*Cm*V);

%% ---------------------------------------------------------------------
%  Figures
%  ---------------------------------------------------------------------
f1 = figure('Units','centimeters','Position',[2 2 9 7.5]);
loglog(dlist/a, Cp12*1e12, 'o-', dlist/a, Cp11*1e12, 's-', ...
       dlist/a, Cpp*1e12, 'k--', dlist/a, Ciso*ones(size(dlist))*1e12, 'k:');
grid on; box on;
xlabel('Normalized gap $d/a$');
ylabel('Capacitance [pF]');
ylim([3e-3 2e1]);
legend({'$C_{p,12}$ (between plates)', '$C_{p,11}$ (to infinity)', ...
        '$\varepsilon_0 a^2/d$', 'isolated plate'}, ...
       'Location','southwest', 'FontSize', 11);
save_fig(f1, 'two_plates_Cp_vs_gap');

f2 = figure('Units','centimeters','Position',[2 2 9 7.5]);
semilogx(dlist/a, Cp12./Cpp, 'o-');
grid on; box on;
xlabel('Normalized gap $d/a$');
ylabel('$C_{p,12}\,/\,(\varepsilon_0 a^2/d)$');
save_fig(f2, 'two_plates_fringing');

fprintf('Figures saved in ./figures\n');
