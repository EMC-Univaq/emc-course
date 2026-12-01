%% =======================================================================
%  Example 4 - Capacitive crosstalk between two pads over a ground plane
%
%  Companion code for "Teaching Capacitance Extraction with PEEC"
%  (submitted to IEEE Transactions on Education), Section VI.
%
%  Two identical square pads of side a lie at height h above an
%  infinite ground plane, separated by an edge-to-edge gap s. This is
%  the electric-field counterpart of the shared-return crosstalk example
%  of the companion paper on partial inductances: there the coupling was
%  carried by the mutual partial inductance, here by the mutual partial
%  capacitance.
%
%  The ground plane is accounted for by image theory: each source panel
%  at height z is paired with an image panel of opposite charge at -z,
%  so that the plane is at zero potential without being discretized
%  (P_MATRIX_PLANAR with the 'ground' option). The conductor potentials
%  are then referred to the ground plane and the Maxwell matrix C has
%  the usual circuit meaning.
%
%  For a victim pad left floating (open, no load) the capacitive
%  crosstalk is the capacitive divider
%
%      V2/V1 = Cp12/(Cp12 + Cp22)
%
%  while for a resistive load R the transfer function is the high-pass
%      V2/V1 = j w Cp12 R / (1 + j w (Cp12+Cp22) R).
%
%  The script sweeps the gap s and prints the coupling ratio, the
%  partial capacitances, and a "memorable number": the crosstalk voltage
%  induced on a floating pad by a typical digital edge.
%
%  Runtime: about 3 minutes. Figures saved in ./figures.
% ========================================================================
clear; close all; clc;
paperStyle();

eps0 = 8.8541878128e-12;      % vacuum permittivity [F/m]
a    = 5e-3;                  % pad side [m]
h    = 0.2e-3;                % height above ground [m] (thin PCB layer)
n    = 20;                    % panels per side on each pad (graded)
slist = a*logspace(log10(0.02), log10(2), 21);   % gap s/a from 0.02 to 2

%% ---------------------------------------------------------------------
%  Mesh of one pad (edge refined, see Example 2)
%  ---------------------------------------------------------------------
k  = 0:n;
e  = -(a/2)*cos(pi*k/n);
w1 = diff(e);   x1 = (e(1:end-1)+e(2:end))/2;
[X, Y] = ndgrid(x1, x1);
[W, L] = ndgrid(w1, w1);
xc = X(:);  yc = Y(:);  w = W(:);  l = L(:);
Np1 = numel(xc);

A  = [ones(Np1,1) zeros(Np1,1); zeros(Np1,1) ones(Np1,1)];

%% ---------------------------------------------------------------------
%  Single pad over ground: effect of the image plane
%  ---------------------------------------------------------------------
P0 = p_matrix_planar(xc, yc, h*ones(Np1,1), w, l);             % no ground
Pg = p_matrix_planar(xc, yc, h*ones(Np1,1), w, l, 1, 'ground'); % with ground
C0 = sum(P0\ones(Np1,1));
Cg = sum(Pg\ones(Np1,1));
Cpp = eps0*a^2/h;
fprintf('--- one %.0f x %.0f mm pad, h = %.2f mm ---------------------------\n', ...
        a*1e3, a*1e3, h*1e3);
fprintf('capacitance to infinity, no ground plane : %.4f pF\n', C0*1e12);
fprintf('capacitance to the ground plane (images) : %.4f pF\n', Cg*1e12);
fprintf('ideal parallel plate eps0 a^2/h          : %.4f pF (fringing %+.1f %%)\n\n', ...
        Cpp*1e12, 100*(Cg/Cpp-1));

%% ---------------------------------------------------------------------
%  Two pads: sweep of the gap
%  ---------------------------------------------------------------------
fprintf('--- two pads, gap sweep (%d panels per pad) ------------------------\n', Np1);
fprintf('%8s %10s %10s %10s %12s\n', 's/a', 's [mm]', 'Cp11 [pF]', 'Cp12 [fF]', 'V2/V1 [%]');

Cp11 = zeros(size(slist));  Cp12 = Cp11;  Cp22 = Cp11;  kx = Cp11;
for i = 1:numel(slist)
    s  = slist(i);
    xc2 = [xc; xc + a + s];   yc2 = [yc; yc];   zc2 = h*ones(2*Np1,1);
    w2  = [w; w];             l2  = [l; l];

    P  = p_matrix_planar(xc2, yc2, zc2, w2, l2, 1, 'ground');
    Cm = A.'*(P\A);   Cm = (Cm+Cm.')/2;

    Cp = -Cm;  Cp(1:3:end) = sum(Cm, 2);

    Cp11(i) = Cp(1,1);  Cp22(i) = Cp(2,2);  Cp12(i) = Cp(1,2);
    kx(i)   = Cp12(i)/(Cp12(i) + Cp22(i));          % floating victim

    if mod(i-1,4) == 0 || i == numel(slist)
        fprintf('%8.3f %10.3f %10.4f %10.2f %12.3f\n', ...
                s/a, s*1e3, Cp11(i)*1e12, Cp12(i)*1e15, 100*kx(i));
    end
end
fprintf('\n');

%% ---------------------------------------------------------------------
%  A memorable number
%  ---------------------------------------------------------------------
%  Pads 5 mm apart from each other by s = 0.1 mm (a tight but realistic
%  PCB clearance), aggressor swinging 3.3 V.
is = find(slist >= 0.1e-3, 1, 'first');
Vagg = 3.3;
fprintf('--- a memorable number ---------------------------------------------\n');
fprintf('s = %.2f mm: Cp12 = %.1f fF, Cp22 = %.3f pF, Cp12/(Cp12+Cp22) = %.2f %%\n', ...
        slist(is)*1e3, Cp12(is)*1e15, Cp22(is)*1e12, 100*kx(is));
fprintf('a %.1f V edge on the aggressor induces %.0f mV on the floating victim\n', ...
        Vagg, Vagg*kx(is)*1e3);
% same pads, same gap, height doubled: Cp22 (to ground)
% drops to about 0.57 of its value while Cp12 rises by
% less than 20 %, so that the divider ratio doubles
xc2 = [xc; xc + a + slist(is)];  yc2 = [yc; yc];  w2 = [w; w];  l2 = [l; l];
P  = p_matrix_planar(xc2, yc2, 2*h*ones(2*Np1,1), w2, l2, 1, 'ground');
Cm = A.'*(P\A);  Cp = -Cm;  Cp(1:3:end) = sum(Cm,2);
fprintf('with h doubled (%.1f mm): Cp12 = %.1f fF, Cp22 = %.3f pF, ratio = %.2f %% -> %.0f mV\n\n', ...
        2*h*1e3, Cp(1,2)*1e15, Cp(2,2)*1e12, 100*Cp(1,2)/(Cp(1,2)+Cp(2,2)), ...
        Vagg*Cp(1,2)/(Cp(1,2)+Cp(2,2))*1e3);

% resistive load: corner frequency of the high-pass crosstalk transfer
R = 50;
fc = 1/(2*pi*(Cp12(is)+Cp22(is))*R);
fprintf('with a %g Ohm load on the victim the crosstalk is high-pass with\n', R);
fprintf('corner frequency 1/(2 pi (Cp12+Cp22) R) = %.1f GHz: below it, V2/V1 = j w Cp12 R\n\n', fc/1e9);

%% ---------------------------------------------------------------------
%  Figures
%  ---------------------------------------------------------------------
f1 = figure('Units','centimeters','Position',[2 2 9 7.5]);
semilogx(slist/a, 100*kx, 'o-');
grid on; box on;
xlabel('Normalized gap $s/a$');
ylabel('$C_{p,12}/(C_{p,12}+C_{p,22})$ [\%]');
save_fig(f1, 'crosstalk_ratio_vs_gap');

f2 = figure('Units','centimeters','Position',[2 2 9 7.5]);
loglog(slist/a, Cp12*1e15, 'o-', slist/a, Cp11*1e15, 's-');
grid on; box on;
xlabel('Normalized gap $s/a$');
ylabel('Partial capacitance [fF]');
legend({'$C_{p,12}$ (pad to pad)', '$C_{p,11}$ (pad to ground)'}, ...
       'Location','southwest');
save_fig(f2, 'crosstalk_Cp_vs_gap');

fprintf('Figures saved in ./figures\n');
