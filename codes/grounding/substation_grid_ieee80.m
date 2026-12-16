% substation_grid_ieee80.m
%
% Ground potential rise, touch and step voltages of a 150/20 kV substation
% during a single-phase fault to ground (chapter on grounding and bonding,
% Exercise "potential of a substation during a ground fault").
%
% The grid is rectangular, Lx x Ly, with conductors at the spacing D in both
% directions, buried at the depth h in a uniform soil of resistivity rho.
% The equations are those of IEEE Std 80:
%
%   grid resistance (Sverak)  Rg = rho [1/Lc + 1/sqrt(20A) (1 + 1/(1+h sqrt(20/A)))]
%   shield wire (ladder)      Zinf = Zs/2 + sqrt(Zs Rt + Zs^2/4)
%   split factor              Sf = |Zeq/(Zeq+Rg)|,  Zeq = Zinf/(number of wires)
%   tolerable voltages, 50 kg Etouch = (1000 + 1.5 Cs rho_s) 0.116/sqrt(ts)
%                             Estep  = (1000 + 6   Cs rho_s) 0.116/sqrt(ts)
%   mesh and step voltages    Em = rho Km Ki Ig / Lc,  Es = rho Ks Ki Ig / (0.75 Lc)
%
% with the geometric factors n, Ki, Km, Kii, Kh and Ks of the standard for a
% grid without ground rods.  The script prints the values of the tables of
% the exercise for the grid as given, with a layer of crushed rock, and with
% crushed rock and a denser grid.
%
% Requires: nothing.
%
% Runs under Octave and Matlab.

clear; close all;

% ---- data -------------------------------------------------------------------
Lx = 60;  Ly = 40;          % grid [m]
h   = 0.5;                  % depth [m]
d   = 12.4e-3;              % conductor diameter [m] (120 mm^2 copper)
rho = 100;                  % soil resistivity [ohm m]
If  = 10e3;                 % fault current [A]
ts  = 0.5;                  % clearing time [s]
zsw = 0.5 + 0.8i;           % shield wire impedance [ohm/km]
span = 0.35;                % span [km]
Rt  = 15;                   % footing resistance [ohm]
nsw = 2;                    % number of shield wires (one per line)
hs  = 0.1;  rho_s = 3000;   % crushed rock: thickness [m], resistivity [ohm m]

% ---- shield wires and split factor (independent of the grid spacing) -------
Zs   = zsw*span;
Zinf = Zs/2 + sqrt(Zs*Rt + Zs^2/4);
Zeq  = Zinf/nsw;
fprintf('span impedance Zs = %.3f %+.3fj ohm\n', real(Zs), imag(Zs));
fprintf('input impedance of one shield wire Zinf = %.3f %+.3fj ohm (|Zinf| = %.3f)\n', ...
        real(Zinf), imag(Zinf), abs(Zinf));
fprintf('two lines in parallel Zeq = %.3f %+.3fj ohm\n\n', real(Zeq), imag(Zeq));

% ---- tolerable voltages -----------------------------------------------------
Ib  = 0.116/sqrt(ts);
Cs  = 1 - 0.09*(1 - rho/rho_s)/(2*hs + 0.09);
Et0 = (1000 + 1.5*rho)*Ib;          Es0 = (1000 + 6*rho)*Ib;
Et1 = (1000 + 1.5*Cs*rho_s)*Ib;     Es1 = (1000 + 6*Cs*rho_s)*Ib;
fprintf('tolerable touch and step voltages, natural soil : %.1f V, %.1f V\n', Et0, Es0);
fprintf('Cs = %.3f; with crushed rock                   : %.1f V, %.1f V\n\n', Cs, Et1, Es1);

% ---- the two grids -----------------------------------------------------------
msg = {'does NOT comply', 'complies'};
for D = [5 2.5]
    nx = round(Ly/D) + 1;           % conductors parallel to x
    ny = round(Lx/D) + 1;           % conductors parallel to y
    Lc = nx*Lx + ny*Ly;  A = Lx*Ly;  Lp = 2*(Lx + Ly);
    Rg = rho*(1/Lc + 1/sqrt(20*A)*(1 + 1/(1 + h*sqrt(20/A))));
    Sf = abs(Zeq/(Zeq + Rg));
    Ig = Sf*If;  GPR = Rg*Ig;
    na = 2*Lc/Lp;  nb = sqrt(Lp/(4*sqrt(A)));  n = na*nb;
    Ki  = 0.644 + 0.148*n;
    Kii = 1/(2*n)^(2/n);
    Kh  = sqrt(1 + h/1);
    Km  = 1/(2*pi)*( log(D^2/(16*h*d) + (D+2*h)^2/(8*D*d) - h/(4*d)) ...
                    + Kii/Kh*log(8/(pi*(2*n-1))) );
    Ks  = 1/pi*(1/(2*h) + 1/(D+h) + 1/D*(1 - 0.5^(n-2)));
    Em  = rho*Km*Ki*Ig/Lc;
    Es  = rho*Ks*Ki*Ig/(0.75*Lc);

    fprintf('===== grid spacing D = %g m: %d + %d conductors =====\n', D, nx, ny);
    fprintf('Lc = %g m, A = %g m^2, Lp = %g m\n', Lc, A, Lp);
    fprintf('length term rho/Lc = %.4f ohm, area term rho/sqrt(20A) = %.4f ohm, depth factor %.4f\n', ...
            rho/Lc, rho/sqrt(20*A), 1 + 1/(1 + h*sqrt(20/A)));
    fprintf('Rg = %.4f ohm, Sf = %.4f, Ig = %.0f A\n', Rg, Sf, Ig);
    fprintf('GPR = %.0f V (without shield wires %.0f V)\n', GPR, Rg*If);
    fprintf('na = %.3f, nb = %.4f, n = %.3f, Ki = %.4f\n', na, nb, n, Ki);
    fprintf('Kii = %.4f, Kh = %.4f, Km = %.4f, Ks = %.4f\n', Kii, Kh, Km, Ks);
    fprintf('mesh voltage Em = %.0f V, step voltage Es = %.0f V\n', Em, Es);
    fprintf('  natural soil  : touch %s, step %s\n', msg{(Em <= Et0)+1}, msg{(Es <= Es0)+1});
    fprintf('  crushed rock  : touch %s, step %s\n\n', msg{(Em <= Et1)+1}, msg{(Es <= Es1)+1});
end
