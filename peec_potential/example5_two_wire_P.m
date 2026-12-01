%% =======================================================================
%  Example 5 - The two-wire line from the electric side
%
%  Chapter 8 of the notes, section "The two-wire line from the electric
%  side" and its exercise, and the last exercise at the end of the chapter.
%
%  Two wires of radius r, axes d apart, length l, in air, with charges +q
%  and -q spread uniformly over their surfaces. With one cell per wire:
%
%      P_ii, P_ij from the thin-wire formulas (exact and for r, d << l)
%      C = 1/(2 (P11 - P12))               capacitance between the wires
%      C = P^(-1), C_p,11 = C11 + C12, C_p,12 = -C12   partial capacitances
%
%  and the same pair seen with partial inductances,
%
%      L_pij = mu0 eps0 l^2 P_ij ,  L = 2 (L_p11 - L_p12)
%      ->  L C = mu0 eps0 l^2
%
%  so that the speed of light and the characteristic impedance come out of
%  two sets of coefficients computed from static fields.
%
%  Uses WIRE_INT. Runtime: a fraction of a second. No figures.
% ========================================================================
clear; close all; clc;

eps0 = 8.8541878128e-12;      % vacuum permittivity [F/m]
mu0  = 4*pi*1e-7;             % vacuum permeability [H/m]
c0   = 1/sqrt(mu0*eps0);      % speed of light [m/s]
eta0 = sqrt(mu0/eps0);        % impedance of free space [ohm]

%% ---------------------------------------------------------------------
%  The worked exercise: r = 0.5 mm, d = 5 mm, l = 1 m
%  ---------------------------------------------------------------------
two_wire_report(0.5e-3, 5e-3, 1, eps0, mu0, c0, eta0, true);

%% ---------------------------------------------------------------------
%  The exercise at the end of the chapter: the pair of the earlier
%  exercise on partial inductances, r = 0.2 mm, d = 1.27 mm, l = 1 m
%  ---------------------------------------------------------------------
two_wire_report(0.2e-3, 1.27e-3, 1, eps0, mu0, c0, eta0, false);


function two_wire_report(r, d, l, eps0, mu0, c0, eta0, with_internal)
%TWO_WIRE_REPORT  Prints the numbers of the two-wire exercise.

    fprintf('--- two wires: r = %.3g mm, d = %.3g mm, l = %.3g m ---\n', ...
            r*1e3, d*1e3, l);

    % coefficients of potential, one cell per wire: exact thin-wire form
    % and the approximation for r << l, d << l
    P11  = wire_int(0, l, 0, l, r)/(4*pi*eps0*l^2);
    P12  = wire_int(0, l, 0, l, d)/(4*pi*eps0*l^2);
    P11a = (log(2*l/r) - 1)/(2*pi*eps0*l);
    P12a = (log(2*l/d) - 1)/(2*pi*eps0*l);
    fprintf('P11 = %.4e 1/F   (approximate %.4e, %+.3f %%)\n', ...
            P11, P11a, 100*(P11a - P11)/P11);
    fprintf('P12 = %.4e 1/F   (approximate %.4e, %+.3f %%)\n', ...
            P12, P12a, 100*(P12a - P12)/P12);

    % capacitance between the wires, charges +q and -q
    C   = 1/(2*(P11 - P12));
    Ca  = pi*eps0*l/log(d/r);              % approximate form
    Ctl = pi*eps0*l/acosh(d/(2*r));        % line, exact for l -> inf
    fprintf(['C   = %.2f pF   (pi eps0 l/log(d/r) = %.2f pF, ' ...
             'line = %.2f pF)\n'], ...
            C*1e12, Ca*1e12, Ctl*1e12);

    % Maxwell matrix and partial capacitances: each wire is one region,
    % so the aggregation matrix is the identity and C = P^(-1)
    P  = [P11 P12; P12 P11];
    Cm = P\eye(2);
    Cp11 = sum(Cm(1,:));
    Cp12 = -Cm(1,2);
    fprintf('C11 = %.2f pF, C12 = %.3f pF\n', Cm(1,1)*1e12, Cm(1,2)*1e12);
    fprintf(['Cp11 = %.2f pF (to infinity), ' ...
             'Cp12 = %.2f pF (between the wires)\n'], ...
            Cp11*1e12, Cp12*1e12);
    fprintf('Cp12 + Cp11/2 = %.2f pF (seen by a source between them)\n', ...
            (Cp12 + Cp11/2)*1e12);

    % the same pair with partial inductances: same kernel, other normalization
    Lp11 = mu0/(4*pi)*wire_int(0, l, 0, l, r);
    Lp12 = mu0/(4*pi)*wire_int(0, l, 0, l, d);
    L    = 2*(Lp11 - Lp12);
    fprintf('Lp11 = %.1f nH, Lp12 = %.1f nH, L = %.1f nH\n', ...
            Lp11*1e9, Lp12*1e9, L*1e9);
    fprintf('L C/(mu0 eps0 l^2) = %.15f\n', L*C/(mu0*eps0*l^2));
    fprintf('v = l/sqrt(LC) = %.6e m/s (c0 = %.6e m/s)\n', l/sqrt(L*C), c0);
    fprintf('Zc = sqrt(L/C) = %.1f ohm (line: %.1f ohm)\n', ...
            sqrt(L/C), eta0/pi*acosh(d/(2*r)));

    if with_internal
        % internal inductance of the two wires at low frequency
        Li = 2*mu0*l/(8*pi);
        Lt = L + Li;
        k  = Lt*C/(mu0*eps0*l^2);
        fprintf(['with the internal inductance (%.0f nH): L = %.0f nH, ' ...
                 'LC/(mu0 eps0 l^2) = %.3f, v/c0 = %.3f\n'], ...
                Li*1e9, Lt*1e9, k, 1/sqrt(k));
    end
    fprintf('\n');
end
