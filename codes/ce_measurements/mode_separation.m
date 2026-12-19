% mode_separation.m
%
% Limits on the disturbance voltage at the ac power port and separation of
% the two modes from the readings on phase and neutral (Chapter on conducted
% emission and susceptibility measurements).
%
% The readings on the two conductors are the sums
%
%     V_P = V_c + V_d,   V_N = V_c - V_d
%
% so that neither of them says which mode has to be reduced. The separating
% network of the chapter performs the sum and the difference, giving
%
%     V_c = (V_P + V_N)/2,   V_d = (V_P - V_N)/2
%
% The script builds a synthetic but realistic case, in which the
% differential mode dominates at the bottom of the band and the common mode
% above it, and shows what the separation reveals. It also prints the
% frequency at which the reading on the neutral collapses, where the two
% modes cancel on that conductor.
%
% Produces ce_limits.png and ce_modes.png.
%
% Requires: fig_style.m, save_fig.m, and cispr_classB.m, which is listed with
% the scripts of the chapter on switching power supplies.

clear;
close all
fig_style;

f = logspace(log10(150e3), log10(30e6), 600)';

% ------------------------------------------------------------------ limits
limB_qp = cispr_classB(f);
limB_av = limB_qp - 10;
limA_qp = 79*(f < 0.5e6) + 73*(f >= 0.5e6);
limA_av = limA_qp - 13;

figure(1)
semilogx(f, limA_qp, 'k-'); hold on
semilogx(f, limA_av, 'k--');
semilogx(f, limB_qp, '-',  'Color', [0.45 0.45 0.45]);
semilogx(f, limB_av, '--', 'Color', [0.45 0.45 0.45]);
grid on; axis([150e3 30e6 40 85])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$\mathrm{dB}\mu\mathrm{V}$')
legend('class A, quasi-peak', 'class A, average', ...
       'class B, quasi-peak', 'class B, average', 'Location', 'SouthWest')
save_fig(1, 'ce_limits', 16, 10);

% --------------------------------------------------- a product that fails
Vc = 10^(62/20)*1e-6 ./ sqrt(1 + (f/8e6).^2);        % common mode, flat
Vd = 10^(78/20)*1e-6 ./ (1 + (f/2.2e5).^2);          % differential mode
Vp = abs(Vc + Vd);
Vn = abs(Vc - Vd);

dbuv = @(x) 20*log10(x/1e-6);

[~, k] = min(Vn);
fprintf('the two modes are equal at %.0f kHz\n', f(k)/1e3);
fprintf('there V_P = %.1f dBuV and V_N = %.1f dBuV: a difference of %.1f dB\n', ...
        dbuv(Vp(k)), dbuv(Vn(k)), dbuv(Vp(k)) - dbuv(Vn(k)));
for fq = [150e3 300e3 1e6 10e6]
    fprintf('f = %6.2f MHz : V_c = %5.1f, V_d = %5.1f, V_P = %5.1f dBuV (limit %5.1f)\n', ...
            fq/1e6, dbuv(interp1(f, Vc, fq, 'linear', 'extrap')), ...
            dbuv(interp1(f, Vd, fq, 'linear', 'extrap')), ...
            dbuv(interp1(f, Vp, fq, 'linear', 'extrap')), cispr_classB(fq));
end

figure(2)
semilogx(f, dbuv(Vp), '-',  'Color', [0.55 0.55 0.55]); hold on
semilogx(f, dbuv(Vn), ':',  'Color', [0.55 0.55 0.55]);
semilogx(f, dbuv(Vc), 'k-');
semilogx(f, dbuv(Vd), 'k--');
semilogx(f, limB_qp, 'k-.');
grid on; axis([150e3 30e6 10 104])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$\mathrm{dB}\mu\mathrm{V}$')
legend('$\mbox{\boldmath$V$}_P$ measured', '$\mbox{\boldmath$V$}_N$ measured', ...
       '$\mbox{\boldmath$V$}_c$ separated', '$\mbox{\boldmath$V$}_d$ separated', ...
       'class B limit', 'Location', 'NorthEast')
save_fig(2, 'ce_modes', 16, 10);
