% pq_field50.m
%
% The 50 Hz magnetic field of the low-voltage cables of an MV/LV substation
% (chapter on low-frequency disturbances, Section on the field of a
% substation). The simplified structure of the Italian decree of 29 May 2008
% is a three-phase flat set of conductors spaced by the diameter x of the
% real cables and carrying the rated LV current I of the transformer. The
% script compares:
%
%   - the exact field of the three line currents (Biot-Savart, as in the
%     chapter on radiated measurements);
%   - the dipole approximation B = mu0/(2 pi) sqrt(3) x I / r^2;
%   - the distance of first approximation of the decree,
%     Dpa = 0.40942 x^0.5241 sqrt(I), rounded up to the half meter;
%
% for the transformers of 250, 400 and 630 kVA and cables of 22 and 35 mm,
% and prints the distances at which the field falls to the quality
% objective (3 uT) and to the attention value (10 uT) of the decree of
% 8 July 2003. It also shows the effect of a median current lower than the
% rated one, and of a trefoil arrangement, whose dipole moment is smaller.

clear;  close all
if exist('fig_style', 'file'), fig_style; end
mu0 = 4e-7*pi;
Bexact = @(x0, y0, s, I) pq_flat_B(x0, y0, s, I);
fprintf('\n  S [kVA]   I [A]   x [mm]   r(3 uT) dipole   r(10 uT)   Dpa (decree)   rounded\n');
for Sn = [250 400 630]
    I = Sn*1e3/(sqrt(3)*400);
    for x = [0.022 0.035]
        r3  = sqrt(mu0/(2*pi)*sqrt(3)*x*I/3e-6);
        r10 = sqrt(mu0/(2*pi)*sqrt(3)*x*I/10e-6);
        D   = 0.40942*x^0.5241*sqrt(I);
        fprintf('   %4d    %5.0f    %4.0f       %5.2f m       %5.2f m      %5.2f m       %.1f m\n', ...
            Sn, I, 1e3*x, r3, r10, D, ceil(2*D)/2);
    end
end
I = 909;  x = 0.022;
r = logspace(log10(0.2), log10(5), 200);
Bd = mu0/(2*pi)*sqrt(3)*x*I./r.^2;
Be = arrayfun(@(rr) Bexact(0, rr, x, I), r);
fprintf('\n630 kVA, 22 mm: B(1 m) = %.2f uT exact, %.2f uT dipole\n', ...
    1e6*Bexact(0, 1, x, I), 1e6*mu0/(2*pi)*sqrt(3)*x*I);
fprintf('  with a 24 h median current of 40 %% of the rated one, the 3 uT distance becomes %.2f m\n', ...
    sqrt(mu0/(2*pi)*sqrt(3)*x*0.4*I/3e-6));
fprintf('  trefoil instead of flat: dipole moment %.3f x I s instead of %.3f x I s (ratio %.3f)\n', ...
    1.5*sqrt(2)/sqrt(3), sqrt(3), 1.5*sqrt(2)/sqrt(3)/sqrt(3));
figure(1);
loglog(r, 1e6*Be, 'k-', r, 1e6*Bd, 'k--');  hold on
loglog([0.2 5], [3 3], ':', [0.2 5], [10 10], ':', 'Color', [0.5 0.5 0.5]);
xlabel('$r$ [m]');  ylabel('$B$ [$\mu$T]');  grid on
legend('exact', 'dipole');
if exist('save_fig', 'file'), save_fig(1, 'pq_field50', 16, 9); end
