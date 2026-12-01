% three_phase_cable_mc.m
%
% Monte Carlo analysis of the three-phase cable of the chapter on
% multiconductor transmission lines (part (f) of the
% worked exercise of the section "General solution of MTLs") with the relative
% permittivity of the insulation taken as a Gaussian random variable,
%
%       eps_r ~ N(2.3, 0.05^2)        (2.2 % standard deviation)
%
% The script
%
%   1) recalls that L = mu*eps*P is purely geometric, so that the tolerance
%      moves only C, v = c0/sqrt(eps_r) and Zc = v*L, all of them as
%      1/sqrt(eps_r), and prints the first-order relative spreads;
%   2) draws N samples of eps_r and propagates them through the scalar modal
%      transfer function of the terminated line, for the positive-sequence and
%      for the zero-sequence mode;
%   3) prints the 5 %, 50 % and 95 % percentiles at the frequencies of the
%      tables of the notes and draws the 5-95 % band against frequency;
%   4) draws the probability density of the receiving-end voltage at the first
%      quarter-wave frequency, where it is Gaussian, and at 10 MHz, where it
%      has reached the saturated limit obtained analytically from the arcsine
%      density of cos(phi)^2;
%   5) checks the 1/sqrt(N) convergence of the estimate of the mean against a
%      reference computed by a one-dimensional Gauss-Legendre quadrature with
%      the Gaussian weight.
%
% Produces MTL_cable_mc_band.png, MTL_cable_mc_pdf.png, MTL_cable_mc_conv.png.
%
% Inclusion width in the notes:
%   MTL_cable_mc_band   0.92\linewidth -> canvas 14.5 x 9 cm
%   MTL_cable_mc_pdf    two panels      -> canvas 14.5 x 6.5 cm
%   MTL_cable_mc_conv   0.8\linewidth   -> canvas 12.0 x 8 cm
%
% Requires: fig_style.m, save_fig.m

clear
close all
fig_style;
rand('seed', 20260930); randn('seed', 20260930);

% ================= physical constants =================
mu0  = 4*pi*1e-7;
eps0 = 8.854187817e-12;
c0   = 1/sqrt(mu0*eps0);

% ================= cable data (as in three_phase_cable.m) =================
rc    = 9.8e-3;         % radius of a phase conductor [m]
d     = 22.0e-3;        % radius of the circle of the conductor axes [m]
Rs    = 41.0e-3;        % inner radius of the common screen [m]
epsrb = 2.3;            % mean value of the relative permittivity of the XLPE
sige  = 0.05;           % its standard deviation
Llen  = 500;            % length of the cable [m]
ZS    = 5;              % source impedance per phase [ohm]
ZL    = 30;             % load impedance per phase [ohm]

% ---- geometric part of the potential coefficients: P = Phat/(2*pi*eps) ----
Pii_h = log((Rs^2 - d^2)/(Rs*rc));
Pij_h = log(sqrt(d^4 + Rs^4 + Rs^2*d^2)/(sqrt(3)*Rs*d));

% modal inductances: l = mu*eps*p = mu*phat/(2*pi), independent of eps_r
l0 = mu0*(Pii_h + 2*Pij_h)/(2*pi);      % zero sequence
l1 = mu0*(Pii_h -   Pij_h)/(2*pi);      % differential (positive) sequence

vb   = c0/sqrt(epsrb);                  % nominal velocity
Zc0b = vb*l0;   Zc1b = vb*l1;           % nominal modal impedances

fprintf('\n--- what the tolerance moves ---\n');
fprintf('l0 = %.4f mH/km, l1 = %.4f mH/km  (independent of eps_r)\n', ...
       l0*1e6, l1*1e6);
fprintf('relative spread of v and of Zc = sige/(2*epsr) = %.3f %%\n', ...
       100*0.5*sige/epsrb);
fprintf('v    = (%.4f +- %.4f)e8 m/s\n', vb/1e8, 0.5*sige/epsrb*vb/1e8);
fprintf('Zc0  = %.2f +- %.2f ohm    Zc1 = %.2f +- %.2f ohm\n', ...
       Zc0b, 0.5*sige/epsrb*Zc0b, Zc1b, 0.5*sige/epsrb*Zc1b);
fprintf('f1 (quarter wave) = %.2f +- %.2f kHz\n', ...
       vb/(4*Llen)/1e3, 0.5*sige/epsrb*vb/(4*Llen)/1e3);
fdec = (epsrb/sige)*vb/(2*Llen);
fprintf('phase uncertainty = %.4f * betaL ; it reaches pi/2 at %.2f MHz\n', ...
       0.5*sige/epsrb, fdec/1e6);

% ================= transfer function of one mode =================
% |V(L)/VS| for a mode of characteristic impedance Zcm, lossless line,
% source impedance ZS and load ZL (eq. of part (c) of the exercise).
% f and Zcm may be vectors of the same size or one of them a scalar.
Hm = @(f, Zcm, vv) abs(1./((1 + ZS/ZL)*cos(2*pi*f.*Llen./vv) ...
                     + 1i*(Zcm/ZL + ZS./Zcm).*sin(2*pi*f.*Llen./vv)));

% ================= 2. Monte Carlo =================
N    = 20000;
epsr = epsrb + sige*randn(N, 1);
vs   = c0./sqrt(epsr);
Zc0s = vs*l0;   Zc1s = vs*l1;

fprintf('\n--- Monte Carlo, N = %d ---\n', N);
fprintf('sample mean %.5f, sample std %.5f\n', mean(epsr), std(epsr));

ft  = [50 1e4 39.535e3 98.839e3 197.678e3 494.193e3 1e6 5e6 1e7];
fprintf('%12s %8s %8s %8s %6s   %8s %8s %8s %6s\n', 'f [Hz]', ...
       'pos 5%', 'pos 50%', 'pos 95%', 'dB', ...
       'zer 5%', 'zer 50%', 'zer 95%', 'dB');
for k = 1:numel(ft)
    hp = Hm(ft(k), Zc1s, vs);  qp = quantile(hp, [0.05 0.50 0.95]);
    hz = Hm(ft(k), Zc0s, vs);  qz = quantile(hz, [0.05 0.50 0.95]);
    fprintf('%12.1f %8.4f %8.4f %8.4f %6.2f   %8.4f %8.4f %8.4f %6.2f\n', ...
           ft(k), qp, 20*log10(qp(3)/qp(1)), qz, 20*log10(qz(3)/qz(1)));
end

% ---- first order (linearised) propagation, for comparison ----
fprintf('\n--- linearised estimate against Monte Carlo (zero sequence) ---\n');
h = 1e-6;
for k = [4 7 8 9]
    dH = (Hm(ft(k), (c0/sqrt(epsrb+h))*l0, c0/sqrt(epsrb+h)) ...
        - Hm(ft(k), (c0/sqrt(epsrb-h))*l0, c0/sqrt(epsrb-h)))/(2*h);
    s1 = abs(dH)*sige;
    smc = std(Hm(ft(k), Zc0s, vs));
    fprintf('f = %9.1f Hz : sigma_1st %.4f   sigma_MC %.4f   ratio %.2f\n', ...
           ft(k), s1, smc, s1/smc);
end

% ================= 3. band against frequency =================
nf = 200;
fg = linspace(2e3, 1e6, nf)';
P1 = zeros(nf, 2);  P0 = zeros(nf, 2);
for k = 1:nf
    P1(k,:) = quantile(Hm(fg(k), Zc1s, vs), [0.05 0.95]);
    P0(k,:) = quantile(Hm(fg(k), Zc0s, vs), [0.05 0.95]);
end
figure
fill([fg; flipud(fg)]/1e3, [P0(:,1); flipud(P0(:,2))], [0.80 0.80 0.80], ...
     'EdgeColor', 'none')
hold on
fill([fg; flipud(fg)]/1e3, [P1(:,1); flipud(P1(:,2))], [0.80 0.80 0.80], ...
     'EdgeColor', 'none')
plot(fg/1e3, Hm(fg, Zc1b, vb), 'k-', 'LineWidth', 1.4)
plot(fg/1e3, Hm(fg, Zc0b, vb), 'k--', 'LineWidth', 1.4)
grid on
axis([0 1000 0.42 0.92])
xlabel('$f$ [kHz]')
ylabel('$|\mbox{\boldmath$V$}_1(\mathcal L)|$ [V]')
legend({'$5$--$95\ \%$ band, zero seq.', '$5$--$95\ \%$ band, pos. seq.', ...
        'positive sequence, nominal', 'zero sequence, nominal'}, ...
       'Location', 'southoutside')
save_fig('MTL_cable_mc_band', 14.5, 9)

% ================= 4. probability densities =================
% left panel: first quarter-wave frequency, Gaussian
f1 = vb/(4*Llen);
H1 = Hm(f1, Zc0s, vs);
fprintf('\n--- density at the first quarter wave (%.3f kHz) ---\n', f1/1e3);
fprintf('mean %.4f V, std %.4f V, range %.4f .. %.4f V\n', ...
       mean(H1), std(H1), min(H1), max(H1));

% right panel: 10 MHz, saturated limit.  With the phase uniform on [0,2*pi]
% and H = 1/sqrt(A^2 cos^2 + B^2 sin^2), the change of variable u = cos^2(phi),
% whose density is the arcsine one, gives the closed form below.
f2 = 1e7;
H2 = Hm(f2, Zc0s, vs);
A  = 1 + ZS/ZL;
B  = Zc0b/ZL + ZS/Zc0b;
hh = linspace(1/B, 1/A, 400);  hh = hh(2:end-1);
uu = (B^2 - hh.^(-2))/(B^2 - A^2);
fh = 2./(pi*hh.^3*(B^2 - A^2).*sqrt(uu.*(1 - uu)));
fprintf('\n--- density at %.0f MHz ---\n', f2/1e6);
fprintf('Monte Carlo  : mean %.4f V, percentiles %.4f %.4f %.4f V\n', ...
       mean(H2), quantile(H2, [0.05 0.50 0.95]));
% the moments of the saturated limit, by quadrature on the phase
ph = linspace(0, 2*pi, 200001);
Hu = 1./sqrt((A*cos(ph)).^2 + (B*sin(ph)).^2);
fprintf('saturated    : mean %.4f V, percentiles %.4f %.4f %.4f V\n', ...
       mean(Hu), quantile(Hu, [0.05 0.50 0.95]));
fprintf('bounds 1/B = %.4f V and 1/A = %.4f V (%.2f dB apart)\n', ...
       1/B, 1/A, 20*log10(B/A));

figure
subplot(1,2,1)
[n1, x1] = hist(H1, 28);
bar(x1, n1/(N*(x1(2)-x1(1))), 1, 'FaceColor', [0.80 0.80 0.80])
hold on
xg = linspace(min(H1), max(H1), 200);
plot(xg, exp(-0.5*((xg-mean(H1))/std(H1)).^2)/(std(H1)*sqrt(2*pi)), ...
     'k-', 'LineWidth', 1.4)
grid on
xlabel('$|\mbox{\boldmath$V$}_1(\mathcal L)|$ [V]')
ylabel('density [1/V]')
title(sprintf('$f = %.2f$ kHz', f1/1e3))

subplot(1,2,2)
[n2, x2] = hist(H2, 28);
bar(x2, n2/(N*(x2(2)-x2(1))), 1, 'FaceColor', [0.80 0.80 0.80])
hold on
plot(hh, fh, 'k-', 'LineWidth', 1.4)
grid on
axis([0.44 0.875 0 11])
xlabel('$|\mbox{\boldmath$V$}_1(\mathcal L)|$ [V]')
ylabel('density [1/V]')
title('$f = 10$ MHz')
save_fig('MTL_cable_mc_pdf', 14.5, 6.5)

% ================= 5. convergence =================
% reference: one-dimensional Gauss-Legendre quadrature with the Gaussian
% weight over +-8 sigma, which is exact to machine precision here.
fconv = 5e6;
nq  = 2000;
kk  = (1:nq-1)';                        % Golub-Welsch, Gauss-Legendre
bb  = kk./sqrt(4*kk.^2 - 1);
[Vg, Dg] = eig(diag(bb,1) + diag(bb,-1));
[xg0, ig] = sort(diag(Dg));
wg0 = 2*(Vg(1,ig).^2)';
aq  = epsrb - 8*sige;  bq = epsrb + 8*sige;
xq  = 0.5*(bq-aq)*xg0 + 0.5*(aq+bq);
wq  = 0.5*(bq-aq)*wg0;
pdfq = exp(-0.5*((xq-epsrb)/sige).^2)/(sige*sqrt(2*pi));
vq   = c0./sqrt(xq);
mref = sum(wq.*pdfq.*Hm(fconv, vq*l0, vq))/sum(wq.*pdfq);
fprintf('\n--- convergence at %.0f MHz ---\n', fconv/1e6);
fprintf('quadrature reference with %d nodes : %.7f V\n', nq, mref);

Ns   = [10 30 100 300 1000 3000 10000 30000 100000];
nrep = 100;                 % 400 in the notes; 100 is enough to see the law
err  = zeros(size(Ns));
for k = 1:numel(Ns)
    e = zeros(nrep,1);
    for r = 1:nrep
        s  = epsrb + sige*randn(Ns(k),1);
        vv = c0./sqrt(s);
        e(r) = mean(Hm(fconv, vv*l0, vv)) - mref;
    end
    err(k) = sqrt(mean(e.^2));
    fprintf('N = %6d   r.m.s. error %.6f V\n', Ns(k), err(k));
end
pf = polyfit(log10(Ns), log10(err), 1);
sd = std(Hm(fconv, Zc0s, vs));
fprintf('fitted slope %.3f (theory -0.5), sigma = %.4f V\n', pf(1), sd);
fprintf('95 %% confidence interval on the mean with N = %d : +-%.4f V (%.2f %%)\n', ...
       N, 1.96*sd/sqrt(N), 100*1.96*sd/sqrt(N)/mref);

figure
loglog(Ns, err, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5)
hold on
loglog(Ns, sd./sqrt(Ns), 'k--', 'LineWidth', 1.2)
grid on
axis([7 1.5e5 2e-4 8e-2])
xlabel('$N$')
ylabel('r.m.s. error on the mean [V]')
legend({'Monte Carlo', '$\sigma/\sqrt{N}$'}, 'Location', 'southwest')
save_fig('MTL_cable_mc_conv', 12.0, 8)
