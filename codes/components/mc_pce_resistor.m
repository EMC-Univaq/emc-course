% mc_pce_resistor.m
%
% Uncertainty propagation on the real resistor of Chapter 3: the parasitic
% capacitance C_p is normally distributed about its nominal value with a
% relative standard deviation of 10 %, and the response is the magnitude of
% the equivalent impedance
%
%     Z_R(f) = j w L_t + R/(1 + j w R C_e),     C_e = C_p + C_t
%
% The same problem is solved twice:
%
%   - by a Monte Carlo analysis with N = 3000 samples;
%   - by a polynomial chaos expansion of order p = 5 in the normalised
%     Gaussian variable xi, whose 6 coefficients are obtained by least
%     squares from N_coll = 48 evaluations of the circuit.
%
% The script prints the figures quoted in the text (the floor of the Monte
% Carlo mean at the notch, the relative dispersion at the three frequencies
% of the distributions, the error of the expansion against the reference)
% and writes the pgfplots coordinate blocks of Figs. MC_resistor_mean,
% MC_resistor_pdfcdf, pce_vs_mc and pce_vs_mc_pdfcdf into ./figdata/.
%
% Requires hermite_basis_norm.m, kde_gauss.m and dump_coords.m.
% Runs under Octave and under Matlab.

clear
clc

if exist('OCTAVE_VERSION', 'builtin')
   randn('state', 7);
else
   rng(7);
end

mu0  = 4*pi*1e-7;
eps0 = 8.8541878e-12;

R    = 1e5;   Cp_R = 1.12e-12;
l    = 1e-2;  r0   = 0.24e-3;  d = 8e-3;
Lt   = mu0*l/pi*log(d/r0);
Ct   = pi*eps0*l/log(d/r0);

Ce   = Cp_R + Ct;
f1_R = 1/(2*pi*R*Ce);
f2_R = 1/(2*pi*sqrt(Lt*Ce));

alpha  = 0.10;                 % relative standard deviation of C_p
Cp_mu  = Cp_R;
Cp_sig = alpha*Cp_mu;
Nmc    = 3000;

% ---- the three frequencies at which the distributions are looked at -----
% a decade below the first corner, the geometric mean of the two corners and
% the top of the band; they are snapped to the fine logarithmic grid of 10001
% points on which the chapter quotes them (133 kHz, 40.3 MHz, 10 GHz)
ffine  = logspace(2, 10, 10001);
snap   = @(f) ffine(find(abs(ffine-f) == min(abs(ffine-f)), 1));
f_low  = snap(f1_R/10);
f_mid  = snap(sqrt(f1_R*f2_R));
f_high = snap(1e10);

% ---- frequency grid: log-spaced, refined around the self-resonance ------
fb = logspace(2, 10, 321);
dd = logspace(-4, log10(0.35), 70);
fr = [f2_R*(1-fliplr(dd)), f2_R, f2_R*(1+dd)];
freq = unique([fb, fr(fr > 1e2 & fr < 1e10), f_low, f_mid, f_high]);
nf   = numel(freq);
w    = 2*pi*freq;

[~, i_low ] = min(abs(freq - f_low ));
[~, i_mid ] = min(abs(freq - f_mid ));
[~, i_high] = min(abs(freq - f_high));

fprintf('grid: %d frequencies between %g and %g Hz\n', nf, freq(1), freq(end));
fprintf('f_1 = %.4g Hz, f_2 = %.4g Hz\n', f1_R, f2_R);
fprintf('distributions looked at: %.4g Hz, %.4g Hz, %.4g Hz\n\n', ...
       freq(i_low), freq(i_mid), freq(i_high));

Zmag = @(Cp) abs(1i*w*Lt + R./(1 + 1i*w*R*(Cp + Ct)));

Z_nom = Zmag(Cp_mu);

% ================= Monte Carlo ==========================================
Cp_s = Cp_mu + Cp_sig*randn(Nmc, 1);
Cp_s(Cp_s <= 0) = eps;

A = zeros(Nmc, nf);
for i = 1:Nmc
   A(i,:) = Zmag(Cp_s(i));
end
mean_mc = mean(A, 1);
std_mc  = std(A, 0, 1);          % denominator N-1

[mn, imn] = min(mean_mc);
[zn, izn] = min(Z_nom);
fprintf('--- Monte Carlo, N = %d, sigma/mu = %.0f %% ---------------------\n', ...
       Nmc, 100*alpha);
fprintf('minimum of the nominal curve : %.4g ohm at %.4g Hz\n', zn, freq(izn));
fprintf('minimum of the MC mean       : %.4g ohm at %.4g Hz\n', mn, freq(imn));
fprintf('ratio mean/nominal at the notch: %.4g\n', mn/zn);
for q = [i_low i_mid i_high]
   fprintf('at %10.4g Hz: mean = %11.5g ohm, std = %10.4g ohm, std/mean = %7.3f %%\n', ...
          freq(q), mean_mc(q), std_mc(q), 100*std_mc(q)/mean_mc(q));
end

% ================= Polynomial chaos =====================================
p_order = 5;
Ncoll   = 8*(p_order+1);         % = 48 evaluations of the circuit
Ns_pce  = 20000;

xi_c  = randn(Ncoll, 1);
Cp_c  = Cp_mu + Cp_sig*xi_c;
Psi   = hermite_basis_norm(xi_c, p_order);

G = zeros(Ncoll, nf);
for i = 1:Ncoll
   G(i,:) = Zmag(Cp_c(i));
end
Cpce     = Psi \ G;                        % least squares, [(p+1) x nf]
mean_pce = Cpce(1,:);
std_pce  = sqrt(sum(Cpce(2:end,:).^2, 1));

err_mean = abs(mean_pce - mean_mc)./mean_mc;
err_std  = abs(std_pce  - std_mc )./max(std_mc, eps);
fprintf('\n--- PCE, p = %d, N_coll = %d (%.0f times fewer evaluations) -----\n', ...
       p_order, Ncoll, Nmc/Ncoll);
fprintf('max relative error on the mean over the whole band: %.3f %%\n', ...
       100*max(err_mean));
fprintf('max relative error on the mean away from the notch (|f/f2-1|>0.2): %.3f %%\n', ...
       100*max(err_mean(abs(freq/f2_R-1) > 0.2)));
for q = [i_low i_mid i_high]
   fprintf('at %10.4g Hz: mean_PCE = %11.5g  std_PCE = %10.4g  (MC: %11.5g, %10.4g)\n', ...
          freq(q), mean_pce(q), std_pce(q), mean_mc(q), std_mc(q));
end

% ---- surrogate samples -------------------------------------------------
xi_s  = randn(Ns_pce, 1);
Phi_s = hermite_basis_norm(xi_s, p_order);
Y_low  = Phi_s*Cpce(:, i_low);
Y_mid  = Phi_s*Cpce(:, i_mid);
Y_high = Phi_s*Cpce(:, i_high);
fprintf('\nsurrogate: %d samples synthesised from the %d coefficients\n', ...
       Ns_pce, p_order+1);

% ================= output ===============================================
outdir = 'figdata';
if ~exist(outdir, 'dir'), mkdir(outdir); end

yfloor = 1e-2;                    % bottom of the logarithmic axis
lo_mc  = max(mean_mc - std_mc, yfloor);
lo_pce = max(mean_pce - std_pce, yfloor);

dump_coords([outdir '/mc_nom.txt'],   freq, Z_nom,   6);
dump_coords([outdir '/mc_mean.txt'],  freq, mean_mc, 6);
dump_coords([outdir '/mc_lo.txt'],    freq, lo_mc,   6);
dump_coords([outdir '/mc_hi.txt'],    freq, mean_mc + std_mc, 6);
dump_coords([outdir '/pce_mean.txt'], freq, mean_pce, 6);
dump_coords([outdir '/pce_lo.txt'],   freq, lo_pce,  6);
dump_coords([outdir '/pce_hi.txt'],   freq, mean_pce + std_pce, 6);
dump_coords([outdir '/mc_rsd.txt'],   freq, 100*std_mc ./mean_mc,  6);
dump_coords([outdir '/pce_rsd.txt'],  freq, 100*std_pce./mean_pce, 6);
fprintf('relative std: MC max %.4g %%, at %.4g Hz;  MC at 100 Hz %.3g %%\n', ...
       max(100*std_mc./mean_mc), freq(find(std_mc./mean_mc == max(std_mc./mean_mc),1)), ...
       100*std_mc(1)/mean_mc(1));

names = {'low', 'mid', 'high'};
idxs  = [i_low i_mid i_high];
Ys    = {Y_low, Y_mid, Y_high};
fid   = fopen([outdir '/mc_stats.txt'], 'w');
fprintf(fid, '%.6g %.6g %.6g %.6g\n', mn, freq(imn), zn, 100*max(err_mean));
for k = 1:3
   q = idxs(k);
   x = A(:, q);

   nb    = 26;
   edges = linspace(min(x), max(x), nb+1);
   cnt   = histc(x, edges);  cnt = cnt(1:nb)';  cnt(nb) = cnt(nb) + sum(x == edges(end));
   hpdf  = cnt/(Nmc*(edges(2)-edges(1)));
   dump_coords([outdir '/h_' names{k} '.txt'], edges, [hpdf hpdf(end)], 6);

   [xg, fp, Fc] = kde_gauss(x, 260);
   dump_coords([outdir '/kp_' names{k} '.txt'], xg, fp, 6);
   dump_coords([outdir '/kc_' names{k} '.txt'], xg, Fc, 6);

   xs  = sort(x);  Fe = (1:Nmc)'/Nmc;
   sel = unique(round(linspace(1, Nmc, 320)));
   dump_coords([outdir '/ec_' names{k} '.txt'], xs(sel), Fe(sel), 6);

   [xg2, fp2, Fc2] = kde_gauss(Ys{k}, 260);
   dump_coords([outdir '/pp_' names{k} '.txt'], xg2, fp2, 6);
   dump_coords([outdir '/pc_' names{k} '.txt'], xg2, Fc2, 6);

   fprintf(fid, '%.6g %.6g %.6g %.6g %.6g %.6g %.6g %.6g\n', freq(q), ...
           mean(x), std(x), max(fp), min([xg xg2]), max([xg xg2]), ...
           mean(Ys{k}), std(Ys{k}));
   fprintf('panel %-4s at %10.4g Hz: MC mean %11.5g std %10.4g | PCE mean %11.5g std %10.4g\n', ...
          names{k}, freq(q), mean(x), std(x), mean(Ys{k}), std(Ys{k}));
end
fclose(fid);
fprintf('\ncoordinate blocks written in %s\n', outdir);
