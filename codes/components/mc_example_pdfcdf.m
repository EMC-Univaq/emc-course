% mc_example_pdfcdf.m
%
% The Monte Carlo example of Chapter 3 that introduces the method: a sample of
% N = 2000 values drawn from a normal population with mu = 5 and sigma = 2,
% from which the sample mean, the sample standard deviation (denominator N-1),
% the PDF and the CDF are estimated.
%
% The script prints the estimates and writes the pgfplots coordinate blocks of
% Fig. example_MC into ./figdata/.
%
% Requires kde_gauss.m and dump_coords.m. Runs under Octave and under Matlab.

clear
clc

if exist('OCTAVE_VERSION', 'builtin')
   randn('state', 1);
else
   rng(1);
end

N  = 2000;
mu = 5;  sg = 2;
data = mu + sg*randn(N,1);

mu_hat  = mean(data);
std_hat = std(data);          % denominator N-1 (Bessel's correction)
std_pop = std(data, 1);       % denominator N, for comparison

fprintf('N = %d, population: mu = %g, sigma = %g\n', N, mu, sg);
fprintf('sample mean          mu_hat  = %.4f\n', mu_hat);
fprintf('sample std (N-1)     std_hat = %.4f\n', std_hat);
fprintf('population std (N)           = %.4f  (difference %.2g %%)\n', ...
       std_pop, 100*(std_hat-std_pop)/std_hat);
fprintf('fraction of the sample within mu_hat +- std_hat: %.3f (0.683 expected)\n', ...
       mean(abs(data-mu_hat) <= std_hat));

% ---- histogram, 20 bins, normalised as a density ------------------------
nb    = 20;
edges = linspace(min(data), max(data), nb+1);
cnt   = zeros(1, nb);
for k = 1:nb
   if k < nb
      cnt(k) = sum(data >= edges(k) & data < edges(k+1));
   else
      cnt(k) = sum(data >= edges(k) & data <= edges(k+1));
   end
end
hpdf = cnt / (N * (edges(2)-edges(1)));
fprintf('histogram: %d bins of width %.4f, integral = %.4f\n', ...
       nb, edges(2)-edges(1), sum(hpdf)*(edges(2)-edges(1)));

% ---- kernel estimates ---------------------------------------------------
[xg, fpdf, Fcdf] = kde_gauss(data, 300);

% ---- normal fit on the sample estimates ---------------------------------
xn  = linspace(mu_hat-4.2*std_hat, mu_hat+4.2*std_hat, 220);
fn  = exp(-0.5*((xn-mu_hat)/std_hat).^2)/(std_hat*sqrt(2*pi));

% ---- empirical CDF (staircase), decimated for the figure ----------------
ds  = sort(data);
Fe  = (1:N)'/N;
idx = unique(round(linspace(1, N, 400)));

outdir = 'figdata';
if ~exist(outdir, 'dir'), mkdir(outdir); end

% for "ybar interval" pgfplots wants the nb+1 edges, the last value repeated
dump_coords([outdir '/ex_hist.txt'], edges, [hpdf hpdf(end)], 6);
dump_coords([outdir '/ex_kpdf.txt'], xg, fpdf, 6);
dump_coords([outdir '/ex_norm.txt'], xn, fn,   6);
dump_coords([outdir '/ex_ecdf.txt'], ds(idx), Fe(idx), 6);
dump_coords([outdir '/ex_kcdf.txt'], xg, Fcdf, 6);

fid = fopen([outdir '/ex_stats.txt'], 'w');
fprintf(fid, '%.4f %.4f %.4f %.4f %.4f\n', mu_hat, std_hat, ...
        max(fpdf), min(xg), max(xg));
fclose(fid);
fprintf('\ncoordinate blocks written in %s\n', outdir);
