% Example_Monte_Carlo.m
%
% Monte Carlo example of Chapter 3: sample mean, standard deviation, PDF and
% CDF of N draws from a normal population (mu = 5, sigma = 2).
% Produces PDF_CDF_MonteCarlo_example.png.
%
% Requires: fig_style.m, save_fig.m

clear; close all; rng(1);   % reproducibility

% ---------- Global graphics settings ----------
fig_style;   % graphic conventions of the notes (see fig_style.m)

% --- Monte Carlo samples ---
N = 2000;                         % number of samples (you can change it)
data = 5 + 2*randn(N,1);          % example: Normal(\mu=5, \sigma=2)

% --- Sample statistics ---
mu_hat  = mean(data);             % sample mean
std_hat = std(data);              % sample std (denominator N-1)

% --- Figure with two side-by-side panels ---
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% === PDF ===
nexttile;
histogram(data,'Normalization','pdf','NumBins',20,'EdgeColor','red'); hold on; grid on;

% ksdensity PDF: [f, x] then plot(x, f)
[f_pdf, x_pdf] = ksdensity(data, 'Function','pdf');
plot(x_pdf, f_pdf, 'LineWidth',1.8);

% --- Estimated Gaussian curve (sanity check) ---
xg = linspace(mu_hat - 5*std_hat, mu_hat + 5*std_hat, 500);
norm_fit = (1/(std_hat*sqrt(2*pi))) * exp(-0.5*((xg - mu_hat)/std_hat).^2);
plot(xg, norm_fit, ':', 'LineWidth',1.6);   % dashed to distinguish it

% Lines for the sample mean and mean +- one standard deviation.
% With the LaTeX interpreter the labels must be in math mode; 'horizontal'
% keeps them readable (the default 'aligned' rotates them by 90 degrees).
cl_mu  = xline(mu_hat,           '-' ,'$\hat\mu$','LineWidth',1.2);
cl_mms = xline(mu_hat - std_hat, '--','$\hat\mu-\hat\sigma$','LineWidth',1.0);
cl_pps = xline(mu_hat + std_hat, '--','$\hat\mu+\hat\sigma$','LineWidth',1.0);
set([cl_mu,cl_mms,cl_pps],'Interpreter','latex', ...
    'LabelOrientation','horizontal','LabelVerticalAlignment','top');

xlabel('$x$'); ylabel('$\mathrm{PDF}$');
title(sprintf('PDF, $N = %d$, $\\hat\\mu = %.3f$, $\\hat\\sigma = %.3f$', N, mu_hat, std_hat));
legend({'$\mathrm{Histogram}$','$\mathrm{ksdensity\ PDF}$','$\mathrm{Normal\ fit}$', ...
        '$\hat\mu$','$\hat\mu-\hat\sigma$','$\hat\mu+\hat\sigma$'}, 'Location','best');
xlim([mu_hat-4*std_hat, mu_hat+4*std_hat]);   % the data live here: avoids axes three times wider

% === CDF ===
nexttile;
data_s = sort(data);
stairs(data_s, (1:N)/N, 'LineWidth',1.2); hold on; grid on; % empirical CDF

% ksdensity CDF: [F, x] then plot(x, F)
[F_cdf, x_cdf] = ksdensity(data, 'Function','cdf');
plot(x_cdf, F_cdf, 'LineWidth',1.8);

cl_mu2 = xline(mu_hat,'-','$\hat\mu$','LineWidth',1.2);
set(cl_mu2,'Interpreter','latex','LabelOrientation','horizontal','LabelVerticalAlignment','top');

xlabel('$x$'); ylabel('$\mathrm{CDF}$');
title('$\mathrm{CDF:\ empirical\ vs\ ksdensity}$');
xlim([mu_hat-4*std_hat, mu_hat+4*std_hat]);
legend({'$\mathrm{Empirical}$','$\mathrm{ksdensity\ CDF}$','$\hat\mu$'}, 'Location','best');

% --- Save ---
save_fig('PDF_CDF_MonteCarlo_example');

% --- Numeric printout to console ---
fprintf('Sample mean           = %.6f\n', mu_hat);
fprintf('Std. deviation (N-1)  = %.6f\n', std_hat);
