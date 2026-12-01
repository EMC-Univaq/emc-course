function [xg, fpdf, Fcdf] = kde_gauss(data, npts, nbw)
%KDE_GAUSS  Gaussian kernel estimate of the PDF and of the CDF of a sample.
%
%   [XG, FPDF, FCDF] = KDE_GAUSS(DATA, NPTS, NBW) returns NPTS points XG
%   covering the sample extended by NBW bandwidths on each side, the kernel
%   density FPDF and the corresponding cumulative FCDF.
%
%   The bandwidth is the normal reference rule used by ksdensity,
%
%       h = sigma (4/(3N))^(1/5),   sigma = min(std, IQR/1.349)
%
%   so that the curves coincide with those of the Matlab function. The
%   function is written out here because it is needed also where the
%   Statistics toolbox (or the Octave statistics package) is not available.

    if nargin < 2 || isempty(npts), npts = 400; end
    if nargin < 3 || isempty(nbw),  nbw  = 3;   end

    d = sort(data(:));
    N = numel(d);

    % robust scale: the smaller of the standard deviation and the
    % interquartile range divided by 1.349
    q1 = interp1((0.5:N-0.5)/N, d, 0.25, 'linear', 'extrap');
    q3 = interp1((0.5:N-0.5)/N, d, 0.75, 'linear', 'extrap');
    sg = min(std(d), (q3-q1)/1.349);
    if sg <= 0, sg = std(d); end
    h = sg * (4/(3*N))^(1/5);

    xg = linspace(min(d)-nbw*h, max(d)+nbw*h, npts);

    fpdf = zeros(1, npts);
    Fcdf = zeros(1, npts);
    for k = 1:npts
        z = (xg(k) - d)/h;
        fpdf(k) = sum(exp(-0.5*z.^2))/(N*h*sqrt(2*pi));
        Fcdf(k) = sum(0.5*(1+erf(z/sqrt(2))))/N;
    end
end
