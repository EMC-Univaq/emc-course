% distance_ratio_3_10.m
% Why a measurement at 3 m and one at 10 m do not differ by 20*log10(10/3).
%
% A Hertzian dipole of length ell carrying the current I sits at the height ht
% above a perfectly conducting plane.  The receiving antenna is scanned between
% 1 and 4 m, as the standards prescribe, and the level retained is the maximum
% of the scan.  With the plane replaced by the image of the source,
%
%   r1 = sqrt(d^2 + (hr-ht)^2),   r2 = sqrt(d^2 + (hr+ht)^2)
%
%   E_H = K     * |  exp(-j*b*r1)/r1    - exp(-j*b*r2)/r2    |     (Gamma = -1)
%   E_V = K*d^2 * |  exp(-j*b*r1)/r1^3  + exp(-j*b*r2)/r2^3  |     (Gamma = +1)
%
% with K = eta0*beta0*ell*I/(4*pi); the horizontal case is the two-ray model of
% the chapter, the vertical one carries in addition the factor d/r_i twice:
% as the sin(theta_i) of the dipole field, and because the vertical antenna
% reads only the vertical component of a field normal to its own ray.  The script prints the maxima of the
% two scans at 3 and 10 m, their ratio, and redraws the figure of the ratio
% against the frequency.
%
% Requires: scanmax.m
%
% Runs under Octave and Matlab.

clear; close all;

c0   = 299792458;
eta0 = 4e-7*pi*c0;

% ---------------- data
ell = 0.10;                  % length of the equivalent dipole [m]
I   = 50e-6;                 % r.m.s. current [A]
ht  = 1.0;                   % height of the source [m]
hr  = linspace(1, 4, 3001);  % height scan of the receiving antenna [m]

dBuV = @(x) 20*log10(x/1e-6);

% the maximum of the height scan and the height at which it is found are
% computed by scanmax.m

fprintf('free space would give 20*log10(10/3) = %.2f dB\n\n', 20*log10(10/3));

fprintf('--- maxima of the height scan, horizontal polarisation\n');
for f = [30e6 100e6 300e6 1000e6]
  [m3 , h3 ] = scanmax(f,  3, 'H', hr, ht, ell, I, c0, eta0);
  [m10, h10] = scanmax(f, 10, 'H', hr, ht, ell, I, c0, eta0);
  fprintf(['f = %6.0f MHz (lambda = %5.2f m): ', ...
           '3 m -> %6.2f dBuV/m at hr = %.2f m, ', ...
           '10 m -> %6.2f dBuV/m at hr = %.2f m, ratio %6.2f dB\n'], ...
           f/1e6, c0/f, dBuV(m3), h3, dBuV(m10), h10, dBuV(m3)-dBuV(m10));
end

fprintf('\n--- why the ratio is large at 30 MHz\n');
f = 30e6;  b = 2*pi*f/c0;
for d = [3 10]
  [m, h] = scanmax(f, d, 'H', hr, ht, ell, I, c0, eta0);
  r1 = sqrt(d^2+(h-ht)^2);  r2 = sqrt(d^2+(h+ht)^2);
  K  = eta0*b*ell*I/(4*pi);
  fprintf(['d = %4.1f m: maximum at hr = %.2f m, r2-r1 = %.3f m = %.3f lambda, ', ...
           'that is %.2f dB with respect to the direct ray alone\n'], ...
           d, h, r2-r1, (r2-r1)/(c0/f), dBuV(m)-dBuV(K/r1));
end
[m3, h3 ] = scanmax(f,  3, 'H', hr, ht, ell, I, c0, eta0);
[m10,h10] = scanmax(f, 10, 'H', hr, ht, ell, I, c0, eta0);
fprintf(['ratio of the two direct paths at the heights of the maxima: %.2f dB,\n', ...
         '  which with the %.2f dB of differential loss gives the %.2f dB found\n'], ...
         20*log10(sqrt(100+(h10-ht)^2)/sqrt(9+(h3-ht)^2)), ...
         (dBuV(m3)-dBuV((eta0*b*ell*I/(4*pi))/sqrt(9+(h3-ht)^2))) ...
       - (dBuV(m10)-dBuV((eta0*b*ell*I/(4*pi))/sqrt(100+(h10-ht)^2))), ...
         dBuV(m3)-dBuV(m10));
fprintf('upper bound of the sum of the two rays at hr = 1 m:\n');
for d = [3 10]
  r1 = d;  r2 = sqrt(d^2+4);
  fprintf('  d = %4.1f m: %.2f dB above the direct ray\n', ...
          d, 20*log10((1/r1+1/r2)/(1/r1)));
end

% ---------------- the curve
fs = logspace(log10(30e6), log10(1000e6), 400);
rH = zeros(size(fs));  rV = zeros(size(fs));
for k = 1:numel(fs)
  rH(k) = dBuV(scanmax(fs(k), 3,'H',hr,ht,ell,I,c0,eta0)) ...
        - dBuV(scanmax(fs(k),10,'H',hr,ht,ell,I,c0,eta0));
  rV(k) = dBuV(scanmax(fs(k), 3,'V',hr,ht,ell,I,c0,eta0)) ...
        - dBuV(scanmax(fs(k),10,'V',hr,ht,ell,I,c0,eta0));
end
[a,ka] = max(rH); [b1,kb] = min(rH);
fprintf('\nhorizontal: from %.2f dB at %.0f MHz to %.2f dB at %.0f MHz\n', ...
        a, fs(ka)/1e6, b1, fs(kb)/1e6);
[a,ka] = max(rV); [b1,kb] = min(rV);
fprintf('vertical  : from %.2f dB at %.0f MHz to %.2f dB at %.0f MHz\n', ...
        a, fs(ka)/1e6, b1, fs(kb)/1e6);

fprintf('\n--- the +-4 dB criterion as a stray reflection\n');
for tol = [4 -4]
  rho = abs(10^(tol/20)-1);
  fprintf('a deviation of %+d dB needs |Gamma| = %.3f, that is %.1f dB\n', ...
          tol, rho, 20*log10(rho));
end

s = 1:4:400;
fprintf('\nratio, horizontal polarisation:\n');
fprintf('(%.4g,%.3f) ', [fs(s)/1e6; rH(s)]); fprintf('\n');
fprintf('\nratio, vertical polarisation:\n');
fprintf('(%.4g,%.3f) ', [fs(s)/1e6; rV(s)]); fprintf('\n');

% ---------------- figure
figure;
semilogx(fs/1e6, rH, 'k-', 'LineWidth', 1.6); hold on;
semilogx(fs/1e6, rV, 'k-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.4);
semilogx([30 1000], 20*log10(10/3)*[1 1], 'k--');
grid on; xlim([30 1000]); ylim([2 16]);
xlabel('$f\ [\mathrm{MHz}]$', 'Interpreter', 'latex');
ylabel('$20\log_{10}\left(E_{\max,3\,\mathrm{m}}/E_{\max,10\,\mathrm{m}}\right)\ [\mathrm{dB}]$', ...
       'Interpreter', 'latex');
legend({'horizontal, $\Gamma=-1$', 'vertical, $\Gamma=+1$', ...
        'free space, $20\log_{10}(10/3)$'}, ...
       'Interpreter', 'latex', 'Location', 'northeast');
set(gca, 'TickLabelInterpreter', 'latex');
