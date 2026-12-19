% smps_spread_spectrum.m
%
% What a measuring receiver reads when the switching frequency of a
% converter is modulated (Chapter on the conducted emissions of switching
% power supplies).
%
% The disturbance is taken as a set of harmonics of equal and constant
% amplitude: it is the worst case, in which every harmonic sits on the
% envelope, and it is what the common-mode voltage of a converter looks
% like between the two corners of its spectrum. (In a real converter the
% amplitude follows the instantaneous frequency, which moves the readings
% by a few tenths of a decibel.) The fundamental frequency is
% f0*(1 + delta*tri(fm*t)), with tri a triangular
% wave of unit amplitude, so that the n-th harmonic sweeps a band
% 2*n*delta*f0 wide, fm times per second in each direction.
%
% The receiver is the one of CISPR band B: a Gaussian filter 9 kHz wide at
% -6 dB, followed by the three detectors. For each harmonic the filter is
% tuned every kilohertz over the interval f0 centered on it, and the highest
% reading of each detector is kept, which is what a scan reports:
%
%   peak        largest value of the envelope;
%   average     mean value of the envelope;
%   quasi-peak  level at which the charge through 1 ms, when the envelope
%               is above it, balances the discharge through 160 ms, when
%               it is below;
%   r.m.s.      square root of the mean square, which no CISPR detector of
%               band B measures, and to which the formula
%               10*log10(2*n*delta*f0/B) applies.
%
% All readings are referred to that of the unmodulated harmonic, which is
% the same for the four detectors.
%
% Produces smps_spread.png and prints the reductions quoted in the text and
% the effect on the attenuation that the common-mode filter must provide.
% The other rows of the table of the text are obtained with fm = 250, 4e3
% and 10e3.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

f0    = 100e3;             % switching frequency [Hz]
delta = 0.05;              % relative deviation
fm    = 1e3;               % modulation frequency [Hz]
B6    = 9e3;               % bandwidth at -6 dB [Hz]
tc    = 1e-3;  td = 160e-3;   % quasi-peak time constants of band B [s]

a   = 4*log(2)/B6^2;       % filter exp(-a*df^2): -6 dB at +-B6/2
Bn  = sqrt(pi/(2*a));      % noise bandwidth
ns  = unique([2:60, round(logspace(log10(60), log10(300), 20))]);
red = zeros(numel(ns), 4); % reductions: peak, quasi-peak, average, r.m.s.

Tm = 1/fm;
for q = 1:numel(ns)
    n   = ns(q);
    % harmonics whose swept band can enter the filter during the scan
    klo = max(1, floor((n*f0 - f0/2 - 4*B6)/(f0*(1 + delta))));
    khi = ceil((n*f0 + f0/2 + 4*B6)/(f0*(1 - delta)));
    off = max(abs(khi*f0*(1 + delta) - n*f0), abs(klo*f0*(1 - delta) - n*f0)) + 8*B6;
    N   = 2*ceil(2.5*off*Tm/2);  fs = N/Tm;
    t   = (0:N-1)'/fs;
    % phase of the fundamental: 2*pi*integral of the instantaneous frequency
    x   = mod(fm*t, 1);
    ti  = 2*x.^2.*(x < 0.25) + (2*x - 2*x.^2 - 0.25).*(x >= 0.25 & x < 0.75) ...
          + (2*x.^2 - 4*x + 2).*(x >= 0.75);
    ph  = 2*pi*(f0*t + f0*delta/fm*ti);
    s   = zeros(N, 1);
    for k = klo:khi
        s = s + exp(1j*(k*ph - 2*pi*n*f0*t));    % baseband, referred to n*f0
    end
    S   = fft(s);
    df  = [0:N/2-1, -N/2:-1]'*fs/N;
    best = zeros(1, 4);
    for d = -f0/2:1e3:f0/2                       % tuning of the receiver
        e  = abs(ifft(S.*exp(-a*(df - d).^2)));  % envelope at the filter output
        lo = 0; hi = max(e);                     % quasi-peak by bisection
        for it = 1:40
            V = (lo + hi)/2;
            if mean(max(e - V, 0))/tc > V/td*mean(e <= V), lo = V; else, hi = V; end
        end
        best = max(best, [max(e), V, mean(e), sqrt(mean(e.^2))]);
    end
    red(q, :) = -20*log10(best);
end

% ------------------------------------------------------------------ printout
fprintf('delta = %g %%, fm = %g kHz, B6 = %g kHz, noise bandwidth %.2f kHz\n', ...
        delta*100, fm/1e3, B6/1e3, Bn/1e3);
fprintf('  f [MHz]    peak   quasi-peak  average   r.m.s.   formula\n');
for n = [2 3 5 10 20 30 50 100 300]
    q = find(ns >= n, 1);
    fprintf('  %6.2f   %6.1f   %6.1f     %6.1f   %6.1f   %6.1f\n', ns(q)*f0/1e6, ...
            red(q, 1), red(q, 2), red(q, 3), red(q, 4), 10*log10(2*ns(q)*delta*f0/B6));
end
fprintf('the bands of adjacent harmonics touch at n = 1/(2 delta) = %g\n', ...
        1/(2*delta));
fprintf('beyond it the r.m.s. reduction cannot exceed 10log10(f0/B6) = %.1f dB\n', ...
        10*log10(f0/B6));

% effect on the common-mode requirement of the example: plateau of 98.6 dBuV
% up to f2, 20 dB per decade beyond it
f    = ns'*f0;
lev  = 98.57 - 20*log10(max(1, f/6.366e6));
ex0  = lev - cispr_classB(f, 'AV');                      % without modulation
exQ  = lev - red(:, 2) - cispr_classB(f);                % quasi-peak reading and limit
exA  = lev - red(:, 3) - cispr_classB(f, 'AV');          % average reading and limit
[m0, i0] = max(ex0);  [m1, i1] = max(max(exQ, exA));
fprintf('largest excess without modulation: %.1f dB at %.1f MHz (average limit)\n', ...
        m0, f(i0)/1e6);
fprintf('largest excess with modulation   : %.1f dB at %.1f MHz', m1, f(i1)/1e6);
if exQ(i1) > exA(i1)
    fprintf(' (quasi-peak limit)\n');
else
    fprintf(' (average limit)\n');
end
fprintf('attenuation saved: %.1f dB\n', m0 - m1);

% ------------------------------------------------------------------- figure
figure(1)
semilogx(f, red(:, 1), 'k-'); hold on
semilogx(f, red(:, 2), 'k--');
semilogx(f, red(:, 3), 'k-.');
semilogx(f, min(10*log10(2*ns'*delta*f0/B6), 10*log10(f0/B6)), '-', ...
         'Color', [0.55 0.55 0.55]);
grid on; axis([150e3 30e6 0 20])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('reduction of the reading $[\mathrm{dB}]$')
legend('peak', 'quasi-peak', 'average', 'power in the bandwidth', ...
       'Location', 'NorthWest')
save_fig(1, 'smps_spread', 16, 9);
