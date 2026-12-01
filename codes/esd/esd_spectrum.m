% esd_spectrum.m
%
% Spectrum of the contact-discharge current of IEC 61000-4-2, and its position
% with respect to the band of the conducted measurements (Chapter on
% electrostatic discharges).
%
% The rise time of 0.8 ns places the knee of the spectrum at 0.35/tr = 440 MHz.
% The tail gives a flat part up to about 3 MHz and 20 dB/decade after it; the
% first peak gives a shelf above 100 MHz; beyond the knee the spectrum falls
% steeply. The whole of the conducted band, from 150 kHz to 30 MHz, lies on the
% part produced by the tail, which is to say that the conducted measurement
% sees nothing of the first peak. The energy that matters lies a decade
% higher, where a ferrite is a resistor, a capacitor is an inductor and every
% centimeter of wire has an impedance of tens of ohms.
%
% The spectrum is computed by evaluating the Fourier integral of the waveform
% directly at logarithmically spaced frequencies, with a time step fine enough
% to resolve the front and a window long enough to contain the tail; the
% script prints the checks that justify both choices. A discrete Fourier
% transform would have a resolution of 1/T = 1 MHz and nothing to say below
% it. The spectrum is referred to its value at zero frequency, which is the
% charge delivered by the discharge, so that the flat part below a few
% megahertz lies at 0 dB.
%
% Produces esd_spectrum.png.
%
% Requires: esd_current.m, fig_style.m, save_fig.m

clear;
close all
fig_style;

tr = 0.8e-9;                     % rise time of the standard [s]
T  = 1e-6;                       % observation window [s]
N  = 2^18;                       % number of samples
dt = T/N;
fs = 1/dt;

fprintf('\nwindow %.1f us, %d samples, step %.1f ps\n', T*1e6, N, dt*1e12);
fprintf('samples on the front: %.0f\n', tr/dt);
fprintf('Nyquist frequency: %.1f GHz\n', fs/2/1e9);

t = (0:N-1)'*dt;
i = esd_current(t, 8);
fprintf('residual current at the end of the window: %.3g A\n', i(end));

f = logspace(5, log10(3e9), 420)';
A = zeros(size(f));
for k = 1:numel(f)               % Fourier integral, frequency by frequency
    A(k) = abs(trapz(t, i.*exp(-2j*pi*f(k)*t)));
end
Q = trapz(t, i);                 % the value at f = 0 is the charge

fknee = 0.35/tr;
fprintf('knee frequency 0.35/tr = %.0f MHz\n', fknee/1e6);

kf  = @(fq) interp1(f, A, fq);
ref = Q;                         % low-frequency asymptote = charge [C]
fprintf('\nvalue at zero frequency (the charge): %.4g A/Hz\n', ref);
fprintf('spectral density, referred to it:\n');
for fq = [1e6 3e6 30e6 100e6 fknee 1e9]
    fprintf('   %8.1f MHz : %8.3g A/Hz  (%6.1f dB)\n', ...
            fq/1e6, kf(fq), 20*log10(kf(fq)/ref));
end

% ------------------------------------------------------------------- figure
sel = f >= 1e5 & f <= 3e9;
yl = [-60 2];
figure(1)
h1 = semilogx(f(sel), 20*log10(A(sel)/ref), 'k-'); hold on
hb = semilogx([150e3 150e3], yl, 'k:', [30e6 30e6], yl, 'k:');
hk = semilogx([fknee fknee], yl, 'k--');
grid on
axis([1e5 3e9 yl])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$|\mbox{\boldmath$I$}(f)|\ [\mathrm{dB}]$, referred to $f=0$')
legend([h1 hb(1) hk], {'spectrum of $i(t)$', 'conducted band', ...
       '$f_{knee}=0.35/t_r$'}, 'Location', 'SouthWest')
save_fig(1, 'esd_spectrum', 16, 10);
