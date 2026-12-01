% smps_spectrum.m
%
% Switching waveforms of an off-line converter and their spectral envelope
% (Chapter on the conducted emissions of switching power supplies).
%
% The voltage of the switching node and the current drawn from the bulk
% capacitor are trains of trapezoidal pulses. The script builds them in the
% time domain, computes the harmonic amplitudes by the discrete Fourier
% transform and compares them with the envelope
%
%     2*A*D                                   f < f1 = 1/(pi*D*T)
%     2*A*D * (f1/f)                     f1 < f < f2 = 1/(pi*tr)
%     2*A*D * (f1/f) * (f2/f)                 f > f2
%
% Produces smps_waveforms.png and smps_envelope.png and prints the two
% corner frequencies and the levels used in the text.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

% ------------------------------------------------------------ converter data
f0   = 100e3;              % switching frequency [Hz]
D    = 0.38;               % duty cycle
tr   = 50e-9;              % transition time [s]
Vsw  = 400;                % voltage of the switching node [V]
Ipk  = 2;                  % peak current of the input loop [A]
T    = 1/f0;

f1 = 1/(pi*D*T);           % first corner of the envelope
f2 = 1/(pi*tr);            % second corner of the envelope
fprintf('f1 = %.1f kHz   f2 = %.2f MHz\n', f1/1e3, f2/1e6);
fprintf('plateau of the envelope: %.1f V and %.3f A\n', 2*Vsw*D, 2*Ipk*D);

% ------------------------------------------------------- waveforms in time
Ncyc = 2.5;                                  % cycles drawn
t    = linspace(0, Ncyc*T, 1400);
vsw  = trapezoid(t, Vsw, D, tr, T);
iin  = trapezoid(t, Ipk, D, tr, T);

figure(1)
subplot(2,1,1)
plot(t*1e6, vsw, 'k-'); grid on
axis([0 Ncyc*T*1e6 -40 460])
ylabel('$v_{sw}\ [\mathrm{V}]$')
subplot(2,1,2)
plot(t*1e6, iin, 'k-'); grid on
axis([0 Ncyc*T*1e6 -0.2 2.3])
xlabel('$t\ [\mu\mathrm{s}]$')
ylabel('$i_{in}\ [\mathrm{A}]$')
save_fig(1, 'smps_waveforms', 16, 8);

% --------------------------------------------- harmonics by the DFT and envelope
Nh   = 300;                                  % harmonics computed
Ns   = 2^16;                                 % samples in one period
ts   = (0:Ns-1)'*T/Ns;
vs   = trapezoid(ts, Vsw, D, tr, T);
Ck   = fft(vs)/Ns;                           % complex Fourier coefficients
n    = (1:Nh)';
fh   = n*f0;
Ah   = 2*abs(Ck(n+1));                       % unilateral amplitudes

f    = logspace(log10(0.8*f0), log10(3e7), 400)';
env  = envelope_trapezoid(f, Vsw, D, tr, f0);

figure(2)
loglog(fh, Ah, 'k.', 'MarkerSize', 6); hold on
loglog(f, env, 'k-'); grid on
axis([1e5 3e7 1e-2 1e3])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('harmonic amplitude $[\mathrm{V}]$')
legend('harmonics', 'envelope', 'Location', 'SouthWest')
save_fig(2, 'smps_envelope', 16, 10);

% ------------------------------------------------------------ printed values
for fq = [150e3 500e3 1e6 5e6 1e7 3e7]
    fprintf('f = %6.2f MHz : envelope of v = %8.2f V, of i = %7.4f A\n', ...
            fq/1e6, envelope_trapezoid(fq, Vsw, D, tr, f0), ...
            envelope_trapezoid(fq, Ipk, D, tr, f0));
end
