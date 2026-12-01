% rlc_periodic_response.m
%
% Response of a series RLC circuit to a piecewise-linear periodic source
% (Chapter 4, Sections "Computation techniques" and "Response of a circuit to
% a periodic source"). The script
%
%   1) computes the coefficients c_n of the asymmetric triangular waveform of
%      the worked exercise, both with the closed form obtained by repeated
%      differentiation and by numerical integration of the definition, and
%      checks them against Parseval's theorem;
%   2) computes the coefficients of the trapezoidal clock;
%   3) evaluates the transfer functions of the series RLC towards the
%      capacitor (second-order low pass) and towards the resistor (band pass);
%   4) prints the two harmonic tables quoted in the notes and reconstructs the
%      waveforms in the time domain.
%
% Produces RLC_sources.png, RLC_spectra.png and RLC_time.png.
%
% Inclusion widths in the notes:
%   RLC_sources, RLC_spectra, RLC_time   0.88\linewidth (10.7 cm) -> canvas 14.2 cm
%
% Requires: fig_style.m, save_fig.m

clear
close all
fig_style;

% ================= data =================
f0 = 100e3;             % repetition frequency of both sources [Hz]
T  = 1/f0;
w0 = 2*pi*f0;

IM = 0.5;               % peak of the triangular current [A]
t1 = 7e-6;              % rising ramp [s]
t2 = T - t1;            % falling ramp [s]

A   = 3.3;              % amplitude of the trapezoidal clock [V]
duty = 0.45;
tau = duty*T;           % pulse width at 50% [s]
tr  = 10e-9;            % rise time = fall time [s]

VM = 1.65;              % peak of the triangular voltage source [V]

L = 10e-6;
C = 10e-9;
R = 3.3;

wr = 1/sqrt(L*C);
fr = wr/(2*pi);
Q  = sqrt(L/C)/R;

% The three expressions used repeatedly below, written as anonymous functions
% so that the script stays a single file. SINCPI is sin(pi x)/(pi x), which is
% never evaluated at x = 0 here; V_TRAP and V_TRI return one period of the two
% sources, the time being folded into [0,T) by FOLD.
sincpi = @(x) sin(pi*x)./(pi*x);
fold   = @(t) mod(t, T);
v_trap = @(t) A*( (fold(t) <  tr).*(fold(t)/tr) ...
                + (fold(t) >= tr  & fold(t) <  tau) ...
                + (fold(t) >= tau & fold(t) <  tau+tr).*(1 - (fold(t)-tau)/tr) );
v_tri  = @(t) (fold(t) <= t1).*(-VM + 2*VM*fold(t)/t1) ...
            + (fold(t) >  t1).*( VM - 2*VM*(fold(t)-t1)/t2);

nh = 1:50;              % harmonics used everywhere below
f  = nh*f0;

% ================= coefficients of the two sources =================
% Triangular waveform: two differentiations give two impulse trains of
% strength K = S1 - S2 = 2*IM*T/(t1*t2), one delayed by t1; dividing their
% coefficients by (j*n*w0)^2 gives
%
%   c_n = -j 4 IM /((n w0)^2 t1 t2) sin(n pi t1/T) exp(-j n pi t1/T)
%
cn_tri = -1j*4*IM./((nh*w0).^2*t1*t2).*sin(nh*pi*t1/T).*exp(-1j*nh*pi*t1/T);
c0_tri = 0;             % each ramp sweeps [-IM,+IM]: zero mean

% Trapezoidal clock, from the expression of the notes with tau_r = tau_f
cn_trap = A*tau/T*sincpi(nh*tau/T).*sincpi(nh*tr/T).*exp(-1j*nh*w0*(tau+tr)/2);
c0_trap = A*tau/T;

% check of the triangular coefficients against the definition
Nq = 200000;
tq = ((0:Nq-1) + 0.5)*T/Nq;
xq = (tq <= t1).*(-IM + 2*IM*tq/t1) + (tq > t1).*(IM - 2*IM*(tq - t1)/t2);
cq = zeros(size(nh));
for k = 1:length(nh)
    cq(k) = sum(xq.*exp(-1j*nh(k)*w0*tq))/Nq;
end
fprintf('\ntriangular waveform\n');
fprintf('  closed form vs numerical integration, max |difference| = %.2e A\n', ...
       max(abs(cq - cn_tri)));

% Parseval
fprintf('  mean square value IM^2/3 = %.6g A^2 (rms = %.6g A)\n', ...
       IM^2/3, IM/sqrt(3));
for N = [5 10 20 50]
    fprintf('  sum of |c_n|^2 over |n| <= %2d : %.6g A^2 (%.4f %% of the total)\n', ...
           N, 2*sum(abs(cn_tri(1:N)).^2), ...
           100*2*sum(abs(cn_tri(1:N)).^2)/(IM^2/3));
end

% ================= transfer functions =================
u  = f/fr;
HC = 1./(1 - u.^2 + 1j*u/Q);                % across the capacitor, low pass
HR = (1j*u/Q)./(1 - u.^2 + 1j*u/Q);         % across the resistor, band pass

fprintf('\nseries RLC: fr = %.1f kHz, sqrt(L/C) = %.1f ohm, Q = %.2f\n', ...
       fr/1e3, sqrt(L/C), Q);
fprintf('  fr/Q = %.1f kHz, 20 log10 Q = %.2f dB, 2L/R = %.2f us\n', ...
       fr/Q/1e3, 20*log10(Q), 2*L/R*1e6);
fprintf('  |H_C| at the 5th harmonic (500 kHz) = %.3f\n', abs(HC(5)));

% ================= harmonic tables =================
cp_trap = 2*abs(cn_trap);       % unilateral amplitudes
cp_tri  = 2*abs(cn_tri)*VM/IM;  % the triangle is used as a voltage of peak VM

fprintf('\ntrapezoidal clock (A = %.1f V, duty = %.2f, tr = %.0f ns)\n', ...
       A, duty, tr*1e9);
fprintf('   n  f [kHz]  |cn+| [V]   |HC|     |HR|   |VC| [V]  |VR| [V]\n');
for k = 1:10
    fprintf('  %2d  %7.0f  %9.4f  %7.3f  %7.3f  %8.3f  %8.3f\n', ...
           nh(k), f(k)/1e3, cp_trap(k), abs(HC(k)), abs(HR(k)), ...
           cp_trap(k)*abs(HC(k)), cp_trap(k)*abs(HR(k)));
end
fprintf('  c0 = A tau/T = %.3f V, |HC(0)| = 1, |HR(0)| = 0\n', c0_trap);
fprintf('  output 5th / output 1st = %.3f (input ratio %.3f)\n', ...
       cp_trap(5)*abs(HC(5))/(cp_trap(1)*abs(HC(1))), cp_trap(5)/cp_trap(1));

fprintf('\ntriangular voltage source (VM = %.2f V, t1 = %.0f us, t2 = %.0f us)\n', ...
       VM, t1*1e6, t2*1e6);
fprintf('   n  f [kHz]  |cn+| [V]   |HC|    |VC| [V]\n');
for k = 1:10
    fprintf('  %2d  %7.0f  %9.4f  %7.3f  %8.3f\n', ...
           nh(k), f(k)/1e3, cp_tri(k), abs(HC(k)), cp_tri(k)*abs(HC(k)));
end
fprintf('  output 5th / output 1st = %.3f (input ratio %.3f)\n', ...
       cp_tri(5)*abs(HC(5))/(cp_tri(1)*abs(HC(1))), cp_tri(5)/cp_tri(1));
fprintf('  clock vs triangle at 500 kHz: %.2f dB at the source and at the output\n', ...
       20*log10(cp_trap(5)/cp_tri(5)));

% ================= the two sources in the time domain =================
ts = linspace(0, 1.5*T, 4000);
vs_trap = v_trap(ts);
vs_tri  = v_tri(ts);

figure
subplot(2,1,1)
plot(ts*1e6, vs_trap, 'k')
ylabel('$v_s\ [\mathrm{V}]$')
ylim([-0.6 4.2]); grid on
subplot(2,1,2)
plot(ts*1e6, vs_tri, 'k')
xlabel('$\mathrm{Time}\ [\mu\mathrm{s}]$')
ylabel('$v_s\ [\mathrm{V}]$')
ylim([-2.4 2.4]); grid on
save_fig('RLC_sources', 14.2, 9)

% ================= line spectra and |H_C| =================
fc = logspace(log10(5e4), log10(2.2e6), 800);
HCc = 1./(1 - (fc/fr).^2 + 1j*(fc/fr)/Q);

figure
hold on
p1 = stem(f(1:20)/1e3, cp_trap(1:20), 'filled');
p2 = stem(f(1:20)/1e3, cp_trap(1:20).*abs(HC(1:20)), 'k', 'filled');
plot(fc/1e3, abs(HCc)*3/10, 'b--')
set(p1, 'Color', [0.6 0.6 0.6], 'LineWidth', 2.0, 'MarkerSize', 3);
set(p2, 'LineWidth', 0.9, 'MarkerSize', 3);
hold off
xlim([0 2050]); ylim([0 3.1]); grid on
xlabel('$\mathrm{Frequency}\ [\mathrm{kHz}]$')
ylabel('$\mathrm{harmonic\ amplitude}\ [\mathrm{V}]$')
legend({'$\left|c_n^+\right|$, source', ...
        '$\left|V_{C,n}\right|$, capacitor', ...
        '$\left|H_C\right|/10\times 3$'}, 'Location', 'northeast')
save_fig('RLC_spectra', 14.2, 9)

% ================= reconstruction over two periods =================
tt = linspace(0, 2*T, 4000);
vC_trap = c0_trap*ones(size(tt));
vC_tri  = zeros(size(tt));
for k = 1:length(nh)
    ck = cn_trap(k)*HC(k);
    vC_trap = vC_trap + 2*abs(ck)*cos(nh(k)*w0*tt + angle(ck));
    ck = cn_tri(k)*VM/IM*HC(k);
    vC_tri  = vC_tri  + 2*abs(ck)*cos(nh(k)*w0*tt + angle(ck));
end
fprintf('\nreconstruction with %d harmonics:\n', length(nh));
fprintf('  trapezoid: vC from %.3f V to %.3f V\n', min(vC_trap), max(vC_trap));
fprintf('  triangle : vC from %.3f V to %.3f V\n', min(vC_tri),  max(vC_tri));

figure
subplot(2,1,1)
plot(tt*1e6, v_trap(tt), 'Color', [0.58 0.58 0.58])
hold on
plot(tt*1e6, vC_trap, 'k')
hold off
ylabel('$[\mathrm{V}]$')
ylim([-4.8 8.6]); grid on
legend({'$v_s(t)$', '$v_C(t)$'}, 'Location', 'northeast')
subplot(2,1,2)
plot(tt*1e6, v_tri(tt), 'Color', [0.58 0.58 0.58])
hold on
plot(tt*1e6, vC_tri, 'k')
hold off
xlabel('$\mathrm{Time}\ [\mu\mathrm{s}]$')
ylabel('$[\mathrm{V}]$')
ylim([-3.1 3.0]); grid on
save_fig('RLC_time', 14.2, 10)
