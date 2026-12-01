% Square_pulse_train.m
%
% Rectangular pulse train (Chapter 4): waveform, two-sided and one-sided
% spectra of the coefficients c_n with their envelopes, and superposition of
% the harmonics. Produces Square_pulse_train.png, cnm.png, cnp.png,
% cn_osm.png, cn_osp.png and Superposition_harmonics.png.
%
% Inclusion widths in the notes:
%   Square_pulse_train        0.90\linewidth (10.9 cm)  ->  canvas 14.5 cm
%   cnm, cnp, cn_osm, cn_osp  0.48\linewidth ( 5.8 cm)  ->  canvas  7.7 cm
%
% Requires: fig_style.m, save_fig.m

clear
close all
fig_style;

% ================= time waveform =================
% Same numerical case as the spectra below: A = 1, tau = 0.2 us, T = 1 us,
% hence a duty cycle D = tau/T = 0.2. Written without square() so that the
% script also runs under Octave without the signal package.
A0 = 1;  tau0 = 0.2e-6;  T0 = 1e-6;
t = linspace(-1.15*T0, 2.15*T0, 20000);
x = A0*(mod(t, T0) < tau0);

figure
plot(t*1e6, x, '-')
xlabel('$\mathrm{Time}\ [\mu\mathrm{s}]$')
ylabel('$x(t)$')
ylim([-0.35 1.65])
xlim([-1.15 2.15])
grid on
save_fig('Square_pulse_train', 14.5, 8)
fprintf('A = %g, tau = %g us, T = %g us, D = tau/T = %g\n', ...
       A0, tau0*1e6, T0*1e6, tau0/T0);

% ================= two-sided spectrum =================
% Note: when tau/T = 0.5 only the odd harmonics exist; the even ones are
% zero, but their phase is returned as +pi or -pi.
A = 1;  tau = 0.2e-6;  T = 1e-6;
number_harmonics = 31;
f0 = 1/T;
harmonics = linspace(-fix(number_harmonics/2), fix(number_harmonics/2), number_harmonics);
f  = harmonics*f0;

cn = A*tau/T*sin(harmonics*pi*tau/T)./(harmonics*pi*tau/T).*exp(-1j*harmonics*pi*tau/T);
cn(fix(number_harmonics/2)+1) = A*tau/T;
cnm = abs(cn);
cnp = angle(cn);

f_envelope = linspace(-f(end), f(end), number_harmonics*5);
envelope   = A*tau/T*sin(f_envelope*pi*tau)./(f_envelope*pi*tau).*exp(-1j*f_envelope*pi*tau);
envelopem  = abs(envelope);
envelopep  = angle(envelope);

figure
hold on
p = stem(f, cnm, 'k', 'filled');
plot(f_envelope, envelopem)
set(p, 'LineWidth', 1.4, 'MarkerSize', 4);
hold off
xlabel('$\mathrm{Frequency}\ [\mathrm{Hz}]$')
ylabel('$\left|c_n\right|$')
save_fig('cnm', 7.7, 6)

figure
hold on
p = stem(f, cnp, 'k', 'filled');
plot(f_envelope, envelopep)
set(p, 'LineWidth', 1.4, 'MarkerSize', 4);
hold off
xlabel('$\mathrm{Frequency}\ [\mathrm{Hz}]$')
ylabel('$\angle c_n\ [\mathrm{rad}]$')
save_fig('cnp', 7.7, 6)

% ================= one-sided spectrum =================
cn_os = 2*cn;
cn_os = cn_os(fix(number_harmonics/2)+1:end);
cn_os(1) = cn_os(1)/2;
cn_osm = abs(cn_os);
cn_osp = angle(cn_os);
f_os = f(fix(number_harmonics/2)+1:end);

f_envelope_os = f_envelope(fix(length(f_envelope)/2)+1:end);
envelope_os   = 2*envelope;
envelope_os   = envelope_os(fix(length(f_envelope)/2)+1:end);
envelope_osm  = abs(envelope_os);
envelope_osp  = angle(envelope_os);

figure
hold on
p = stem(f_os, cn_osm, 'k', 'filled');
plot(f_envelope_os, envelope_osm)
set(p, 'LineWidth', 1.4, 'MarkerSize', 4);
hold off
xlabel('$\mathrm{Frequency}\ [\mathrm{Hz}]$')
ylabel('$\left|c^+_n\right|$')
save_fig('cn_osm', 7.7, 6)

figure
hold on
p = stem(f_os, cn_osp, 'k', 'filled');
plot(f_envelope_os, envelope_osp)
set(p, 'LineWidth', 1.4, 'MarkerSize', 4);
hold off
xlabel('$\mathrm{Frequency}\ [\mathrm{Hz}]$')
ylabel('$\angle c^+_n\ [\mathrm{rad}]$')
save_fig('cn_osp', 7.7, 6)

% ================= numbers quoted in the text =================
fprintf('c_0 = A tau/T                     = %.5f\n', A*tau/T);
fprintf('max|c_n| = c_0                     = %.5f\n', max(cnm));
fprintf('|c_1^+| = 2 A tau/T sinc(tau/T)    = %.5f\n', cn_osm(2));
fprintf('|c_2^+|                            = %.5f\n', cn_osm(3));
fprintf('envelope zeros at multiples of 1/tau = %.3f MHz\n', 1/tau/1e6);
fprintf('phase step between adjacent lines  = %.5f rad = -pi tau/T\n', ...
       -pi*tau/T);

% ================= superposition of the harmonics =================
% (figure not included in the notes; useful for the slides)
A = 1;  tau = 0.5;  T = 1;  omega0 = 2*pi/T;
time = linspace(0, T, 1000);
n = 1:2:201;
x  = A*tau/T*ones(1, length(time));
xn = zeros(length(n), length(time));
for k = 1:length(n)
   xn(k,:) = 2*A./(n(k)*pi)*sin(n(k)*omega0*time);
   x = x + xn(k,:);
end

figure
plot(time, x, 'b', time, A*tau/T*ones(size(time)), time, xn)
xlabel('$\mathrm{Time}\ [\mathrm{s}]$')
ylabel('$x(t)$')
save_fig('Superposition_harmonics', 14.5, 8)
