% smps_cm_dm_estimate.m
%
% Estimate of the conducted emission of an off-line converter at the
% terminals of the stabilization network, and of the attenuation that the
% filter has to provide (Chapter on the conducted emissions of switching
% power supplies).
%
% Common mode: the switching node drives the stray capacitance Cp towards
% the reference plane, and the current returns through the two 50 ohm
% resistors of the LISN in parallel, so that Vc = 25*w*Cp*Venv. Note that
% the product is flat between the two corners of the envelope, because the
% differentiation of the capacitance cancels the 20 dB/decade fall.
%
% Differential mode: the switching current is absorbed by the bulk
% capacitor, and the fraction that escapes towards the mains is measured
% across the two 50 ohm resistors in series, Vd = 50*Ienv*|Zb|/|Zb+100|.
%
% Two conventions matter when the estimate is compared with a limit.
% The envelope gives the AMPLITUDE of a harmonic, while the receiver is
% calibrated in r.m.s. values: the level is the amplitude divided by
% sqrt(2), 3 dB less. And the harmonics of a converter are sinusoids, on
% which the peak, the quasi-peak and the average detector read the same:
% the limit that decides is the average one, 10 dB below the quasi-peak.
%
% Produces smps_cm_dm.png and prints the required attenuations.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

% ------------------------------------------------------------ converter data
f0  = 100e3;  D = 0.38;  tr = 50e-9;
Vsw = 400;    Ipk = 2;
Cp  = 30e-12;              % stray capacitance of the switching node [F]
Cb  = 100e-6;              % bulk capacitor [F]
esr = 0.2;                 % its equivalent series resistance [ohm]
esl = 20e-9;               % its equivalent series inductance [H]
margin = 6;                % design margin [dB]

f = logspace(log10(150e3), log10(30e6), 400)';
w = 2*pi*f;

% ------------------------------------------------------------- the two modes
Venv = envelope_trapezoid(f, Vsw, D, tr, f0);    % amplitudes
Ienv = envelope_trapezoid(f, Ipk, D, tr, f0);

Vc = 25*w*Cp.*Venv/sqrt(2);                      % common mode, r.m.s. [V]
Zb = esr + 1j*w*esl + 1./(1j*w*Cb);              % bulk capacitor
Vd = 50*Ienv.*abs(Zb)./abs(Zb + 100)/sqrt(2);    % differential mode, r.m.s. [V]

limQ = cispr_classB(f);                          % quasi-peak limit [dBuV]
limA = cispr_classB(f, 'AV');                    % average limit [dBuV]
Vc_dB = 20*log10(Vc/1e-6);
Vd_dB = 20*log10(Vd/1e-6);

Acm = Vc_dB - limA + margin;                     % required attenuation [dB]
Adm = Vd_dB - limA + margin;

% ----------------------------------------------------------------- printout
fprintf('common-mode plateau: amplitude %.1f mV, %.1f mV r.m.s., %.1f dBuV\n', ...
        25*2*pi*5e5*Cp*envelope_trapezoid(5e5, Vsw, D, tr, f0)*1e3, ...
        interp1(f, Vc, 5e5)*1e3, interp1(f, Vc_dB, 5e5));
fprintf('differential mode at 150 kHz: %.1f mV r.m.s., %.1f dBuV\n', ...
        Vd(1)*1e3, Vd_dB(1));
[ec, ic] = max(Vc_dB - limA);
[ed, id] = max(Vd_dB - limA);
fprintf('common mode  : %5.1f dBuV at %6.3f MHz, %5.1f dB above the AV limit\n', ...
        Vc_dB(ic), f(ic)/1e6, ec);
fprintf('               (%5.1f dB above the QP limit)\n', max(Vc_dB - limQ));
fprintf('differential : %5.1f dBuV at %6.3f MHz, %5.1f dB above the AV limit\n', ...
        Vd_dB(id), f(id)/1e6, ed);
fprintf('required attenuation, margin included: Acm = %.1f dB, Adm = %.1f dB\n', ...
        max(Acm), max(Adm));
fprintf('common-mode requirement at 150 kHz: %.1f dB\n', Acm(1));
fprintf('series resonance of the bulk capacitor: %.1f kHz\n', ...
        1/(2*pi*sqrt(esl*Cb))/1e3);

% ------------------------------------------------------------------- figure
figure(1)
semilogx(f, Vc_dB, 'k-'); hold on
semilogx(f, Vd_dB, 'k--');
semilogx(f, limQ, '-',  'Color', [0.45 0.45 0.45]);
semilogx(f, limA, '--', 'Color', [0.45 0.45 0.45]);
grid on
axis([150e3 30e6 28 115])
xlabel('$f\ [\mathrm{Hz}]$')
ylabel('$\mathrm{dB}\mu\mathrm{V}$')
legend('common mode $V_c$', 'differential mode $V_d$', ...
       'class B, quasi-peak', 'class B, average', 'Location', 'SouthWest')
save_fig(1, 'smps_cm_dm', 16, 10);
