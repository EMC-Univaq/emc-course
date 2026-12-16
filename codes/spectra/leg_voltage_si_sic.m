% leg_voltage_si_sic.m
%
% Spectrum of the leg voltage of an inverter with silicon IGBTs and with
% silicon-carbide MOSFETs (chapter on harmonic analysis, Example "the leg
% voltage of an inverter: silicon and silicon carbide").
%
% The leg voltage is a trapezoidal wave of amplitude V_dc, duty cycle 1/2,
% with a rise time tr and a fall time tf that need not be equal. Its
% derivative is a pair of rectangular pulses, of heights A/tr and -A/tf, so
% that the unilateral coefficients are bounded by
%   |c_n+| <= (A/(n*pi)) * ( |sinc(pi f tr)| + |sinc(pi f tf)| ),
% which reduces to the envelope of the chapter for tr = tf. Replacing each
% |sinc(x)| by its own envelope min(1, 1/x) gives the asymptotes, which are
% the bound used for the levels. The script
% computes the exact harmonics by the formula of the derivative, checks
% them against the bound, and prints the corner frequencies and the levels
% at 150 kHz, 1 MHz, 10 MHz and 30 MHz for three cases: IGBT at 8 kHz, SiC
% MOSFET at 8 kHz and SiC MOSFET at 32 kHz. It also writes the pgfplots
% coordinates of the three bounds to leg_voltage_si_sic.pgf.
%
% Runs under Octave and Matlab.

clear; close all;

A   = 560;                                   % dc-link voltage [V]
cs  = {'IGBT, 8 kHz', 8e3, 200e-9, 100e-9; ...
       'SiC, 8 kHz',  8e3,  20e-9,  20e-9; ...
       'SiC, 32 kHz', 32e3, 20e-9,  20e-9};  % name, fsw, rise, fall (leg voltage)
sincp = @(x) abs(sin(x)./x);
env   = @(x) min(1, 1./x);
fq  = [150e3 1e6 10e6 30e6];
dBuV = @(v) 20*log10(v/1e-6);

bound = @(f, fsw, tr, tf) A*fsw./(pi*f).*(env(pi*f*tr) + env(pi*f*tf));
fprintf('%-13s %9s %9s %9s | levels of the bound [dBuV] at 0.15, 1, 10, 30 MHz\n', ...
        'case', '1/pi tau', '1/pi tr', '1/pi tf');
L = zeros(3, numel(fq));
for c = 1:3
    fsw = cs{c,2};  tr = cs{c,3};  tf = cs{c,4};  T = 1/fsw;  tau = T/2;
    L(c,:) = dBuV(bound(fq, fsw, tr, tf));
    fprintf('%-13s %7.1f k %7.2f M %7.2f M | %7.1f %7.1f %7.1f %7.1f\n', cs{c,1}, ...
            1/(pi*tau)/1e3, 1/(pi*tr)/1e6, 1/(pi*tf)/1e6, L(c,:));
    % exact harmonics: derivative = +A/tr on [0,tr], -A/tf on [tau, tau+tf]
    n  = 1:round(30e6/fsw);  w = 2*pi*n*fsw;
    cd = (A/T)*(exp(-1i*w*tr/2).*sin(w*tr/2)./(w*tr/2) ...
              - exp(-1i*w*(tau+tf/2)).*sin(w*tf/2)./(w*tf/2));
    cn = 2*abs(cd./(1i*w));
    r  = cn./bound(n*fsw, fsw, tr, tf);
    fprintf('              exact harmonics / bound: max %.4f\n', max(r));
end
fprintf('\ndifferences [dB]:  SiC 8 kHz - IGBT    SiC 32 kHz - IGBT\n');
for k = 1:numel(fq)
    fprintf('  %6.2f MHz      %8.1f            %8.1f\n', fq(k)/1e6, L(2,k)-L(1,k), L(3,k)-L(1,k));
end

% pgfplots coordinates of the three bounds, 10 kHz to 100 MHz
ff  = logspace(4, 8, 161);
fid = fopen('leg_voltage_si_sic.pgf', 'w');
for c = 1:3
    fprintf(fid, '%% %s\n\\addplot coordinates {', cs{c,1});
    fprintf(fid, '(%.4g,%.1f) ', [ff; dBuV(bound(ff, cs{c,2}, cs{c,3}, cs{c,4}))]);
    fprintf(fid, '};\n');
end
fclose(fid);
fprintf('\npgfplots coordinates written to leg_voltage_si_sic.pgf\n');
