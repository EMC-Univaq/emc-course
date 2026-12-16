% pv_inverter_receiver.m
%
% What an EMI receiver reads on the harmonics of a photovoltaic inverter
% (chapter on measuring receivers and detectors, Exercise "the receiver in
% front of the harmonics of an inverter").
%
% Near 1 MHz the conducted emission of an inverter is a comb of lines spaced
% by the switching frequency, of practically equal amplitude over a few tens
% of kilohertz and in phase, as the lines of a pulse train are. The script
% simulates band B of CISPR 16-1-1 (Gaussian filter of 9 kHz at -6 dB,
% quasi-peak time constants of 1 ms and 160 ms) on the complex envelope of
% the comb around the tuned frequency, for:
%   (a) f_sw = 16 kHz, receiver tuned on a line and midway between two lines;
%   (b) f_sw = 4 kHz, lines closer than the bandwidth;
%   (c) f_sw = 16 kHz with a triangular modulation of +-1 kHz (spread
%       spectrum) at 250 Hz and at 1 kHz.
% The readings are referred to that of a single line, 0 dB. It also prints
% the closed-form values for (a) and (b) and the dwell criterion for (c).
%
% Requires: rx_detectors.m (this folder)
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));  addpath(here);

B  = 9e3;  tc = 1e-3;  td = 160e-3;        % band B of CISPR 16-1-1
fs = 400e3;  T = 1;  t = (0:round(fs*T)-1)/fs;
H  = @(f) 2.^(-(2*f/B).^2);

cases = {'16 kHz, tuned on line 63',            16e3,  63*16e3,      0,    0,   8; ...
         '16 kHz, tuned midway',                16e3,  63*16e3+8e3,  0,    0,   8; ...
         '4 kHz, tuned on line 250',             4e3, 250*4e3,       0,    0,  20; ...
         '4 kHz, tuned midway',                  4e3, 250*4e3+2e3,   0,    0,  20; ...
         '16 kHz +-1 kHz at 250 Hz, line 63',   16e3,  63*16e3,    1e3,  250,  12; ...
         '16 kHz +-1 kHz at 1 kHz, line 63',    16e3,  63*16e3,    1e3, 1000,  12};
fprintf('%-38s %8s %8s %8s   [dB re one line]\n', 'case', 'peak', 'QP', 'average');
for c = 1:size(cases,1)
    fsw = cases{c,2};  f0 = cases{c,3};  dlt = cases{c,4};  fm = cases{c,5};  Nn = cases{c,6};
    n0  = round(f0/fsw);  s = zeros(size(t));
    for n = n0-Nn:n0+Nn
        if dlt == 0
            ph = 2*pi*(n*fsw - f0)*t;
        else
            tri = 2*abs(2*mod(t*fm, 1) - 1) - 1;
            ph  = 2*pi*cumsum(n*(fsw + dlt*tri) - f0)/fs;
        end
        s = s + exp(1i*ph);
    end
    [pk, qp, av] = rx_detectors(s, fs, B, tc, td);
    fprintf('%-38s %8.2f %8.2f %8.2f\n', cases{c,1}, 20*log10([pk qp av]));
end

% closed forms
h8 = H(8e3);
fprintf('\n(a) midway, two lines at +-8 kHz: |H| = %.4f, peak 2|H| %.2f dB, average 4|H|/pi %.2f dB\n', ...
        h8, 20*log10(2*h8), 20*log10(4*h8/pi));
k  = 1:20;  sp = 1 + 2*sum(H(k*4e3));
fprintf('(b) 4 kHz, sum of the gains of the lines in phase: %.3f, %.2f dB\n', sp, 20*log10(sp));
fprintf('(c) dwell of harmonic 63 in the filter, B^2/(4 n Delta f_m): 250 Hz %.2f, 1 kHz %.2f\n', ...
        B^2/(4*63*1e3*250), B^2/(4*63*1e3*1000));
