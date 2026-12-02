% pq_pv_wallbox.m
%
% The numbers of the case study of the chapter on low-frequency
% disturbances: a 6 kW single-phase photovoltaic inverter without
% transformer and an 11 kW / 22 kW wallbox.
%
%  (1) which harmonic and flicker standard applies, from the rated current;
%  (2) the leakage current of a 6 kWp array through its capacitance to
%      ground (taken as 100 nF per kWp, an order of magnitude for crystalline
%      modules in a grounded frame; it can be several times larger in wet
%      weather or for thin-film modules):
%        - full bridge with a common-mode voltage free of switching
%          components (bipolar modulation, H5, HERIC): the array moves at
%          50 Hz with half the line voltage;
%        - a common-mode voltage with a switching component of 100 V at
%          16 kHz, for comparison;
%  (3) the start frequency of the d.c. port measurement of CISPR 11 for a
%      few cable lengths (60/L MHz between 3 and 30 m);
%  (4) the supraharmonic voltage of 2.3 V at 10 kHz reported in
%      IEC TR 61000-2-15:2023 against the compatibility level of
%      IEC 61000-2-2 at that frequency.

clear;  close all
U = 230;  f = 50;  w = 2*pi*f;

% --------------------------------------------------------------- (1)
cases = {'PV inverter, single-phase', 6e3, 1;  'wallbox, three-phase', 11e3, 3; ...
         'wallbox, three-phase', 22e3, 3;      'DC charger, three-phase', 50e3, 3};
fprintf('\n  equipment                     P [kW]   I [A]   harmonics          flicker\n');
for k = 1:size(cases, 1)
    P = cases{k,2};
    if cases{k,3} == 1, I = P/U; else, I = P/(sqrt(3)*400); end
    if I <= 16,     hs = '61000-3-2';  fl = '61000-3-3';
    elseif I <= 75, hs = '61000-3-12'; fl = '61000-3-11';
    else,           hs = 'none (national rules)'; fl = 'none (national rules)';
    end
    fprintf('  %-28s %6.0f  %6.1f   %-18s %s\n', cases{k,1}, P/1e3, I, hs, fl);
end

% --------------------------------------------------------------- (2)
Cpv = 6*100e-9;
I50 = w*Cpv*U/2;
Isw = 2*pi*16e3*Cpv*100;
fprintf('\nArray capacitance %.1f uF: leakage at 50 Hz (U/2 = %.0f V) %.1f mA;\n', 1e6*Cpv, U/2, 1e3*I50);
fprintf('  with 100 V of common-mode voltage at 16 kHz it would be %.1f A\n', Isw);

% --------------------------------------------------------------- (3)
fprintf('\nCISPR 11, d.c. port: start frequency of the measurement 60/L MHz\n');
for L = [3 5 10 20 30]
    fprintf('  L = %2d m: %5.2f MHz\n', L, 60/L);
end

% --------------------------------------------------------------- (4)
CL10 = 129.5 + (122 - 129.5)*log10(10/9)/log10(30/9);
fprintf('\nCompatibility level at 10 kHz: %.2f dB(uV) = %.2f V; measured 2.3 V = %.1f dB(uV)\n', ...
    CL10, 10^(CL10/20)/1e6, 20*log10(2.3e6));
