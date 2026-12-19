% emission_budget_converter.m
%
% Emission budget of a declared apparatus along the three elements of the EMC
% model (Exercise of the chapter "Introduction to Electromagnetic
% Compatibility").
%
% Source:        switching node of an off-line converter, trapezoidal voltage of
%                A = 325 V, f_s = 100 kHz, duty D = 0.45, t_r = t_f = 50 ns.
% Coupling path: the capacitance C_p = 20 pF between the switching node and the
%                grounded enclosure; the displacement current it carries is a
%                common-mode current, which returns through the protective earth
%                and closes on the 50 ohm that the measuring network presents
%                from each line conductor to earth, that is on 25 ohm.
% Victim:        the limit itself, CISPR 32 class B at the ac power port.
%
% The script prints every number quoted in the exercise and draws the measured
% voltage against the two limits, which is the figure of the result.
%
% Inclusion width in the notes: \linewidth (12,1 cm), hence a canvas of 16 cm.

clear
clc
close all

% ---------------------------------------------------------------- data
A    = 325;        % V,   amplitude of the switching node voltage
fs   = 100e3;      % Hz,  switching frequency
D    = 0.45;       % -,   duty cycle
tr   = 50e-9;      % s,   rise and fall time
Cp   = 20e-12;     % F,   switching node to enclosure
Rcm  = 25;         % ohm, 50 || 50 seen by the common mode
fmin = 150e3;  fmax = 30e6;          % band of the conducted emission limits

T  = 1/fs;
f1 = 1/(pi*D*T);             % first corner of the envelope
f2 = 1/(pi*tr);              % second corner, the rule f_max = 1/(pi t_r)
fprintf('corners of the envelope : f1 = %7.1f kHz , f2 = %6.3f MHz\n', f1/1e3, f2/1e6);
fprintf('pole of the common-mode loop 1/(2 pi Rcm Cp) = %5.1f MHz, far above the band\n', ...
       1/(2*pi*Rcm*Cp)/1e6);
fprintf('first harmonic inside the band : n = %d (%4.0f kHz)\n', ceil(fmin/fs), ceil(fmin/fs)*fs/1e3);

% ------------------------------------- harmonics of the trapezoidal source
n  = (1:floor(fmax/fs))';
f  = n*fs;
sc = @(x) abs(sin(x)./x);
cn = 2*A*D*sc(n*pi*D).*sc(n*pi*tr/T);        % peak amplitude
Vn = cn/sqrt(2);                             % rms, what a receiver reads
% ------------------------------------- the coupling path, in one factor
H  = Rcm*2*pi*f*Cp;                          % V_meas / V_n
Ip  = 2*pi*f*Cp.*Vn;                         % whole current of Cp
Vm  = 20*log10(Rcm*Ip/1e-6);                 % dBuV
% ------------------------------------- envelope of the same quantity
fe  = logspace(log10(fmin), log10(fmax), 400)';
env = 2*A*D*min(1, f1./fe).*min(1, f2./fe)/sqrt(2);
Ve  = 20*log10(Rcm*2*pi*fe*Cp.*env/1e-6);

% ------------------------------------- the limits, CISPR 32 class B
QP = @(x) (x<0.5).*(66 - 10*log10(x/0.15)/log10(0.5/0.15)) + ...
          (x>=0.5 & x<5)*56 + (x>=5)*60;     % x in MHz
AV = @(x) QP(x) - 10;

in = f >= fmin;
[mw, kw] = min(AV(f(in)/1e6) - Vm(in));
nn = n(in);  ff = f(in);  vv = Vm(in);
fprintf('\nworst harmonic : n = %d , f = %5.2f MHz\n', nn(kw), ff(kw)/1e6);
fprintf('   source      : V_n = %7.3f V rms = %6.2f dBuV\n', Vn(nn(kw)), 20*log10(Vn(nn(kw))/1e-6));
fprintf('   path        : 25*2*pi*f*Cp = %9.3e , that is %6.2f dB\n', ...
       H(nn(kw)), 20*log10(H(nn(kw))));
fprintf('   current of Cp, I_p  = %6.3f mA , measured voltage = %6.2f mV = %6.2f dBuV\n', ...
       Ip(nn(kw))*1e3, Rcm*Ip(nn(kw))*1e3, vv(kw));
fprintf('   limits : QP %4.1f , AV %4.1f dBuV -> margins %+6.2f and %+6.2f dB\n', ...
       QP(ff(kw)/1e6), AV(ff(kw)/1e6), QP(ff(kw)/1e6)-vv(kw), mw);
fprintf('   required attenuation with a design margin of 6 dB : %5.1f dB\n', -mw+6);

fprintf('\nsome harmonics:\n   n    f[MHz]   V_n[V]   I_p[mA]   V_meas[dBuV]   AV   margin\n');
for k = [2 3 5 10 30 50 150 299]
   fprintf('%4d %8.2f %8.3f %9.3f %10.2f %7.1f %8.2f\n', ...
          n(k), f(k)/1e6, Vn(k), Ip(k)*1e3, Vm(k), AV(f(k)/1e6), AV(f(k)/1e6)-Vm(k));
end

% ------------------------------------- what each intervention is worth
fprintf('\nthe plateau of the envelope between f1 and f2 is 25*2*pi*Cp*2*A*f_s/(pi*sqrt(2))\n');
pl = Rcm*2*pi*Cp*2*A*fs/(pi*sqrt(2));
fprintf('   = %7.2f mV = %6.2f dBuV , independent of D and of t_r\n', pl*1e3, 20*log10(pl/1e-6));
fprintf('acting on the source and on the path:\n');
fprintf('   C_p from 20 to 5 pF            : %+5.2f dB\n', 20*log10(5/20));
fprintf('   f_s from 100 to 50 kHz         : %+5.2f dB on the plateau\n', 20*log10(0.5));
fprintf('   t_r from 50 to 200 ns          : %+5.2f dB at 1 MHz, %+5.2f dB at 15 MHz\n', ...
       20*log10(min(1,(1/(pi*200e-9))/1e6)/min(1,f2/1e6)), ...
       20*log10(min(1,(1/(pi*200e-9))/15e6)/min(1,f2/15e6)));
fprintf('   the three together leave %5.1f dB to the filter\n', ...
       -mw+6 - 12.04 - 6.02);

% ------------------------------------- the figure of the result
figure
semilogx(f(in)/1e6, vv, 'k.', fe/1e6, Ve, 'k-', ...
         fe/1e6, QP(fe/1e6), 'k--', fe/1e6, AV(fe/1e6), 'k:')
xlabel('$f$ [MHz]', 'Interpreter', 'latex')
ylabel('$V$ [dB$\mu$V]', 'Interpreter', 'latex')
axis([0.15 30 40 100])
grid on
legend({'harmonics','envelope','QP limit','AV limit'}, 'Interpreter', 'latex')
set(gca, 'TickLabelInterpreter', 'latex')

fprintf('\npgfplots coordinates of the harmonics above 45 dBuV:\n');
for k = 1:length(nn)
   if vv(k) > 45
      fprintf('(%.3f,%.2f) ', ff(k)/1e6, vv(k));
   end
end
fprintf('\n\npgfplots coordinates of the envelope, on 46 points:\n');
fp = logspace(log10(fmin), log10(fmax), 46)';
ep = 2*A*D*min(1, f1./fp).*min(1, f2./fp)/sqrt(2);
Vp = 20*log10(Rcm*2*pi*fp*Cp.*ep/1e-6);
for k = 1:length(fp)
   fprintf('(%.3f,%.2f) ', fp(k)/1e6, Vp(k));
end
fprintf('\n');
