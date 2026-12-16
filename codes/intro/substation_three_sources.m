% substation_three_sources.m
%
% Three disturbance sources in an MV/LV substation (chapter "Introduction to
% Electromagnetic Compatibility", Example "three sources in an MV/LV
% substation"):
%   (1) energization of a power-factor correction bank on the LV busbar,
%       alone and back-to-back with a step already energized;
%   (2) the surge that an indirect lightning flash brings in on the LV line,
%       as a 1.2/50 us double exponential;
%   (3) one switching edge of an inverter connected to the same busbar.
% For each source the script computes amplitude, front and the amplitude
% spectral density, and prints the densities at 150 kHz, 1 MHz, 10 MHz and
% 30 MHz in dB(uV/MHz). It writes the pgfplots coordinates of the three
% densities to substation_three_sources.pgf.
%
% The capacitor is energized at the peak of the phase voltage, with no
% residual charge; the network is a source behind the short-circuit
% reactance of the MV network and the impedance of the transformer, both
% referred to the LV side, in the single-phase equivalent (star) circuit.
% The inverter edge is a ramp of amplitude Vdc and duration tr: its density
% is bounded by (Vdc/(2 pi f)) min(1, 1/(pi f tr)).
%
% Requires: nothing beyond base Matlab/Octave.
% Runs under Octave and Matlab.

clear; close all;

% ---------------- data
Un   = 400;          % LV line voltage [V]
Skmv = 500e6;        % short-circuit power of the MV network [VA]
Sn   = 630e3;        % transformer rating [VA]
uk   = 0.06;         % short-circuit voltage [p.u.]
Pk   = 6.5e3;        % load losses of the transformer [W]
Qc   = 300e3;        % capacitor bank [var]
Lbb  = 5e-6;         % inductance between two steps (back-to-back) [H]
Vli  = 6e3;          % surge at the origin of the LV installation [V]
al   = 1.47e4;  be = 2.47e6;   % 1.2/50 us double exponential [1/s]
Vdc  = 560;          % dc link of the inverter [V]
tr   = 100e-9;       % edge of the inverter [s]
f0   = 50; w0 = 2*pi*f0;

% ---------------- (1) capacitor bank
Vpk  = Un*sqrt(2)/sqrt(3);                  % peak phase voltage [V]
Xnet = Un^2/Skmv;  Lnet = Xnet/w0;          % MV network, LV side
Zt   = uk*Un^2/Sn; Rt = Pk/Sn*Un^2/Sn;      % transformer, LV side
Xt   = sqrt(Zt^2 - Rt^2);  Lt = Xt/w0;
L    = Lnet + Lt;  R = Rt;
C    = Qc/(w0*Un^2);                        % star-equivalent capacitance
Sk   = Un^2/hypot(R, w0*L);                 % short-circuit power at the LV busbar
fr   = 1/(2*pi*sqrt(L*C));  wr = 2*pi*fr;
sg   = R/(2*L);  wd = sqrt(wr^2 - sg^2);
tp   = atan(wd/sg)/wd;                      % instant of the current peak
Ipk  = Vpk/(wd*L)*exp(-sg*tp)*sin(wd*tp);  % peak of (Vpk/(wd L)) e^{-sg t} sin(wd t)
Ipk0 = Vpk*sqrt(C/L);                       % lossless value
In   = Qc/(sqrt(3)*Un)*sqrt(2);             % rated peak current of the bank
VCm  = Vpk*(1 + exp(-sg*pi/wd));            % first maximum of the capacitor voltage
Qf   = wr*L/R;
% back-to-back: two steps of Qc/2, the second switched with the first in service
C1   = C/2;  Ceq = C1*C1/(C1 + C1);
fbb  = 1/(2*pi*sqrt(Lbb*Ceq));
Ibb  = Vpk*sqrt(Ceq/Lbb);
tbb  = 1/(4*fbb);

fprintf('--- (1) capacitor bank\n');
fprintf('Lnet = %.2f uH, Lt = %.2f uH, Rt = %.3f mOhm, L = %.2f uH\n', ...
        Lnet*1e6, Lt*1e6, Rt*1e3, L*1e6);
fprintf('Sk at LV busbar = %.2f MVA, C = %.0f uF (star)\n', Sk/1e6, C*1e6);
fprintf('fr = %.1f Hz (fr/f0 = %.2f, sqrt(Sk/Qc) = %.2f), Q = %.1f\n', ...
        fr, fr/f0, sqrt(Sk/Qc), Qf);
fprintf('Ipk = %.0f A (lossless %.0f A), rated peak %.0f A, ratio %.2f\n', ...
        Ipk, Ipk0, In, Ipk/In);
fprintf('time to current peak = %.3f ms, capacitor voltage max = %.0f V (%.2f Vpk)\n', ...
        tp*1e3, VCm, VCm/Vpk);
fprintf('back-to-back: Ceq = %.0f uF, fbb = %.0f Hz, Ibb = %.0f A (%.1f times rated peak), t = %.0f us\n', ...
        Ceq*1e6, fbb, Ibb, Ibb/In, tbb*1e6);

% ---------------- (2) lightning surge, 1.2/50 us
tpk = log(be/al)/(be - al);
kM  = exp(-al*tpk) - exp(-be*tpk);
V0  = Vli/kM;
dvm = V0*(be - al);                          % maximum steepness, at t = 0
fprintf('--- (2) lightning surge\n');
fprintf('V0 = %.0f V, peak %.0f V at %.2f us, max dv/dt = %.1f kV/us\n', ...
        V0, Vli, tpk*1e6, dvm/1e9);
fprintf('corners: %.2f kHz, %.0f kHz\n', al/(2*pi)/1e3, be/(2*pi)/1e3);

% ---------------- (3) inverter edge
fprintf('--- (3) inverter edge\n');
fprintf('Vdc = %.0f V, tr = %.0f ns, dv/dt = %.1f kV/us, corner 1/(pi tr) = %.2f MHz\n', ...
        Vdc, tr*1e9, Vdc/tr/1e9, 1/(pi*tr)/1e6);

% ---------------- densities
Dc = @(f) Vpk*abs(1j*2*pi*f + 2*sg)./abs((1j*2*pi*f).^2 + 2*sg*1j*2*pi*f + wr^2);
Dl = @(f) V0*(be - al)./abs((al + 1j*2*pi*f).*(be + 1j*2*pi*f));
Di = @(f) Vdc./(2*pi*f).*min(1, 1./(pi*f*tr));
dB = @(x) 20*log10(x*1e12);                  % V/Hz -> dB(uV/MHz)
fprintf('--- densities [dB(uV/MHz)]\n');
fprintf('%10s %10s %10s %10s\n', 'f [MHz]', 'capacitor', 'lightning', 'inverter');
fs = [0.15 1 10 30]*1e6;
for f = fs
    fprintf('%10.2f %10.1f %10.1f %10.1f\n', f/1e6, dB(Dc(f)), dB(Dl(f)), dB(Di(f)));
end
fprintf('capacitor density at fr: %.1f dB(uV/MHz)\n', dB(Dc(fr)));
fprintf('low-frequency density of the surge: %.1f dB(uV/MHz) (area %.3f Vs)\n', ...
        dB(Dl(1)), V0*(1/al - 1/be));

% ---------------- pgfplots coordinates, 10 Hz to 100 MHz
ff  = logspace(1, 8, 211);
fid = fopen('substation_three_sources.pgf', 'w');
nm  = {'capacitor', 'lightning', 'inverter'};  D = {Dc, Dl, Di};
for k = 1:3
    fprintf(fid, '%% %s\n\\addplot coordinates {', nm{k});
    fprintf(fid, '(%.4g,%.1f) ', [ff; dB(D{k}(ff))]);
    fprintf(fid, '};\n');
end
fclose(fid);
fprintf('\npgfplots coordinates written to substation_three_sources.pgf\n');
