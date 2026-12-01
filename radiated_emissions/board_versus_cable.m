% board_versus_cable.m
% What radiates, the printed board or the cable?
%
% A 50 MHz clock drives a trapezoidal current of 20 mA peak, 50 % duty cycle
% and 1 ns rise time along a trace 80 mm long whose return runs 1 mm away, so
% that the differential-mode loop area is A = d*ell_b = 80 mm^2.  The last
% 15 mm of the return trace are shared with the point at which the reference
% conductor of a 1 m cable is bonded to the board: the clock current flowing in
% that shared stretch develops a voltage
%
%   V_CM = j*omega*(Lp - M)*I
%
% where Lp is the partial self inductance of the shared strip and M its partial
% mutual inductance with the signal trace running 1 mm away; that voltage drives
% the cable in common mode through its common-mode impedance Z_CM, so that
% I_C = V_CM/Z_CM is the TOTAL current of the cable.
%
% The two radiated fields at r = 3 m are then, from the sections on
% differential- and common-mode radiation,
%
%   E_dM = 120*pi^2*A*I_D/(r*lambda^2)      (board, magnetic dipole)
%   E_cM =  60*pi*ell_c*I_C/(r*lambda)      (cable, one conductor carrying I_C)
%
% All levels are r.m.s. values, the amplitudes of the harmonics divided by
% sqrt(2): the limit is written for the reading of a receiver, which indicates
% the r.m.s. value of a sinusoid.
%
% The script prints the numbers quoted in the exercise and draws the spectrum of
% the two emissions against the class B limit at 3 m (CISPR 32: 40 and 47 dBuV/m).
%
% Written for MATLAB; it also runs under GNU Octave. The figure uses the LaTeX
% interpreter.

clear; close all;

c0   = 299792458;            % speed of light [m/s]
mu0  = 4*pi*1e-7;            % permeability of vacuum [H/m]

% ---------------- data of the apparatus
f0   = 50e6;                 % clock frequency [Hz]
Ipk  = 20e-3;                % peak of the trapezoidal current [A]
D    = 0.5;                  % duty cycle
tr   = 1e-9;                 % rise time [s]
ell_b= 80e-3;                % length of the clock trace [m]
d    = 1e-3;                 % distance between trace and its return [m]
Aloop= d*ell_b;              % differential-mode loop area [m^2]
ls   = 15e-3;                % shared stretch of the return trace [m]
ws   = 0.5e-3;               % width of the return trace [m]
ell_c= 1.0;                  % length of the cable [m]
Zcm  = 150;                  % assumed common-mode impedance of the cable [ohm]
r    = 3.0;                  % measuring distance [m]

fprintf('loop area A = d*ell_b = %.0f mm^2\n', Aloop*1e6);
fprintf('corners of the current spectrum: 1/(pi*tau) = %.1f MHz, 1/(pi*tr) = %.0f MHz\n', ...
        1/(pi*D/f0)/1e6, 1/(pi*tr)/1e6);

% ---------------- shared inductance of the return trace
% partial self inductance of a flat strip and partial mutual inductance of two
% parallel filaments, both for a conductor short compared with the wavelength
Lp = mu0*ls/(2*pi)*(log(2*ls/ws) + 0.5 + 0.2235*ws/ls);
M  = mu0*ls/(2*pi)*(log(2*ls/d)  - 1   + d/ls);
dL = Lp - M;
fprintf('\nshared stretch ls = %.0f mm, w = %.1f mm, spacing d = %.1f mm:\n', ...
        ls*1e3, ws*1e3, d*1e3);
fprintf('   Lp = %.2f nH,  M = %.2f nH,  Lp-M = %.2f nH\n', Lp*1e9, M*1e9, dL*1e9);

% ---------------- harmonics of the clock current
n    = 1:2:19;                              % 50 % duty: only odd harmonics
f    = n*f0;
lam  = c0./f;
sinc1= sin(pi*n*D)./(pi*n*D);
sinc2= sin(pi*n*f0*tr)./(pi*n*f0*tr);
In   = 2*Ipk*D*abs(sinc1.*sinc2);           % amplitude of the n-th harmonic [A]
Irms = In/sqrt(2);                          % its r.m.s. value [A]

% ---------------- the two emissions (r.m.s.)
EdM  = 120*pi^2*Aloop*Irms./(r*lam.^2);     % board, differential mode [V/m]
Vcm  = 2*pi*f*dL.*Irms;                     % common-mode driving voltage [V]
Icm  = Vcm/Zcm;                             % total common-mode current of the cable [A]
EcM  = 60*pi*ell_c*Icm./(r*lam);            % cable, common mode [V/m]

dBuV = @(x) 20*log10(x/1e-6);
Elim = 40*(f <= 230e6) + 47*(f > 230e6);    % CISPR 32 class B at 3 m, quasi-peak

fprintf('\n  n   f[MHz]  amplitude[mA]  I_n[mA]  V_CM[mV]  I_CM[uA]  I_CM/I_n[%%]  E_dM        E_cM       limit\n');
for k = 1:length(n)
  fprintf('%3d  %6.0f  %10.3f  %8.3f  %8.2f  %8.1f  %8.2f  %7.1f dB  %7.1f dB  %5.0f\n', ...
    n(k), f(k)/1e6, In(k)*1e3, Irms(k)*1e3, Vcm(k)*1e3, Icm(k)*1e6, 100*Icm(k)/Irms(k), ...
    dBuV(EdM(k)), dBuV(EcM(k)), Elim(k));
end

fprintf('\nmargins (negative = below the limit):\n');
for k = 1:5
  fprintf('   %4.0f MHz: board %+6.1f dB, cable %+6.1f dB, difference %5.1f dB\n', ...
    f(k)/1e6, dBuV(EdM(k))-Elim(k), dBuV(EcM(k))-Elim(k), dBuV(EcM(k))-dBuV(EdM(k)));
end
[wb, kb] = max(dBuV(EdM)-Elim);
[wc, kc] = max(dBuV(EcM)-Elim);
fprintf('worst board harmonic: %4.0f MHz, %+.1f dB\n', f(kb)/1e6, wb);
fprintf('worst cable harmonic: %4.0f MHz, %+.1f dB\n', f(kc)/1e6, wc);
fprintf('ratio of the two fields: ell_c*c0*(Lp-M)/(A*Zcm) = %.0f = %.1f dB\n', ...
        ell_c*c0*dL/(Aloop*Zcm), 20*log10(ell_c*c0*dL/(Aloop*Zcm)));

% ---------------- total current allowed by the limit, from the common-mode section
Iall = 1e-6*10.^(Elim/20)*r*c0./(60*pi*ell_c*f);
fprintf('\nallowed total common-mode current: %.2f uA at %.0f MHz, %.2f uA at %.0f MHz\n', ...
        Iall(1)*1e6, f(1)/1e6, Iall(2)*1e6, f(2)/1e6);
fprintf('the cable carries %.1f and %.1f times as much\n', Icm(1)/Iall(1), Icm(2)/Iall(2));

% ---------------- what a solid return plane would be worth
dLp = 0.5e-9;
fprintf('\nwith a shared inductance of %.1f nH instead of %.2f nH the cable emission\n', ...
        dLp*1e9, dL*1e9);
fprintf('   drops by %.1f dB, to %.1f dBuV/m at 50 MHz (%+.1f dB from the limit)\n', ...
        20*log10(dL/dLp), dBuV(EcM(1)*dLp/dL), dBuV(EcM(1)*dLp/dL)-Elim(1));
fprintf('   and to %.1f dBuV/m at 150 MHz (%+.1f dB from the limit)\n', ...
        dBuV(EcM(2)*dLp/dL), dBuV(EcM(2)*dLp/dL)-Elim(2));

% ---------------- validity of the electrically short assumption
fprintf('\nell_c/lambda = %.2f at %.0f MHz; ell_b/lambda = %.2f at %.0f MHz\n', ...
        ell_c/lam(1), f(1)/1e6, ell_b/lam(end), f(end)/1e6);

% ---------------- figure
figure;
semilogx(f/1e6, dBuV(EcM), 'ko-', f/1e6, dBuV(EdM), 'ks--', ...
         [30 230 230 1000], [40 40 47 47], 'k:', 'LineWidth', 1.2);
grid on;
xlabel('$f$ [MHz]', 'Interpreter', 'latex');
ylabel('$E$ [dB$\mu$V/m] at $3$ m', 'Interpreter', 'latex');
legend({'cable, common mode', 'board, differential mode', 'CISPR class B'}, ...
       'Interpreter', 'latex', 'Location', 'northwest');
set(gca, 'TickLabelInterpreter', 'latex');

% ---------------- coordinates for the pgfplots figure of the text
fprintf('\ncable harmonics:\n'); fprintf('(%.4g,%.4g) ', [f/1e6; dBuV(EcM)]); fprintf('\n');
fprintf('\nboard harmonics:\n'); fprintf('(%.4g,%.4g) ', [f/1e6; dBuV(EdM)]); fprintf('\n');
