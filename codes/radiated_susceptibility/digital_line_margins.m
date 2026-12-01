% digital_line_margins.m
% Static and dynamic noise margins of a digital line and the amplitude of the
% incident field that is enough to consume them.
%
% The line is a single-ended LVTTL link, of length l, at a height h above the
% return plane; the disturbance is estimated as the electromotive force induced
% in the loop conductor-plane by a plane wave travelling along the line, shared
% between the two terminations.  The script prints the numbers quoted in the
% section "Digital line".
%
% Runs under Octave and Matlab.

clear;

c0 = 299792458;

% ----- static noise margins ----------------------------------------------
VOHmin = 2.4; VOLmax = 0.4; VIHmin = 2.0; VILmax = 0.8;   % LVTTL, JESD8-B
NMH = VOHmin - VIHmin;
NML = VILmax - VOLmax;
fprintf('LVTTL   NM_H = %.2f V   NM_L = %.2f V\n', NMH, NML);

VODmin = 0.247; Vth = 0.100;                              % LVDS, TIA/EIA-644
NMD = VODmin - Vth;
fprintf('LVDS    margin = %.0f mV\n', 1e3*NMD);

% ----- field needed to consume the static margin -------------------------
h = 30e-3; l = 1.0; E = 10; eps_u = 0.01;
fprintf('\nline: l = %.1f m, h = %.0f mm, V_rx = beta0*E*h*l/2\n', l, 1e3*h);
for f = [10e6 50e6 100e6 200e6]
  b = 2*pi*f/c0;
  Vrx = 0.5*b*E*h*l;
  fprintf('  f = %3.0f MHz : V_rx(10 V/m) = %6.3f V (%4.0f %% of NM_H), E for %.1f V = %6.1f V/m, l/lambda = %.2f\n', ...
          f/1e6, Vrx, 100*Vrx/NMH, NMH, NMH/(0.5*b*h*l), l*f/c0);
end
fcr = NMH/(E*0.5*(2*pi/c0)*h*l);
fprintf('  a %.0f V/m field consumes the whole %.1f V margin at %.0f MHz\n', E, NMH, fcr/1e6);

b = 2*pi*100e6/c0;
fprintf('\n  same route, LVDS pair with %.0f %% unbalance: E for %.0f mV at 100 MHz = %.0f V/m\n', ...
        100*eps_u, 1e3*NMD, NMD/(eps_u*0.5*b*h*l));
fprintf('  improvement over single-ended LVTTL = %.0f (%.0f dB)\n', ...
        (NMD/eps_u)/NMH, 20*log10((NMD/eps_u)/NMH));

% ----- dynamic noise margin ----------------------------------------------
tr = 2e-9; tau = tr/2.2;
fprintf('\nreceiver rise time t_r = %.0f ns -> tau = %.2f ns, knee frequency %.0f MHz\n', ...
        1e9*tr, 1e9*tau, 0.35/tr/1e6);
for td = [0.2e-9 0.5e-9 1e-9 2e-9 5e-9]
  g = 1 - exp(-td/tau);
  fprintf('  disturbance lasting %4.1f ns : seen as %.2f of its amplitude -> dynamic margin %.2f V (%.1f x static)\n', ...
          1e9*td, g, NMH/g, 1/g);
end

% ----- error probability --------------------------------------------------
Rb = 50e6;
fprintf('\nbit rate %.0f Mbit/s, T = %.0f ns\n', Rb/1e6, 1e9/Rb);
for Pe = [1e-9 1e-12 1e-15]
  x = sqrt(2)*erfcinv(2*Pe);
  fprintf('  BER = %5.0e : NM/sigma = %.2f -> sigma = %.0f mV, one error every %.3g s\n', ...
          Pe, x, 1e3*NMH/x, 1/(Pe*Rb));
end
