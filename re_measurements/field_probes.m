% field_probes.m
% Magnetic and electric field probes: the numbers of the two sections on probes.
%
% 1. Loop probe.  A single-turn loop of radius a made of a conductor of radius b
%    has the inductance L = mu0*a*(log(8a/b) - 2).  In a field H normal to its
%    plane the open-circuit voltage is j*w*mu0*S*H, and on the load R of the
%    receiver
%
%        V/H = j*w*mu0*S * R/(R + j*w*L).
%
%    Below fc = R/(2*pi*L) the probe differentiates (V grows as f); above it
%    the voltage no longer depends on the frequency, V/H = mu0*S*R/L.  The
%    script prints inductance, corner frequency and probe factor H/V for three
%    loops, with the frequency at which the circumference is a tenth of the
%    wavelength, and the table of the figure of the chapter.
% 2. Non-uniform field.  The loop reads the mean of the normal component over
%    its area.  For a straight wire lying in the plane of the loop, at the
%    distance d from its centre, the flux is mu0*I*(d - sqrt(d^2 - a^2)): the
%    ratio between the mean and the value at the centre depends on a/d only.
% 3. A 1 cm loop held against a cable: mutual inductance, transfer impedance,
%    reading that corresponds to the common-mode current at the class B limit.
% 4. A coil at 50 Hz: sensitivity, and weight given to the harmonics when the
%    induced voltage is not integrated.
% 5. Short-dipole electric probe: capacitance, divider with the load, corner.
% 6. Free-body and ground-reference meters at 50 Hz: induced current.
% 7. Helmholtz coils: field at the centre and uniformity.
%
% Runs under Octave and Matlab.

clear; close all;

mu0  = 4e-7*pi;
c0   = 299792458;
eps0 = 1/(mu0*c0^2);

% ---------------- 1. loop probes
R = 50;                       % load: the receiver [ohm]
b = 1.1e-3;                   % radius of the conductor (2.2 mm semi-rigid cable) [m]
D = [60 30 10]*1e-3;          % diameters of the loops [m]
fprintf('loop probes, conductor radius %.1f mm, load %g ohm\n', b*1e3, R);
for k = 1:numel(D)
  a = D(k)/2; S = pi*a^2;
  L = mu0*a*(log(8*a/b) - 2);
  fc = R/(2*pi*L);
  F  = @(f) 20*log10(abs((R + 1i*2*pi*f*L)./(1i*2*pi*f*mu0*S*R)));
  fprintf(' D = %2.0f mm: S = %.3e m^2, L = %5.1f nH, fc = %3.0f MHz, circumference = lambda/10 at %3.0f MHz\n', ...
          D(k)*1e3, S, L*1e9, fc/1e6, c0/(10*2*pi*a)/1e6);
  fprintf('            H/V = %.1f dB(S/m) at 1 MHz, %.1f at 10 MHz, %.1f at 100 MHz; %.1f on the plateau\n', ...
          F(1e6), F(1e7), F(1e8), 20*log10(L/(mu0*S*R)));
end

% ---------------- 2. non-uniform field
fprintf('\nmean over the loop / value at the centre, wire in the plane of the loop\n');
for u = [0.2 0.3 0.5 0.7 0.8 0.9]
  q = 2*(1 - sqrt(1 - u^2))/u^2;
  fprintf(' a/d = %.1f: %.3f (%.2f dB)\n', u, q, 20*log10(q));
end

% ---------------- 3. the 1 cm loop against a cable
a  = 5e-3; L = mu0*a*(log(8*a/b) - 2);
rc = 3e-3;                    % radius of the cable [m]
f  = 100e6; w = 2*pi*f;
fprintf('\n1 cm loop against a cable of %.0f mm diameter\n', 2*rc*1e3);
for gap = [0 2e-3]
  d  = a + b + rc + gap;                   % wire axis to centre of the loop
  M  = mu0*(d - sqrt(d^2 - a^2));
  Zt = abs(1i*w*M*R/(R + 1i*w*L));
  fprintf(' d = %4.1f mm: M = %.3f nH, Zt(100 MHz) = %.3f ohm (%.1f dBohm); with the field at the centre M = %.3f nH\n', ...
          d*1e3, M*1e9, Zt, 20*log10(Zt), mu0*a^2/(2*d)*1e9);
  if gap == 0, Zt0 = Zt; end
end
E  = 10^(40/20)*1e-6;                      % class B limit of CISPR 32 at 3 m [V/m]
I  = 3*c0/(60*pi*1*f)*E;                   % total current of a cable 1 m long, observer at 3 m
fprintf(' current at the limit: %.2f uA (%.1f dBuA); reading %.2f uV (%.1f dBuV)\n', ...
        I*1e6, 20*log10(I*1e6), Zt0*I*1e6, 20*log10(Zt0*I*1e6));
fprintf(' it stands %.1f dB above a noise floor of 8 dBuV, which adds %.1f dB to the reading\n', ...
        20*log10(Zt0*I*1e6) - 8, 10*log10(1 + 10^(-(20*log10(Zt0*I*1e6) - 8)/10)));
fprintf(' noise floor: 8 dBuV in 120 kHz becomes %.1f dBuV in 10 kHz\n', 8 - 10*log10(120/10));

% ---------------- 4. coil at 50 Hz
N = 1000; S = 100e-4;
fprintf('\ncoil of %d turns and %g cm^2 at 50 Hz: %.2f mV per uT\n', N, S*1e4, 2*pi*50*N*S*1e-6*1e3);
for hk = [5 0.10; 5 0.30]'
  k = hk(1); h = hk(2);
  fprintf(' harmonic %d at %2.0f %%: r.m.s. of B %.3f, of the induced voltage %.3f (error %+.0f %%)\n', ...
          k, 100*h, sqrt(1 + h^2), sqrt(1 + (k*h)^2), 100*(sqrt(1 + (k*h)^2)/sqrt(1 + h^2) - 1));
end

% ---------------- 5. short-dipole probe
h  = 20e-3;                   % half-length [m]
bd = 0.25e-3;                 % radius [m]
CL = 0.5e-12;                 % detector and strays [F]
RL = 10e6;                    % resistive leads [ohm]
Ca = pi*eps0*h/(log(h/bd) - 1);
fprintf('\nshort dipole 2h = %.0f mm: Ca = %.3f pF, divider %.3f (%.1f dB), %.1f mV for 10 V/m\n', ...
        2*h*1e3, Ca*1e12, Ca/(Ca + CL), 20*log10(Ca/(Ca + CL)), 10*h*Ca/(Ca + CL)*1e3);
fprintf(' lower corner %.0f kHz with %g Mohm; 2h = lambda/10 at %.0f MHz\n', ...
        1/(2*pi*RL*(Ca + CL))/1e3, RL/1e6, c0/(10*2*h)/1e6);

% ---------------- 6. meters for the 50 Hz electric field
r = 0.05;                     % radius of the sphere [m]
for E = [1e3 5e3]
  Q = 3*pi*eps0*r^2*E;
  fprintf('\nsphere of %.0f cm in %g kV/m: Q = %.3g C on each half, I = %.1f nA', r*100, E/1e3, Q, 2*pi*50*Q*1e9);
end
fprintf('\nplate of 0.1 m^2 on the ground, 1 kV/m: I = %.0f nA\n', 2*pi*50*eps0*1e3*0.1*1e9);

% ---------------- 7. Helmholtz coils
Rh = 0.5; Nh = 50;            % radius = spacing [m], turns of each coil
B0 = 0.8^1.5*mu0*Nh/Rh;
fprintf('\nHelmholtz coils, R = %.1f m, %d turns each: %.2f uT/A at the centre\n', Rh, Nh, B0*1e6);
phi = linspace(0, 2*pi, 2001);            % Biot-Savart law, integrated along the turn
bz  = @(z, rho) mu0*Rh/(4*pi)*trapz(phi, (Rh - rho*cos(phi))./ ...
                (Rh^2 + rho^2 + z^2 - 2*Rh*rho*cos(phi)).^1.5);
for fr = [0.1 0.2 0.3 0.4 0.5]
  fprintf(' at %.1f R from the centre: %.4f on the axis, %.4f in the mid-plane\n', fr, ...
          (bz(fr*Rh - Rh/2, 0) + bz(fr*Rh + Rh/2, 0))*Nh/B0, 2*bz(Rh/2, fr*Rh)*Nh/B0);
end

% ---------------- table of the figure: probe factor of the three loops
fprintf('\n%% f [Hz]   H/V [dB(S/m)] for D = 60, 30, 10 mm (up to circumference = lambda/10)\n');
f = logspace(5, 9, 41);
for k = 1:numel(f)
  fprintf('%.4g', f(k));
  for j = 1:numel(D)
    a = D(j)/2; S = pi*a^2; L = mu0*a*(log(8*a/b) - 2);
    if f(k) <= c0/(10*2*pi*a)*1.0001
      fprintf('  %7.2f', 20*log10(abs((R + 1i*2*pi*f(k)*L)/(1i*2*pi*f(k)*mu0*S*R))));
    else
      fprintf('      nan');
    end
  end
  fprintf('\n');
end
