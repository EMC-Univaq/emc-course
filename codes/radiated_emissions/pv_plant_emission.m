% pv_plant_emission.m
%
% Radiated emission of a small photovoltaic plant below 30 MHz (chapter on
% radiated emissions, Exercise "the radiated emission of a photovoltaic
% plant").
%
% A transformerless inverter applies to its dc terminals a common-mode
% voltage that switches between two levels V_dc/2 apart at f_sw. The voltage
% drives a common-mode current along the two dc cables, through the
% capacitance C_pv between the cells and the earthed frames of the modules,
% and back along the protective conductor. The dc cables and the protective
% conductor form a rectangular loop a x b, of inductance (Grover)
%   L = mu0/pi [ -2(a+b) + 2 d - b ln((b+d)/a) - a ln((a+d)/b)
%                + b ln(2b/r) + a ln(2a/r) ],   d = sqrt(a^2+b^2).
% For the odd harmonics near 150 kHz, 530 kHz, 1 MHz and 1.6 MHz the script
% computes the amplitude of the line, from the spectrum of the trapezoid,
% the common-mode current, the magnetic moment m = I a b and the magnetic
% field at 10 m in the plane of the loop, both with the complete field of the
% elementary magnetic dipole and with the quasi-static Biot-Savart law
% applied to the four sides of the rectangle. It then repeats the current
% and the field with the dc cables laid against the protective conductor,
% with a common-mode choke (with the capacitance of its winding), and with
% both.
%
% It prints the values of the tables of the exercise.
%
% Runs under Octave and Matlab.

clear; close all;

mu0 = 4*pi*1e-7;  c0 = 299792458;  eta0 = 376.73;

% ---- data ----------------------------------------------------------------
Vdc = 400;  fsw = 16e3;  tr = 50e-9;       % inverter
Acm = Vdc/2;                                % step of the common-mode voltage
Cpv = 0.6e-6;                               % cells to frames, whole array
Rl  = 10;                                   % resistance of the loop at these frequencies
a = 6;  b = 1;  rw = 3e-3;                  % loop: length, width, radius of the conductors
b2 = 0.02;                                  % width with the cables laid together
Lch = 2e-3;  Cw = 20e-12;                   % common-mode choke and capacitance of its winding
ro  = 10;                                   % distance of the observer from the center of the loop
nh  = [9 33 63 101];                        % odd harmonics near 150 kHz, 530 kHz, 1 MHz, 1.6 MHz

Lg = @(a, b) mu0/pi*(-2*(a+b) + 2*hypot(a,b) - b*log((b+hypot(a,b))/a) ...
             - a*log((a+hypot(a,b))/b) + b*log(2*b/rw) + a*log(2*a/rw));
L1 = Lg(a, b);  L2 = Lg(a, b2);
fprintf('loop %g x %g m: L = %.2f uH; laid together, %g x %g m: L = %.2f uH\n', ...
        a, b, L1*1e6, a, b2, L2*1e6);
fprintf('series resonance with C_pv: %.1f kHz and %.1f kHz\n', ...
        1/(2*pi*sqrt(L1*Cpv))/1e3, 1/(2*pi*sqrt(L2*Cpv))/1e3);
fprintf('self-resonance of the choke: %.0f kHz\n\n', 1/(2*pi*sqrt(Lch*Cw))/1e3);

fprintf('%6s %8s %8s %8s %10s %9s %9s %9s %8s\n', 'n', 'f [kHz]', 'V_n [V]', '|Z| [ohm]', ...
        'I [mA]', 'm [Am^2]', 'H [uA/m]', 'H_BS', 'E_eq');
H0 = zeros(size(nh));
for k = 1:numel(nh)
    n = nh(k);  f = n*fsw;  w = 2*pi*f;  be = w/c0;
    Vn = 2*Acm*0.5*abs(sin(n*pi*0.5)/(n*pi*0.5))*abs(sin(pi*f*tr)/(pi*f*tr));
    Z  = Rl + 1i*w*L1 + 1/(1i*w*Cpv);
    I  = Vn/abs(Z);  m = I*a*b;
    H  = m/(4*pi)*be^3*abs(1i/(be*ro) + 1/(be*ro)^2 - 1i/(be*ro)^3);
    % quasi-static Biot-Savart, observer in the plane of the loop
    P  = [-a/2 -b/2; a/2 -b/2; a/2 b/2; -a/2 b/2; -a/2 -b/2];  ob = [ro 0];  Hb = 0;
    for s = 1:4
        p1 = P(s,:);  p2 = P(s+1,:);  dl = p2 - p1;  ls = norm(dl);  u = dl/ls;
        v  = ob - p1;  t = dot(v, u);  pp = v - t*u;  dd = norm(pp);
        Hs = I/(4*pi*dd)*((ls-t)/hypot(ls-t,dd) + t/hypot(t,dd));
        Hb = Hb - sign(u(1)*pp(2) - u(2)*pp(1))*Hs;
    end
    H0(k) = H;
    fprintf('%6d %8.0f %8.2f %8.1f %10.2f %9.3g %9.2f %9.2f %8.1f\n', n, f/1e3, Vn, abs(Z), ...
            I*1e3, m, H*1e6, abs(Hb)*1e6, 20*log10(eta0*H*1e6));
end
fprintf('    (E_eq = eta0*H in dBuV/m; H at %g m, beta*r from %.3f to %.3f)\n\n', ro, ...
        2*pi*nh(1)*fsw/c0*ro, 2*pi*nh(end)*fsw/c0*ro);

% ---- remedies ------------------------------------------------------------------
fprintf('remedies: H at 10 m [uA/m] and change [dB]\n');
fprintf('%6s %10s %16s %16s %16s\n', 'f', 'as built', 'cables together', 'choke', 'both');
for k = 1:numel(nh)
    n = nh(k);  f = n*fsw;  w = 2*pi*f;  be = w/c0;
    Vn = 2*Acm*0.5*abs(sin(n*pi*0.5)/(n*pi*0.5))*abs(sin(pi*f*tr)/(pi*f*tr));
    Zc = 1i*w*Lch/(1 - w^2*Lch*Cw);
    g  = be^3/(4*pi)*abs(1i/(be*ro) + 1/(be*ro)^2 - 1i/(be*ro)^3);
    Hv = zeros(1,4);  cfg = [a b 0; a b2 0; a b 1; a b2 1];
    for c = 1:4
        Lc = Lg(cfg(c,1), cfg(c,2));
        Z  = Rl + 1i*w*Lc + 1/(1i*w*Cpv) + cfg(c,3)*Zc;
        Hv(c) = Vn/abs(Z)*cfg(c,1)*cfg(c,2)*g;
    end
    fprintf('%6.0f %10.2f %9.3f (%5.1f) %9.3f (%5.1f) %9.4f (%5.1f)\n', f/1e3, Hv(1)*1e6, ...
            Hv(2)*1e6, 20*log10(Hv(2)/Hv(1)), Hv(3)*1e6, 20*log10(Hv(3)/Hv(1)), ...
            Hv(4)*1e6, 20*log10(Hv(4)/Hv(1)));
end
