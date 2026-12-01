% cable_surge_fdtd.m
% A 1.2/50 us surge on the three-phase cable of the chapter on
% multiconductor transmission lines (exercise on the FDTD method).
%
% The cable is the one of three_phase_cable.m, 500 m long. A surge of
% 1 kV peak, with the double-exponential waveform of IEC 61000-4-5,
% is applied between phase 1 and the screen at z = 0 through 5 ohm;
% the other two phases are closed on 5 ohm at that end. At the far end
% the three phases are either on 30 ohm each or open. R is the 50 Hz
% matrix of the cable; G is neglected. The FDTD result is checked
% against the frequency-domain solution of the same line (chain
% parameters with EXPM and inverse FFT).
%
% Requires: mtl_fdtd.m
%
% Written for MATLAB; it also runs under GNU Octave.

clear; close all;

% ---------------- cable (as in three_phase_cable.m)
mu0 = 4*pi*1e-7;  eps0 = 8.854187817e-12;
rc = 9.8e-3;  d = 22.0e-3;  Rs = 41.0e-3;  epsr = 2.3;
epsd = epsr*eps0;  v = 1/sqrt(mu0*epsd);  len = 500;
kP  = 1/(2*pi*epsd);
Pii = kP*log((Rs^2 - d^2)/(Rs*rc));
Pij = kP*log(sqrt(d^4 + Rs^4 + Rs^2*d^2)/(sqrt(3)*Rs*d));
P = Pii*eye(3) + Pij*(ones(3) - eye(3));
C = inv(P);  L = mu0*epsd*P;
rac = 60.08e-6;  r0 = 53.62e-6;          % 50 Hz values [ohm/m]
R = rac*eye(3) + r0*ones(3);  G = zeros(3);
Zc0 = v*mu0*epsd*(Pii + 2*Pij);  Zc1 = v*mu0*epsd*(Pii - Pij);

% ---------------- surge 1.2/50 us
V0p = 1e3;  tau1 = 68.22e-6;  tau2 = 0.4049e-6;  ks = 1.037;
vs  = @(t) ks*V0p*(exp(-t/tau1) - exp(-t/tau2)).*(t >= 0);
vS  = @(t) [vs(t); 0; 0];
vL  = @(t) zeros(3, 1);

% ---------------- FDTD, magic time step
Nz = 500;  dz = len/Nz;  dt = dz/v;  T = 40e-6;  Nt = round(T/dt);
RS = 5*eye(3);
fprintf('v = %.4e m/s, transit time %.3f us\n', v, len/v*1e6);
fprintf('Zc0 = %.1f ohm, Zc1 = %.1f ohm\n', Zc0, Zc1);
fprintf('dz = %.2f m, dt = %.3f ns, %d steps\n', dz, dt*1e9, Nt);
for cs = 1:2
  if cs == 1, RL = 30*eye(3); nm = '30 ohm'; else, RL = 1e9*eye(3); nm = 'open'; end
  [t, V0, VL] = mtl_fdtd(L, C, R, G, len, Nz, dt, Nt, RS, RL, vS, vL);
  [m1, i1] = max(VL(1,:));  [m2, i2] = max(abs(VL(2,:)));
  fprintf('%s: phase 1 peak %.1f V at %.2f us; phase 2 peak %+.1f V at %.2f us\n', ...
          nm, m1, t(i1)*1e6, VL(2,i2), t(i2)*1e6);
  fprintf('   sending end, phase 1: peak %.1f V\n', max(V0(1,:)));
  if cs == 1, t1 = t; VLa = VL; else, VLb = VL; end
end

% ---------------- check in the frequency domain
fs = 50e6;  Tw = 2e-3;  N = round(Tw*fs);  tt = (0:N-1)/fs;
Vs = fft(vs(tt));  nf = N/2 + 1;  fr = (0:nf-1)*fs/N;
H = zeros(3, nf);
for k = 2:nf
  w = 2*pi*fr(k);
  Phi = expm([zeros(3), -(R + 1j*w*L); -(G + 1j*w*C), zeros(3)]*len);
  p11 = Phi(1:3,1:3);  p12 = Phi(1:3,4:6);
  p21 = Phi(4:6,1:3);  p22 = Phi(4:6,4:6);
  RLm = 30*eye(3);
  M = p12 - p11*RS - RLm*p22 + RLm*p21*RS;
  I0 = M\(-(p11 - RLm*p21)*[1; 0; 0]);
  H(:,k) = RLm*(p21*[1; 0; 0] + (p22 - p21*RS)*I0);
end
H(:,1) = real(H(:,2));
vf = zeros(3, N);
for p = 1:3
  Y = H(p,:).*Vs(1:nf);
  vf(p,:) = real(ifft([Y, conj(Y(end-1:-1:2))]));
end
v1 = interp1(tt, vf(1,:), t1);  v2 = interp1(tt, vf(2,:), t1);
fprintf('FDTD against EXPM + FFT, 30 ohm: max difference %.2f V (phase 1), %.2f V (phase 2)\n', ...
        max(abs(v1 - VLa(1,:))), max(abs(v2 - VLa(2,:))));

% ---------------- figure
figure;
plot(t1*1e6, VLa(1,:), 'k-', t1*1e6, VLa(2,:), 'k--', ...
     t1*1e6, VLb(1,:), '-', t1*1e6, VLb(2,:), '--', 'LineWidth', 1.2);
grid on; xlim([0 20]);
xlabel('$t$ [$\mu$s]', 'Interpreter', 'latex');
ylabel('receiving-end voltage [V]', 'Interpreter', 'latex');
legend({'phase 1, 30 $\Omega$', 'phase 2, 30 $\Omega$', ...
        'phase 1, open', 'phase 2, open'}, 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
