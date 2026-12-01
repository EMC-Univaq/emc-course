% tl_sinusoidal.m
%
% The lossless line in the sinusoidal steady state (chapter on two-conductor
% transmission lines): reflection coefficient, input impedance, standing
% waves, resonances, mismatch and scattering parameters.
%
% 1. A line with l = 0.5 uH/m and c = 200 pF/m, 1 m long, closed on
%    100 + j50 ohm and fed by an ideal source of 1 V at 30 MHz: phasors at
%    the two ends, standing wave, power.
% 2. A 75 ohm line in air, 6 m long, between a source of 75 ohm and a load
%    of 45 ohm: input impedance against the frequency, voltage and current
%    at the two ends at 0.5 and 10 MHz.
% 3. Resonances of a line with Zc = 50 ohm and TD = 5 ns between 10 ohm and
%    1 kohm.
% 4. A source connected to an instrument through 1 m of 50 ohm cable:
%    matched input, high-impedance input, source of 1 kohm.
% 5. Table of return loss and mismatch loss, and mismatch uncertainty.
% 6. Scattering parameters of a 75 ohm line in a 50 ohm system.
% 7. Input reactance of a short-circuited and of an open line, and standing
%    waves for a reflection coefficient of 1, 0.5 and 0.
%
% The voltage on the load is computed with the chain parameters,
%     V(L)/VS = 1/(A + B/ZL + ZS*(C + D/ZL)),
%     A = D = cos(beta L),  B = j Zc sin(beta L),  C = j sin(beta L)/Zc.
%
% Produces tl_standing_wave.png, tl_zin.png, tl_resonance.png,
% tl_instrument.png, tl_s75.png, tl_stub.png and tl_standing_patterns.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

% ------------------------------------------------ 1. phasors on a line
l = 0.5e-6;  c = 200e-12;  len = 1;  f = 30e6;  ZL = 100 + 50j;  V0 = 1;
Zc = sqrt(l/c);  v = 1/sqrt(l*c);  lam = v/f;  beta = 2*pi/lam;
gL  = (ZL - Zc)/(ZL + Zc);
g0  = gL*exp(-2j*beta*len);
Zin = Zc*(1 + g0)/(1 - g0);
I0  = V0/Zin;
Vp  = V0/(1 + g0);
VL  = Vp*exp(-1j*beta*len)*(1 + gL);
IL  = VL/ZL;
fprintf('\n1. line of 1 m closed on 100 + j50 ohm at 30 MHz\n');
fprintf('   Zc = %.1f ohm, v = %.3g m/s, lambda = %.3f m, beta L = %.3f rad = %.0f deg\n', ...
        Zc, v, lam, beta*len, beta*len*180/pi);
fprintf('   Gamma_L = %.3f at %.1f deg,  Gamma(0) = %.3f at %.1f deg\n', ...
        abs(gL), angle(gL)*180/pi, abs(g0), angle(g0)*180/pi);
fprintf('   Zin = %.1f %+.1fj ohm\n', real(Zin), imag(Zin));
fprintf('   I(0) = %.1f mA at %.1f deg,  V+ = %.3f V at %.1f deg\n', ...
        abs(I0)*1e3, angle(I0)*180/pi, abs(Vp), angle(Vp)*180/pi);
fprintf('   V(L) = %.2f V at %.1f deg,  I(L) = %.1f mA at %.1f deg\n', ...
        abs(VL), angle(VL)*180/pi, abs(IL)*1e3, angle(IL)*180/pi);
fprintf('   VSWR = %.2f, Vmax = %.2f V, Vmin = %.2f V\n', ...
        (1 + abs(gL))/(1 - abs(gL)), abs(Vp)*(1 + abs(gL)), abs(Vp)*(1 - abs(gL)));
dmax = angle(gL)/(2*beta);
fprintf('   maximum at %.1f cm from the load, minimum at %.1f cm\n', ...
        dmax*100, (dmax + lam/4)*100);
fprintf('   power in: %.1f mW, power in the load: %.1f mW\n', ...
        0.5*real(V0*conj(I0))*1e3, 0.5*real(ZL)*abs(IL)^2*1e3);

z  = linspace(0, len, 201);
gz = gL*exp(-2j*beta*(len - z));
Vz = Vp*exp(-1j*beta*z).*(1 + gz);
Iz = Vp/Zc*exp(-1j*beta*z).*(1 - gz);
figure(1)
subplot(2,1,1)
plot(z, abs(Vz), 'k-'); grid on; axis([0 1 0 3]);
ylabel('$|V(z)|$ [V]');
subplot(2,1,2)
plot(z, abs(Iz)*1e3, 'k--'); grid on; axis([0 1 0 60]);
xlabel('$z$ [m]'); ylabel('$|I(z)|$ [mA]');
save_fig(1, 'tl_standing_wave', 16, 10);

% ------------------------------------------------ 2. input impedance
Zc = 75;  len = 6;  RL = 45;  v = 3e8;
fprintf('\n2. 75 ohm line, 6 m in air, closed on 45 ohm\n');
for f = [0.5e6 5e6 10e6 20e6]
    bl = 2*pi*f*len/v;
    Zin = Zc*(RL + 1j*Zc*tan(bl))/(Zc + 1j*RL*tan(bl));
    fprintf('   f = %4.1f MHz, L/lambda = %.2f : Zin = %5.1f %+5.1fj ohm\n', ...
            f/1e6, len*f/v, real(Zin), imag(Zin));
end
gL = (RL - Zc)/(RL + Zc);
fprintf('   Gamma_L = %.2f, VSWR = %.2f, Zin between %.0f and %.0f ohm, period %.1f MHz\n', ...
        gL, (1 + abs(gL))/(1 - abs(gL)), RL, Zc^2/RL, v/(2*len)/1e6);
for f = [0.5e6 10e6]
    bl = 2*pi*f*len/v;
    V0 = 0.5*(1 + gL*exp(-2j*bl));            % matched source: V+ = 0.5 V
    I0 = 0.5/Zc*(1 - gL*exp(-2j*bl));
    fprintf('   f = %4.1f MHz : |V(0)| = %.3f V, |V(L)| = %.3f V, |I(0)| = %.2f mA, |I(L)| = %.2f mA\n', ...
            f/1e6, abs(V0), 0.5*(1 + gL), abs(I0)*1e3, 0.5*(1 - gL)/Zc*1e3);
end
f  = linspace(0, 100e6, 801);
bl = 2*pi*f*len/v;
Zin = Zc*(RL + 1j*Zc*tan(bl))./(Zc + 1j*RL*tan(bl));
figure(2)
plot(f/1e6, real(Zin), 'k-', f/1e6, imag(Zin), 'k--');
grid on; axis([0 100 -60 170]);
xlabel('$f$ [MHz]'); ylabel('$Z_{in}$ [$\Omega$]');
legend({'$R_{in}$', '$X_{in}$'}, 'Interpreter', 'latex', 'Location', 'northeast');
save_fig(2, 'tl_zin', 16, 9);

% ------------------------------------------------ 3. resonances
Zc = 50;  TD = 5e-9;
f  = linspace(1e5, 400e6, 4000);
th = 2*pi*f*TD;
A = cos(th);  B = 1j*Zc*sin(th);  C = 1j*sin(th)/Zc;  D = A;
H1 = 1./(A + B/1000 + 10*(C + D/1000));
H2 = 1./(A + B/50   + 10*(C + D/50));
H3 = 1./(A + B/1000 + 50*(C + D/1000));
fprintf('\n3. Zc = 50 ohm, TD = 5 ns, RS = 10 ohm, RL = 1 kohm\n');
[hm, km] = max(abs(H1(f < 100e6)));
fprintf('   largest |V(L)/VS| = %.2f (%.1f dB) at %.0f MHz, smallest %.3f\n', ...
        hm, 20*log10(hm), f(km)/1e6, min(abs(H1)));
figure(3)
plot(f/1e6, 20*log10(abs(H1)), 'k-', f/1e6, 20*log10(abs(H2)), 'k--', ...
     f/1e6, 20*log10(abs(H3)), 'k:');
grid on; axis([0 400 -10 15]);
xlabel('$f$ [MHz]'); ylabel('$|V(\mathcal{L})/V_S|$ [dB]');
legend({'$R_S=10\ \Omega$, $R_L=1$ k$\Omega$', '$R_S=10\ \Omega$, $R_L=50\ \Omega$', ...
        '$R_S=50\ \Omega$, $R_L=1$ k$\Omega$'}, 'Interpreter', 'latex', ...
       'Location', 'southeast');
save_fig(3, 'tl_resonance', 16, 9);

% ------------------------------------------------ 4. source, cable, instrument
f  = logspace(5, log10(300e6), 4000);
w  = 2*pi*f;
th = w*TD;
A = cos(th);  B = 1j*Zc*sin(th);  C = 1j*sin(th)/Zc;  D = A;
Z15 = 1./(1e-6 + 1j*w*15e-12);
Z47 = 1./(1e-6 + 1j*w*47e-12);
Ha = 1./(A + B/50   + 50*(C + D/50));        % analyser, 50 ohm
Hb = 1./(A + B./Z15 + 50*(C + D./Z15));      % oscilloscope, 15 pF
Hc = 1./(A + B./Z47 + 50*(C + D./Z47));      % oscilloscope, 47 pF
Hd = 1./(A + B./Z15 + 1000*(C + D./Z15));    % source of 1 kohm
fprintf('\n4. source, 1 m of 50 ohm cable (TD = 5 ns) and instrument\n');
fprintf('   50 ohm input: %.2f dB at every frequency\n', 20*log10(abs(Ha(1))));
dB = 20*log10(abs(Hb));
k1 = find(dB < -1, 1);
k3 = find(dB < -3, 1);
fprintf('   1 Mohm // 15 pF: corner 1/(2 pi Zc C) = %.0f MHz, -1 dB at %.0f MHz, -3 dB at %.0f MHz\n', ...
        1/(2*pi*Zc*15e-12)/1e6, interp1(dB(k1-1:k1), f(k1-1:k1), -1)/1e6, ...
        interp1(dB(k3-1:k3), f(k3-1:k3), -3)/1e6);
dB = 20*log10(abs(Hc));
k1 = find(dB < -1, 1);
k3 = find(dB < -3, 1);
fprintf('   1 Mohm // 47 pF: corner %.0f MHz, -1 dB at %.1f MHz, -3 dB at %.0f MHz\n', ...
        1/(2*pi*Zc*47e-12)/1e6, interp1(dB(k1-1:k1), f(k1-1:k1), -1)/1e6, ...
        interp1(dB(k3-1:k3), f(k3-1:k3), -3)/1e6);
dB = 20*log10(abs(Hd)/(1e6/(1e6 + 1000)));      % referred to the value at low frequency
k3 = find(dB < -3, 1);
kr = find(f > 50e6 & f < 120e6);
[pk, kp] = max(dB(kr));
fprintf('   source of 1 kohm: -3 dB at %.2f MHz (RC with 115 pF: %.2f MHz), %.0f dB at 10 MHz,\n', ...
        interp1(dB(k3-1:k3), f(k3-1:k3), -3)/1e6, 1/(2*pi*1000*115e-12)/1e6, ...
        interp1(f, dB, 10e6));
fprintf('      first resonance at %.0f MHz, where the response is %.1f dB\n', f(kr(kp))/1e6, pk);
figure(4)
semilogx(f/1e6, 20*log10(abs(Ha)), 'k-', f/1e6, 20*log10(abs(Hb)), 'k--', ...
         f/1e6, 20*log10(abs(Hc)), 'k-.', f/1e6, 20*log10(abs(Hd)), 'k:');
grid on; axis([0.1 300 -30 3]);
xlabel('$f$ [MHz]'); ylabel('$|V(\mathcal{L})/V_{OC}|$ [dB]');
legend({'$50\ \Omega$, input $50\ \Omega$', '$50\ \Omega$, input $1$ M$\Omega$ // $15$ pF', ...
        '$50\ \Omega$, input $1$ M$\Omega$ // $47$ pF', ...
        '$1$ k$\Omega$, input $1$ M$\Omega$ // $15$ pF'}, 'Interpreter', 'latex', ...
       'Location', 'southwest');
save_fig(4, 'tl_instrument', 16, 9);

% ------------------------------------------------ 5. mismatch
fprintf('\n5. VSWR   |Gamma|   return loss   mismatch loss   reflected power\n');
for s = [1.1 1.2 1.5 2 3 5]
    g = (s - 1)/(s + 1);
    fprintf('   %4.1f   %.3f   %7.1f dB   %8.2f dB   %8.1f %%\n', ...
            s, g, -20*log10(g), -10*log10(1 - g^2), 100*g^2);
end
x = (1/3)*0.2;
fprintf('   VSWR 2 and 1.5: |Gs||GL| = %.3f, mismatch uncertainty %+.2f / %+.2f dB\n', ...
        x, 20*log10(1 + x), 20*log10(1 - x));

% ------------------------------------------------ 6. S-parameters, 75 ohm in 50 ohm
Z1 = 75;  R0 = 50;
th = linspace(0, 2*pi, 721);
Dn  = 2*Z1*R0*cos(th) + 1j*(Z1^2 + R0^2)*sin(th);
S11 = 1j*(Z1^2 - R0^2)*sin(th)./Dn;
S21 = 2*Z1*R0./Dn;
fprintf('\n6. 75 ohm line in a 50 ohm system\n');
fprintf('   largest |S11| = %.3f (return loss %.1f dB), smallest |S21| = %.3f (%.2f dB)\n', ...
        max(abs(S11)), -20*log10(max(abs(S11))), min(abs(S21)), 20*log10(min(abs(S21))));
fprintf('   |S11|^2 + |S21|^2 = %.6f (lossless)\n', abs(S11(100))^2 + abs(S21(100))^2);
fprintf('   3 m with v = 2e8 m/s: ripple period %.1f MHz, first minimum at %.1f MHz\n', ...
        2e8/(2*3)/1e6, 2e8/(4*3)/1e6);
figure(5)
plot(th/(2*pi), abs(S21), 'k-', th/(2*pi), abs(S11), 'k--');
grid on; axis([0 1 0 1.1]);
xlabel('$\mathcal{L}/\lambda$'); ylabel('magnitude');
legend({'$|S_{21}|$', '$|S_{11}|$'}, 'Interpreter', 'latex', 'Location', 'east');
save_fig(5, 'tl_s75', 16, 8);

% ------------------------------------------------ 7. stubs and standing waves
x  = linspace(0.001, 0.499, 999);             % L/lambda
Xs = tan(2*pi*x);                             % short-circuited line, X/Zc
Xo = -cot(2*pi*x);                            % open line, X/Zc
Xs(abs(Xs) > 20) = NaN;                       % break the curves at the poles
Xo(abs(Xo) > 20) = NaN;
fprintf('\n7. X/Zc of a line of lambda/100: %.4f (short-circuited), %.2f (open)\n', ...
        tan(2*pi/100), -cot(2*pi/100));
figure(6)
plot(x, Xs, 'k-', x, Xo, 'k--');
grid on; axis([0 0.5 -5 5]);
xlabel('$\mathcal{L}/\lambda$'); ylabel('$X_{in}/Z_c$');
legend({'short-circuited', 'open'}, 'Interpreter', 'latex', 'Location', 'southeast');
save_fig(6, 'tl_stub', 16, 9);

d   = linspace(0, 1, 401);                    % distance from the load [wavelengths]
gs  = [1 0.5 0];
sty = {'k-', 'k--', 'k:'};
figure(7)
for k = 1:3
    subplot(1,2,1)
    plot(d, abs(1 + gs(k)*exp(-4j*pi*d)), sty{k}); hold on
    subplot(1,2,2)
    plot(d, abs(1 - gs(k)*exp(-4j*pi*d)), sty{k}); hold on
end
subplot(1,2,1)
grid on; axis([0 1 0 2.1]); set(gca, 'XDir', 'reverse');
xlabel('distance from the load $d/\lambda$'); ylabel('$|V|/|V^+|$');
legend({'$\Gamma_L=1$', '$\Gamma_L=0.5$', '$\Gamma_L=0$'}, 'Interpreter', 'latex', ...
       'Location', 'southwest');
subplot(1,2,2)
grid on; axis([0 1 0 2.1]); set(gca, 'XDir', 'reverse');
xlabel('distance from the load $d/\lambda$'); ylabel('$|I|Z_c/|V^+|$');
save_fig(7, 'tl_standing_patterns', 16, 8);
