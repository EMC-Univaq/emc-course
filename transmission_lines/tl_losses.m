% tl_losses.m
%
% Lines with losses and lumped-circuit models (chapter on two-conductor
% transmission lines), for the reference coaxial cable: a = 0.42 mm,
% b = 1.475 mm, solid copper, polyethylene with tan(delta) = 4e-4.
%
% 1. Penetration depth, resistance per unit length and attenuation of the
%    conductors and of the dielectric at 1, 10, 100 and 1000 MHz:
%        r = Rs/(2 pi) (1/a + 1/b),  Rs = sqrt(pi f mu0/sigma)
%        alpha = r/(2 Zc) + g Zc/2,  g = w c tan(delta)
%    compared with the real part of gamma = sqrt((r + jwl)(g + jwc)), in
%    which the internal inductance is included, and error of the skin-effect
%    expression with respect to the exact resistance of the conductors.
% 2. Characteristic impedance and velocity from 100 Hz to 100 MHz, with a
%    series impedance that passes from the direct-current resistance to the
%    skin effect: z = sqrt(rdc^2 + K^2 jw) + jwl.
% 3. Response of the matched cable to a step with the skin effect alone,
%    erfc(sqrt(tau/(t - TD))) with tau = (K L/(4 Zc))^2, for 10, 30, 100 m.
% 4. Exercise on 30 m of cable between an antenna and a receiver:
%    attenuation, return loss seen through the cable, mismatch uncertainty,
%    and the edge at the far end computed with an inverse FFT.
% 5. Ladders of 1, 3 and 10 pi cells compared with the line.
%
% Produces tl_attenuation.png, tl_zc_low_frequency.png, tl_step_skin.png,
% tl_cable_edge.png and tl_ladder.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

mu0 = 4*pi*1e-7;  eps0 = 8.854187817e-12;  sigma = 5.8e7;
a = 0.42e-3;  b = 1.475e-3;  er = 2.25;  tand = 4e-4;  tsh = 0.15e-3;
l  = mu0/(2*pi)*log(b/a);
c  = 2*pi*eps0*er/log(b/a);
Zc = sqrt(l/c);
v  = 1/sqrt(l*c);
geo = (1/a + 1/b)/(2*pi);            % r = geo*Rs
K   = geo*sqrt(mu0/sigma);           % internal impedance K*sqrt(jw)
rin = 1/(sigma*pi*a^2);
rsh = 1/(sigma*2*pi*b*tsh);
rdc = rin + rsh;

fprintf('\nreference cable: l = %.4f uH/m, c = %.2f pF/m, Zc = %.2f ohm, v = %.4g m/s\n', ...
        l*1e6, c*1e12, Zc, v);
fprintf('   inner conductor carries %.0f %% of the skin-effect resistance\n', ...
        100*(1/a)/(1/a + 1/b));
fprintf('   delta = a at %.1f kHz, delta = shield thickness at %.0f kHz\n', ...
        1/(pi*mu0*sigma*a^2)/1e3, 1/(pi*mu0*sigma*tsh^2)/1e3);
fprintf('   rdc = %.1f + %.1f = %.1f mohm/m, r = w l at %.1f kHz\n', ...
        rin*1e3, rsh*1e3, rdc*1e3, rdc/(2*pi*l)/1e3);
fprintf('   K = %.3e ohm s^0.5/m\n', K);

% ------------------------------------------------ 1. attenuation
fprintf('\n1.  f [MHz]  delta [um]  r [ohm/m]  alpha_c  alpha_d  exact   [dB/100 m]\n');
for f = [1e6 1e7 1e8 1e9]
    w  = 2*pi*f;
    Rs = sqrt(pi*f*mu0/sigma);
    r  = geo*Rs;
    g  = w*c*tand;
    gam = sqrt((r*(1 + 1j) + 1j*w*l)*(g + 1j*w*c));
    fprintf('   %7.0f  %9.1f  %9.3f  %7.2f  %7.4f  %6.2f\n', f/1e6, ...
            1e6/sqrt(pi*f*mu0*sigma), r, 868.6*r/(2*Zc), 868.6*g*Zc/2, 868.6*real(gam));
end
% how far the skin-effect expression is from the exact resistance: Bessel
% solution for the inner conductor, plane wall of thickness tsh for the shield
fprintf('   skin-effect expression against the exact resistance:\n');
for f = [1e5 3e5 1e6 1e7]
    del = 1/sqrt(pi*f*mu0*sigma);
    kc  = (1 - 1j)/del;
    zin = kc/(2*pi*a*sigma)*besselj(0, kc*a)/besselj(1, kc*a);
    zsh = (1 + 1j)/(del*sigma*2*pi*b)*coth((1 + 1j)*tsh/del);
    rsk = geo*sqrt(pi*f*mu0/sigma);
    fprintf('      f = %4.1f MHz : exact %.4f ohm/m, expression %.4f ohm/m (%+.1f %%)\n', ...
            f/1e6, real(zin + zsh), rsk, 100*(rsk/real(zin + zsh) - 1));
end
f  = logspace(6, log10(3e9), 200);
ac = 868.6*geo*sqrt(pi*f*mu0/sigma)/(2*Zc);
ad = 868.6*pi*f*c*tand*Zc;
fprintf('   the two terms are equal at %.0f GHz\n', ...
        (geo*sqrt(pi*mu0/sigma)/(2*Zc)/(pi*c*tand*Zc))^2/1e9);
figure(1)
loglog(f/1e6, ac + ad, 'k-', f/1e6, ac, 'k--', f/1e6, ad, 'k:');
grid on; axis([1 3000 1e-3 100]);
xlabel('$f$ [MHz]'); ylabel('attenuation [dB/100 m]');
legend({'sum', 'conductors, $\propto\sqrt{f}$', 'dielectric, $\propto f$'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
save_fig(1, 'tl_attenuation', 16, 9);

% ------------------------------------------------ 2. low frequencies
f = logspace(2, 8, 601);
w = 2*pi*f;
z = sqrt(rdc^2 + K^2*1j*w) + 1j*w*l;
y = w*c*tand + 1j*w*c;
gam = sqrt(z.*y);
Z0  = sqrt(z./y);
fprintf('\n2. characteristic impedance at low frequency\n');
for fk = [1e3 1e4 1e5 1e6]
    k = find(f >= fk, 1);
    fprintf('   f = %7.0f Hz : |Zc| = %6.1f ohm at %5.1f deg, v/v_inf = %.3f   (RC formula: %.1f ohm)\n', ...
            f(k), abs(Z0(k)), angle(Z0(k))*180/pi, w(k)/imag(gam(k))/v, sqrt(rdc/(w(k)*c)));
end
w50 = 2*pi*50;
Z50 = sqrt((rdc + 1j*w50*l)/(1j*w50*c));
fprintf('   f =      50 Hz : |Zc| = %6.0f ohm at %5.1f deg\n', abs(Z50), angle(Z50)*180/pi);
figure(2)
subplot(1,2,1)
loglog(f, abs(Z0), 'k-'); grid on; axis([1e2 1e8 30 1000]);
xlabel('$f$ [Hz]'); ylabel('$|Z_c|$ [$\Omega$]');
subplot(1,2,2)
semilogx(f, w./imag(gam)/v, 'k-'); grid on; axis([1e2 1e8 0 1.1]);
xlabel('$f$ [Hz]'); ylabel('$v/v_\infty$');
save_fig(2, 'tl_zc_low_frequency', 16, 8);

% ------------------------------------------------ 3. step response, skin effect
fprintf('\n3. erfc step response: tau and instants of the 10, 50 and 90 %% levels\n');
tp  = logspace(-11, -6, 400);
sty = {'k-', 'k--', 'k:'};
len = [10 30 100];
figure(3)
for k = 1:3
    tau = (K*len(k)/(4*Zc))^2;
    fprintf('   L = %3d m : tau = %7.4f ns, t10 = %.3f ns, t50 = %.3f ns, t90 = %.1f ns\n', ...
            len(k), tau*1e9, tau/1.1631^2*1e9, tau/0.4769^2*1e9, tau/0.08886^2*1e9);
    semilogx(tp*1e9, erfc(sqrt(tau./tp)), sty{k}); hold on
end
fprintf('   (erfc(x) = 0.1, 0.5, 0.9 for x = 1.1631, 0.4769, 0.08886: t = %.2f, %.1f, %.0f tau)\n', ...
        1/1.1631^2, 1/0.4769^2, 1/0.08886^2);
grid on; axis([0.01 1000 0 1.05]);
xlabel('$t-T_D$ [ns]'); ylabel('$v(\mathcal{L},t)/v^+$');
legend({'$\mathcal{L}=10$ m', '$\mathcal{L}=30$ m', '$\mathcal{L}=100$ m'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
save_fig(3, 'tl_step_skin', 16, 9);

% ------------------------------------------------ 4. thirty metres of cable
L = 30;
fprintf('\n4. 30 m of cable between an antenna (VSWR 2) and a receiver (VSWR 1.5)\n');
for f = [30e6 100e6 1e9]
    alpha = 8.686*(geo*sqrt(pi*f*mu0/sigma)/(2*Zc) + pi*f*c*tand*Zc);   % dB/m
    A  = alpha*L;
    RL = -20*log10(1/3) + 2*A;
    g  = 10^(-RL/20);
    fprintf('   f = %4.0f MHz : %5.2f dB/100 m, %5.2f dB; return loss %.1f dB, VSWR %.2f, uncertainty %+.2f / %+.2f dB\n', ...
            f/1e6, 100*alpha, A, RL, (1 + g)/(1 - g), 20*log10(1 + 0.2*g), 20*log10(1 - 0.2*g));
end
fprintf('   without the cable: uncertainty %+.2f / %+.2f dB\n', ...
        20*log10(1 + 0.2/3), 20*log10(1 - 0.2/3));

% edge at the far end: inverse FFT of exp(-gamma L); no dielectric loss
N  = 2^23;  T = 32e-6;  dt = T/N;
t  = (0:N-1)'*dt;
t0 = round(0.1e-6/dt)*dt;                 % the edge starts on a sample
w  = 2*pi*(0:N/2)'/T;
z  = sqrt(rdc^2 + K^2*1j*w) + 1j*w*l;
H  = exp(-sqrt(z.*(1j*w*c))*L);
H(1) = exp(-rdc*L/(2*Zc));
H  = [H; conj(H(N/2:-1:2))];
tp  = t - t0 - L/v;                       % time after the arrival
tau = (K*L/(4*Zc))^2;
kb  = find(tp >= -2e-9, 1);               % baseline, 2 ns before the arrival
lev = [0.1 0.5 0.9];
trs = [0 1e-9];
yk  = cell(1, 2);
for k = 1:2
    tr = max(trs(k), dt);
    x  = min(max((t - t0)/tr, 0), 1) - min(max((t - t0 - T/2)/tr, 0), 1);
    yy = real(ifft(fft(x).*H));
    yy = yy - yy(kb);
    yk{k} = yy;
    ti = zeros(1, 3);
    for m = 1:3
        k1 = find(yy >= lev(m), 1);          % crossing, by linear interpolation
        ti(m) = tp(k1-1) + (lev(m) - yy(k1-1))/(yy(k1) - yy(k1-1))*dt;
    end
    if trs(k) == 0
        ti = ti - dt/2;                      % the ideal step is a ramp of one sample
    end
    fprintf('   edge of %3.1f ns: 10 %% at %.3f ns, 50 %% at %.3f ns, 90 %% at %.1f ns; %.0f %% after 5 ns\n', ...
            trs(k)*1e9, ti*1e9, 100*interp1(tp, yy, 5e-9));
end
fprintf('   closed form:     10 %% at %.3f ns, 50 %% at %.3f ns, 90 %% at %.1f ns (tau = %.3f ns)\n', ...
        tau/1.1631^2*1e9, tau/0.4769^2*1e9, tau/0.08886^2*1e9, tau*1e9);
sel = find(tp >= -0.5e-9 & tp <= 6e-9);
sel = sel(1:4:end);
te  = linspace(1e-12, 6e-9, 60);
figure(4)
plot(tp(sel)*1e9, yk{1}(sel), 'k-', te*1e9, erfc(sqrt(tau./te)), 'ko', ...
     tp(sel)*1e9, yk{2}(sel), 'k:');
grid on; axis([-0.5 6 0 1.05]);
xlabel('$t-T_D$ [ns]'); ylabel('$v(\mathcal{L},t)/v^+$');
legend({'ideal step, numerical', 'ideal step, erfc', 'edge of $1$ ns, numerical'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
save_fig(4, 'tl_cable_edge', 16, 9);

% ------------------------------------------------ 5. lumped ladders
Z0c = 50;  TD = 5e-9;  Lt = Z0c*TD;  Ct = TD/Z0c;
x   = linspace(0.005, 2.5, 500);          % f*TD
sty = {'k-', 'k--', 'k:'};
Ns  = [1 3 10];
fprintf('\n5. ladders of pi cells between matched terminations\n');
figure(5)
for k = 1:3
    N  = Ns(k);
    xs = [x, N/10];                       % last point: one cell = lambda/10
    Hl = zeros(size(xs));
    for m = 1:numel(xs)
        w  = 2*pi*xs(m)/TD;
        Zs = 1j*w*Lt/N;
        Yp = 1j*w*Ct/N/2;
        cell1 = [1 0; Yp 1]*[1 Zs; 0 1]*[1 0; Yp 1];
        M  = cell1^N;
        Hl(m) = Z0c/(M(1,1)*Z0c + M(1,2) + (M(2,1)*Z0c + M(2,2))*Z0c);
    end
    He = 0.5*exp(-1j*2*pi*xs);            % the line
    fprintf('   N = %2d : cut-off at f TD = %.2f; at f TD = %.1f magnitude %.4f, phase error %.1f deg\n', ...
            N, N/pi, N/10, abs(Hl(end))/0.5, angle(Hl(end)/He(end))*180/pi);
    plot(x, 20*log10(abs(Hl(1:end-1))/0.5), sty{k}); hold on
end
grid on; axis([0 2.5 -20 3]);
xlabel('$f\,T_D=\mathcal{L}/\lambda$'); ylabel('ladder / line [dB]');
legend({'$N=1$', '$N=3$', '$N=10$'}, 'Interpreter', 'latex', 'Location', 'southeast');
save_fig(5, 'tl_ladder', 16, 9);
