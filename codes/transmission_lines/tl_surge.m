% tl_surge.m
%
% A surge on a conductor above the ground, solved in three ways (exercise of
% the chapter on two-conductor transmission lines).
%
% A conductor of radius 1 cm runs 5 m above a perfectly conducting ground
% for 30 km. A generator with an internal resistance of 2 ohm applies the
% double exponential vs(t) = V0*(exp(-t/tau1) - exp(-t/tau2)), V0 = 1 kV,
% tau1 = 70 us, tau2 = 2 us; the far end is closed on 100 ohm.
%
% 1. Lattice diagram (lossless line, exact): TL_BOUNCE.
% 2. Frequency domain and inverse FFT, with the chain parameters
%        V(L)/VS = 1/(A + B/RL + RS*(C + D/RL)),
%    with a window of 12.8 ms and with one of 1.6 ms, too short for the
%    response to die out (aliasing in time).
% 3. Finite differences in the time domain, TL_FDTD: magic time step, half
%    of it (numerical dispersion), and 2 % beyond the Courant limit
%    (instability).
% 4. The same with the direct-current resistance of a conductor of
%    conductivity 1e6 S/m.
%
% Produces tl_surge.png.
%
% Requires: tl_bounce.m, tl_fdtd.m, fig_style.m, save_fig.m

clear;
close all
fig_style;

mu0 = 4*pi*1e-7;  eps0 = 8.854187817e-12;
h = 5;  rw = 1e-2;  len = 30e3;  sigma = 1e6;
RS = 2;  RL = 100;
V0 = 1e3;  tau1 = 70e-6;  tau2 = 2e-6;
vs = @(t) V0*(exp(-max(t, 0)/tau1) - exp(-max(t, 0)/tau2)).*(t >= 0);

l  = mu0/(2*pi)*log(2*h/rw);
c  = mu0*eps0/l;
Zc = sqrt(l/c);
v  = 1/sqrt(l*c);
TD = len/v;
r  = 1/(sigma*pi*rw^2);
gS = (RS - Zc)/(RS + Zc);
gL = (RL - Zc)/(RL + Zc);
tpk = tau1*tau2/(tau1 - tau2)*log(tau1/tau2);

fprintf('\nline: l = %.3f uH/m, c = %.3f pF/m, Zc = %.1f ohm, TD = %.1f us\n', ...
        l*1e6, c*1e12, Zc, TD*1e6);
fprintf('   Gamma_S = %.3f, Gamma_L = %.3f, product %.3f\n', gS, gL, gS*gL);
fprintf('   e.m.f.: peak %.0f V at %.1f us\n', vs(tpk), tpk*1e6);
fprintf('   first wave %.3f of the e.m.f., transmitted to the load %.3f\n', ...
        Zc/(Zc + RS), 1 + gL);
fprintf('   without the line the load would see %.0f V\n', vs(tpk)*RL/(RS + RL));

% ------------------------------------------------ 1. lattice diagram
T = 1.6e-3;  N = 2^16;  dt = T/N;
t = (0:N-1)'*dt;
vL_lat = tl_bounce(t, vs, Zc, TD, RS, RL, 'L', 40);
ta = (2*(0:3)' + 1)*TD + tpk;
fprintf('\n1. lattice diagram, voltage on the load at t = (2k+1) TD + tpk:\n');
fprintf('   %s V\n', sprintf('%.1f  ', tl_bounce(ta, vs, Zc, TD, RS, RL, 'L', 40)));

% ------------------------------------------------ 2. frequency domain
fprintf('\n2. frequency domain and inverse FFT\n');
fprintf('   round trips for a residue of 1 %%: %.1f, that is %.2f ms\n', ...
        log(0.01)/log(abs(gS*gL)), log(0.01)/log(abs(gS*gL))*2*TD*1e3);
Tw = [12.8e-3 1.6e-3 12.8e-3];
Nw = [2^19 2^16 2^19];
rr = [0 0 r];                              % third run: with the resistance
vL_lossy = [];
t_lossy  = [];
for k = 1:3
    Tk = Tw(k);  Nk = Nw(k);
    tk = (0:Nk-1)'*Tk/Nk;
    w  = 2*pi*(1:Nk/2)'/Tk;                % positive frequencies
    z  = rr(k) + 1j*w*l;
    y  = 1j*w*c;
    gam = sqrt(z.*y);
    Z0  = sqrt(z./y);
    A = cosh(gam*len);  B = Z0.*sinh(gam*len);  C = sinh(gam*len)./Z0;
    H = 1./(A + B/RL + RS*(C + A/RL));
    H = [RL/(RS + rr(k)*len + RL); H];     % zero frequency: the dc circuit
    H = [H; conj(H(Nk/2:-1:2))];
    vk = real(ifft(fft(vs(tk)).*H));
    if k < 3
        e = max(abs(interp1(tk, vk, t) - vL_lat));
        fprintf('   window of %4.1f ms, %d samples of %.1f ns: largest difference from the lattice %.2f V\n', ...
                Tk*1e3, Nk, Tk/Nk*1e9, e);
    else
        vL_lossy = vk;
        t_lossy  = tk;
    end
end

% ------------------------------------------------ 3. finite differences
fprintf('\n3. finite differences in the time domain (lossless)\n');
tfr = linspace(0, tpk, 20001)';
t10 = tfr(find(vs(tfr) >= 0.1*vs(tpk), 1));
t90 = tfr(find(vs(tfr) >= 0.9*vs(tpk), 1));
fprintf('   front from 10 to 90 %% in %.2f us; v tr/10 = %.0f m\n', ...
        (t90 - t10)*1e6, v*(t90 - t10)/10);
nzs = [300 300 60 60];
cfs = [1 0.5 0.5 1];
for k = 1:4
    [tt, ~, vLf] = tl_fdtd(vs, l, c, 0, len, RS, RL, nzs(k), cfs(k), T);
    e = max(abs(vLf - tl_bounce(tt, vs, Zc, TD, RS, RL, 'L', 40)));
    fprintf('   %3d cells of %3.0f m, dt = %.2f dz/v = %.3f us : largest error %.3g V\n', ...
            nzs(k), len/nzs(k), cfs(k), cfs(k)*len/nzs(k)/v*1e6, e);
end
[tt, ~, vLf] = tl_fdtd(vs, l, c, 0, len, RS, RL, 300, 1.02, 0.4e-3);
k100 = find(abs(vLf) > 1e100, 1);
fprintf('   300 cells, dt = 1.02 dz/v : |v| exceeds 1e100 V after %.2f ms\n', tt(k100)*1e3);

% ------------------------------------------------ 4. resistance of the conductor
fprintf('\n4. conductor of conductivity %.0e S/m: r = %.2f mohm/m, %.1f ohm in all\n', ...
        sigma, r*1e3, r*len);
fprintf('   r/(w l) at 100 kHz = %.2f %%, r = w l at %.0f Hz, exp(-r L/(2 Zc)) = %.3f\n', ...
        100*r/(2*pi*1e5*l), r/(2*pi*l), exp(-r*len/(2*Zc)));
[ttl, ~, vLl] = tl_fdtd(vs, l, c, r, len, RS, RL, 300, 1, T);
fprintf('   arrivals with r (FFT)  : %s V\n', sprintf('%.1f  ', interp1(t_lossy, vL_lossy, ta)));
fprintf('   arrivals with r (FDTD) : %s V\n', sprintf('%.1f  ', interp1(ttl, vLl, ta)));
fprintf('   largest difference between the two: %.2f V\n', ...
        max(abs(vLl - interp1(t_lossy, vL_lossy, ttl))));
a = exp(-r*len/(2*Zc));
va = zeros(4, 1);
for j = 0:19
    va = va + Zc/(Zc + RS)*(1 + gL)*a*(gS*gL*a^2)^j*vs(ta - (2*j + 1)*TD);
end
fprintf('   lattice with %.3f per crossing : %s V\n', a, sprintf('%.1f  ', va));

% ------------------------------------------------ figure
[t60, ~, vL60]   = tl_fdtd(vs, l, c, 0, len, RS, RL, 60, 0.5, 0.2e-3);
[t300, ~, vL300] = tl_fdtd(vs, l, c, 0, len, RS, RL, 300, 0.5, 0.2e-3);
tz = linspace(96e-6, 126e-6, 601)';
figure(1)
subplot(2,1,1)
plot(t*1e6, vs(t), '-', 'Color', [0.5 0.5 0.5]); hold on
plot(t*1e6, vL_lat, 'k-', t_lossy*1e6, vL_lossy, 'k--');
grid on; axis([0 1200 0 900]);
xlabel('$t$ [$\mu$s]'); ylabel('voltage [V]');
legend({'$v_S(t)$', '$v(\mathcal{L},t)$, lossless', '$v(\mathcal{L},t)$, with $r$'}, ...
       'Interpreter', 'latex', 'Location', 'northeast');
subplot(2,1,2)
plot(tz*1e6, tl_bounce(tz, vs, Zc, TD, RS, RL, 'L', 40), 'k-', ...
     t300*1e6, vL300, 'k--', t60*1e6, vL60, 'k:');
grid on; axis([96 126 0 450]);
xlabel('$t$ [$\mu$s]'); ylabel('$v(\mathcal{L},t)$ [V]');
legend({'exact, and FDTD with $\Delta t=\Delta z/v$', ...
        'FDTD, $300$ cells, $\Delta t=0.5\,\Delta z/v$', ...
        'FDTD, $60$ cells, $\Delta t=0.5\,\Delta z/v$'}, ...
       'Interpreter', 'latex', 'Location', 'southeast');
save_fig(1, 'tl_surge', 16, 14);
