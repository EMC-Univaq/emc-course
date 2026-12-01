% probe_compensation.m
%
% Response of a compensated 10:1 voltage probe to the square wave of the
% calibrator, for three settings of the compensation trimmer (chapter on
% conducted emission measurements).
% The divider is described by the transfer function
%
%    H(s) = A (1 + s tau_p)/(1 + s tau_0),   A = Rs/(Rp+Rs),
%    tau_p = Rp Cp,   tau_0 = (Rp//Rs)(Cp+Cs)
%
% and k = tau_p/tau_0 measures the compensation: k = 1 is correct, k < 1 is
% under-compensation (rounded edges), k > 1 over-compensation (overshoot).
%
% Produces probe_compensation.png and prints the frequency at which an
% uncompensated probe departs by 1 dB from its low-frequency ratio.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

Rp = 9e6;  Rs = 1e6;       % resistive divider, 10:1
Cs = 20e-12;               % input capacitance of the instrument plus cable
A  = Rs/(Rp+Rs);
tau0_of = @(Cp) (Rp*Rs/(Rp+Rs))*(Cp+Cs);

Cp_ok = Cs*Rs/Rp;          % compensation condition Rp Cp = Rs Cs
fprintf('correct trimmer setting: Cp = %.2f pF\n', Cp_ok*1e12);

T  = 1e-3;                 % period of the calibrator square wave
t  = linspace(0,2*T,4000);
u  = sign(sin(2*pi*t/T));  % square wave of unit amplitude
u(u==0) = 1;

figure(1); hold on
sty = {'k--','k-','k-.'};
for n = 1:3
    k    = [0.45 1 1.8];
    Cp   = k(n)*Cp_ok;
    tau0 = tau0_of(Cp);
    kk   = (Rp*Cp)/tau0;                 % ratio of the two time constants
    % y = A*kk*u + x,  tau0 x' + x = A(1-kk) u
    x = 0;  y = zeros(size(t));  dt = t(2)-t(1);
    for i = 1:length(t)
        x    = x + (A*(1-kk)*u(i) - x)*dt/tau0;
        y(i) = A*kk*u(i) + x;
    end
    plot(t/T,y,sty{n},'LineWidth',1.2);
end
grid on
axis([0 2 -0.3 0.3])
xlabel('$t/T$')
ylabel('$V_s$ [V]')
legend('under','correct','over','Location','SouthEast')
save_fig(1,'probe_compensation',8.4,5.0);

% error of an uncompensated probe: 1 dB departure from the dc ratio
f    = logspace(2,8,2000);
Cp   = 0.45*Cp_ok;
tau0 = tau0_of(Cp);
H    = A*(1+1i*2*pi*f*Rp*Cp)./(1+1i*2*pi*f*tau0);
dB   = 20*log10(abs(H)/A);
i1   = find(abs(dB) > 1, 1);
fprintf('1 dB error above %.1f kHz\n', f(i1)/1e3);
