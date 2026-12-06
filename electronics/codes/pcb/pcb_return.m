% pcb_return.m
% Chapter "PCB Design for EMC: Return Paths and Stack-up" (EMC of Electronic Systems).
% Return current of a thin land on its reference planes (microstrip and symmetric
% stripline), coupling between two lands, and the numerical tables of the chapter.
% Notation of the notes: h height above the nearest plane, s separation of the lands,
% d distance between the planes of a plane pair, r_v radius of a via.
% All text in the figures uses the LaTeX interpreter.
clear; close all; clc;
set(groot,'defaultTextInterpreter','latex','defaultAxesTickLabelInterpreter','latex', ...
          'defaultLegendInterpreter','latex');
mu0 = 4e-7*pi;  c0 = 299792458;  eps0 = 8.854e-12;

%% 1. Return-current density and cumulative fraction (Fig. "return")
x  = linspace(-8,8,801);                 % x/h
Jm = 1./(1+x.^2);                        % microstrip, normalized to J(0)
Js = 1./cosh(pi*x/2);                    % symmetric stripline, b = 2h
xc = linspace(0,12,601);
Fm = 2/pi*atan(xc);                      % microstrip, fraction within +-x
Fs = 4/pi*atan(tanh(pi*xc/4));           % symmetric stripline
figure('Color','w');
subplot(2,1,1);
plot(x,Jm,'b-',x,Js,'r--','LineWidth',1.3); grid on;
xlabel('$x/h$'); ylabel('$J(x)/J(0)$');
legend('microstrip','symmetric stripline','Location','northeast');
subplot(2,1,2);
plot(xc,100*Fm,'b-',xc,100*Fs,'r--','LineWidth',1.3); grid on;
xlabel('$x/h$'); ylabel('return within $\pm x$ [\%]');
legend('microstrip','symmetric stripline','Location','southeast');

%% 2. Half-width containing a given fraction of the return (Table "widths")
p  = [0.5 0.8 0.9 0.95 0.99];
xm = tan(pi*p/2);                        % microstrip
xs = 4/pi*atanh(tan(pi*p/4));            % symmetric stripline
fprintf('\nfraction   microstrip x/h   stripline x/h\n');
fprintf('  %4.0f %%      %7.2f          %6.2f\n',[100*p; xm; xs]);

%% 3. Example: the same pair of lands on three boards
s  = 1e-3;                               % separation of the lands [m]
h  = [1.5e-3 0.2e-3 0.2e-3];             % two layers, outer layer, inner layer
w90 = 2*[xm(3)*h(1) xm(3)*h(2) xs(3)*h(3)];
lm  = [mu0/(4*pi)*log(1+4*h(1:2).^2/s^2), mu0/(2*pi)*log(coth(pi*s/(4*h(3))))];
fprintf('\nExample (three boards)\n');
fprintf('width of the strip with 90 %% of the return [mm]: %6.2f %6.2f %6.2f\n',w90*1e3);
fprintf('mutual inductance [nH/cm]:                       %6.3f %6.3f %6.4f\n',lm*1e9*1e-2);
fprintf('relative to two layers [dB]:                     %6.1f %6.1f %6.1f\n',20*log10(lm/lm(1)));

%% 4. Example: a clock that crosses a slot
f    = [50 150 250]*1e6;                 % harmonics [Hz]
ID   = [8.97 2.89 1.62]*1e-3;            % r.m.s. harmonics of the clock current [A]
ls   = 20e-3;  rd = 0.5e-3;              % slot length, equivalent radius of the detour [m]
lc   = 1;  ZCM = 150;  r = 3;            % cable length [m], CM impedance [ohm], distance [m]
LC   = 1.5e-9;                           % capacitor across the slot [H]
lim  = [40 40 47];                       % CISPR 32 class B at 3 m [dBuV/m]
Ld   = mu0*ls/(2*pi)*(log(2*ls/rd)-3/4);
Leq  = Ld*LC/(Ld+LC);
fprintf('\nExample (slot): L_d = %.1f nH, L_eq = %.2f nH\n',Ld*1e9,Leq*1e9);
for L = [Ld Leq]
    Vs = 2*pi*f*L.*ID;  IC = Vs/ZCM;  E = 60*pi*lc./(r*c0./f).*IC;
    EdB = 20*log10(E*1e6);
    fprintf(' f [MHz]  wL [ohm]  Vs [mV]  IC [uA]  E [dBuV/m]  excess [dB]\n');
    fprintf(' %6.0f  %8.2f  %7.1f  %7.1f  %9.1f  %10.1f\n', ...
            [f/1e6; 2*pi*f*L; Vs*1e3; IC*1e6; EdB; EdB-lim]);
end

%% 5. Change of reference plane: inductance of the transition (Table "via")
d  = 1e-3;  rv = 0.15e-3;  sv = [1 2.5 5 10 25]*1e-3;
fprintf('\ns [mm]:              %6.1f %6.1f %6.1f %6.1f %6.1f\n',sv*1e3);
fprintf('one return via [nH]: %6.2f %6.2f %6.2f %6.2f %6.2f\n',mu0*d/pi*log(sv/rv)*1e9);
fprintf('ring of vias  [nH]:  %6.2f %6.2f %6.2f %6.2f %6.2f\n',mu0*d/(2*pi)*log(sv/rv)*1e9);

%% 6. Pitch of the stitching vias (Table "stitch")
er = 4.4;  fmax = [0.1 0.3 1 3 6]*1e9;
lam = c0./(fmax*sqrt(er));
fprintf('\nfmax [GHz]  tr [ps]  lambda [mm]  lambda/20 [mm]\n');
fprintf(' %7.1f  %7.0f  %10.1f  %10.1f\n',[fmax/1e9; 1e12./(pi*fmax); lam*1e3; lam*1e3/20]);

%% 7. Plane pair: capacitance, resonances and quality factor (Example "cavity")
dd = [1.0 0.2 0.1]*1e-3;
fprintf('\nd [mm]: %5.1f %5.1f %5.1f   C'' [pF/cm^2]: %5.1f %5.1f %5.1f   20d [mm]: %4.0f %4.0f %4.0f\n', ...
        dd*1e3, eps0*er./dd*1e12*1e-4, 20*dd*1e3);
ab = 0.16;  bb = 0.10;  tand = 0.02;  sigma = 5.8e7;
mn = [1 0; 0 1; 1 1; 2 0];
fmn = c0/(2*sqrt(er))*sqrt((mn(:,1)/ab).^2+(mn(:,2)/bb).^2);
fprintf('mode (%d,%d): %7.1f MHz\n',[mn fmn/1e6].');
ds = 1/sqrt(pi*fmn(1)*mu0*sigma);
for dq = [1.0 0.1]*1e-3
    Q = 1/(tand+ds/dq);
    fprintf('d = %.1f mm: delta_s/d = %.4f, Q = %.0f, bandwidth = %.1f MHz\n', ...
            dq*1e3, ds/dq, Q, fmn(1)/Q/1e6);
end
