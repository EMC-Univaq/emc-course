function drive_emc
%DRIVE_EMC  Every number and every figure of the chapter on drive EMC.
%
%   DRIVE_EMC recomputes, from the geometry and the ratings alone, all the
%   quantities quoted in the chapter "EMC of variable-speed drives": the
%   common-mode voltage of a two-level bridge and its spectral envelope, the
%   per-unit-length parameters and the modal impedances of a screened
%   four-core motor cable, the overvoltage at the motor terminals, the
%   common-mode current in both the surge and the capacitive regime, the
%   bearing voltage ratio and the shaft voltage, the inductance of a pigtail
%   termination, and the disturbance voltage at the line terminals compared
%   with the limits of IEC 61800-3.
%
%   The case is an 11 kW, four-pole, 400 V machine (rated current 21 A) fed
%   through 30 m of screened 4 mm^2 four-core cable by a two-level converter
%   with a 4 kHz carrier.
%
%   Runs under Octave and under Matlab. Figures use the LaTeX interpreter.

    % ---------------------------------------------------------------- data
    mu0 = 4*pi*1e-7;  eps0 = 8.8541878128e-12;  c0 = 2.99792458e8;
    S    = 4e-6;              % core cross section            [m^2]
    tins = 0.7e-3;            % insulation wall               [m]
    epsr = 3.0;               % effective permittivity
    Vdc  = 560;               % DC link                       [V]
    fsw  = 4e3;               % carrier                       [Hz]
    trS  = 100e-9;            % rise time, silicon IGBT       [s]
    trW  = 20e-9;             % rise time, wide bandgap       [s]
    ell  = 30;                % cable length                  [m]
    Zm   = 1000;              % motor surge impedance         [ohm]
    Cwf  = 5e-9;              % winding to frame              [F]
    Cwr  = 60e-12;            % winding to rotor              [F]
    Crf  = 1.1e-9;            % rotor to frame (air gap)      [F]
    Cb   = 200e-12;           % one bearing                   [F]
    Irat = 21;                % rated motor current           [A]
    Zamn = 50/3;              % AMN seen by the common mode   [ohm]

    % ------------------------------------------------- cable: geometry
    a   = sqrt(S/pi);                 % conductor radius
    ri  = a + tins;                   % insulated core radius
    d   = ri*sqrt(2);                 % axis to core axis, square lay-up
    b   = ri*(1+sqrt(2)) + 0.5e-3;    % inner radius of the screen
    req = (3*a*d^2)^(1/3);            % equivalent radius of three cores
    s   = 2*ri;                       % spacing of two adjacent cores

    Lcm = mu0/(2*pi)*log(b/req);          Ccm = 2*pi*eps0*epsr/log(b/req);
    Ldm = mu0/pi*acosh(s/(2*a));          Cdm = pi*eps0*epsr/acosh(s/(2*a));
    Zcm = sqrt(Lcm/Ccm);  Zdm = sqrt(Ldm/Cdm);  v = 1/sqrt(Lcm*Ccm);

    pr('CABLE');
    fprintf('  a = %.3f mm, r_i = %.3f mm, d = %.3f mm, b = %.3f mm\n',...
            1e3*[a ri d b]);
    fprintf('  r_eq = %.3f mm\n', 1e3*req);
    fprintf('  L_cm = %.4f uH/m   C_cm = %.1f pF/m   Z_cm = %.1f ohm\n',...
            1e6*Lcm, 1e12*Ccm, Zcm);
    fprintf('  L_dm = %.4f uH/m   C_dm = %.1f pF/m   Z_dm = %.1f ohm\n',...
            1e6*Ldm, 1e12*Cdm, Zdm);
    fprintf('  v = %.3e m/s = %.3f c   (check: 1/sqrt(Ldm*Cdm) = %.3e)\n',...
            v, v/c0, 1/sqrt(Ldm*Cdm));

    % --------------------------------------------- source and overvoltage
    dv = Vdc/3;
    pr('SOURCE');
    fprintf('  step of v_cm = V_dc/3 = %.1f V, extremes +-%.0f V\n', dv, Vdc/2);
    for tr = [trS trW]
        fprintf('  tau_r = %3.0f ns: dv/dt = %5.2f kV/us, 1/(pi tau_r) = %5.2f MHz\n',...
                1e9*tr, dv/tr/1e9, 1/(pi*tr)/1e6);
    end
    G = (Zm-round(Zdm))/(Zm+round(Zdm));   % Z_dm rounded to the ohm, as in the notes
    pr('TERMINAL OVERVOLTAGE');
    fprintf('  Gamma = %.3f, saturated peak = %.3f V_dc = %.0f V\n',...
            G, 1+G, (1+G)*Vdc);
    for tr = [trS trW]
        fprintf('  tau_r = %3.0f ns: l_crit = v tau_r/2 = %.2f m\n', 1e9*tr, v*tr/2);
    end
    % below the critical length: exact peak for a linear edge and an ideal source
    for Lx = [5 30 50]
        fprintf('  %2d m, tau_r = %.0f ns: peak = %.0f V = %.2f V_dc\n', Lx, 1e9*trS, ...
                motor_peak(Lx,trS,v,G,Vdc), motor_peak(Lx,trS,v,G,Vdc)/Vdc);
    end
    fprintf('  half and one third of l_crit: %.2f and %.2f V_dc\n', ...
            motor_peak(v*trS/4,trS,v,G,Vdc)/Vdc, motor_peak(v*trS/6,trS,v,G,Vdc)/Vdc);
    fprintf('  (linear interpolation at 5 m: %.0f V, on the safe side)\n', ...
            (1+G*2*5/(v*trS))*Vdc);

    % ------------------------------------------------ common-mode current
    pr('COMMON-MODE CURRENT');
    fprintf('  one-way transit of %d m = %.0f ns\n', ell, ell/v*1e9);
    fprintf('  surge regime  : dv/Z_cm                = %.2f A  (%.1f%% of I_rated)\n',...
            dv/Zcm, 100*dv/Zcm/Irat);
    for tr = [trS trW]
        icap = (Ccm*ell+Cwf)*dv/tr;
        fprintf('  lumped (tau_r = %3.0f ns): C dv/dt     = %6.1f A  -> wrong by %.1f dB\n',...
                1e9*tr, icap, 20*log10(icap/(dv/Zcm)));
    end
    % first worked case: the edge against the round trip
    for Lx = [5 30 50]
        fprintf('  round trip of %2d m = %.0f ns\n', ...
                Lx, 2*Lx/v*1e9);
    end
    % 5 m is electrically short (2l/v < tau_r): lumped
    Ls = 5;  Cs = Ccm*Ls + Cwf;
    fprintf('  %d m, lumped: %.2f nF,', Ls, 1e9*Cs);
    fprintf(' C dv/dt = %.1f A\n', Cs*dv/trS);
    % the same 5 m as a line closed on C_wf, linear edge,
    % ideal source: current at the end of the edge, when
    % one reflection has returned (2l/v < tau_r < 4l/v)
    tq = trS - 2*Ls/v;  tc = Zcm*Cwf;
    br = tq/trS - 2*tc/trS*(1 - exp(-tq/tc));
    fprintf('  %d m, line: L = %.2f uH,', Ls, 1e6*Lcm*Ls);
    fprintf(' %.1f A at the end\n', dv/Zcm*(1 - 2*br));
    Cuns = 2*pi*eps0/log(2*0.03/req);
    fprintf('  unscreened cable on a tray: %.1f pF/m, screening costs %.1f dB\n',...
            1e12*Cuns, 20*log10(Ccm/Cuns));

    % ------------------------------------------------------- bearings
    BVR = Cwr/(Cwr+Crf+2*Cb);
    pr('BEARINGS');
    fprintf('  BVR = %.2f %%, v_shaft = %.1f V at V_dc = %.0f V\n', 100*BVR, BVR*Vdc/2, Vdc);
    fprintf('  BVR = %.2f %% with one bearing insulated -> v_shaft = %.1f V (worse)\n',...
            100*Cwr/(Cwr+Crf+Cb), Cwr/(Cwr+Crf+Cb)*Vdc/2);
    fprintf('  breakdown of a 0.5 um film at 15 V/um = %.1f V\n', 7.5);
    fprintf('  1 mH choke at f_sw = %.0f kHz: %.0f ohm against %.0f ohm of C_wf\n',...
            fsw/1e3, 2*pi*fsw*1e-3, 1/(2*pi*fsw*Cwf));

    % ------------------------------------------------------ termination
    Lp  = @(lp,ap) mu0*lp/(2*pi)*(log(2*lp/ap)-1);
    L36 = 0.5e-9;  MT = 1e-9;
    pr('SCREEN TERMINATION');
    fprintf('  pigtail 10 cm, 1 mm wire: %.1f nH (%.2f nH/mm)\n', 1e9*Lp(0.10,0.5e-3),...
            1e9*Lp(0.10,0.5e-3)/100);
    fprintf('  against a 360 deg gland : %.1f dB at every frequency\n',...
            20*log10(Lp(0.10,0.5e-3)/L36));
    fprintf('  against %d m of braid   : %.1f dB (braid = %.0f nH of transfer inductance)\n',...
            ell, 20*log10(Lp(0.10,0.5e-3)/(MT*ell)), 1e9*MT*ell);
    fprintf('  at 10 MHz with %.1f A: pigtail %.0f V, gland %.2f V\n',...
            dv/Zcm, 2*pi*1e7*Lp(0.10,0.5e-3)*dv/Zcm, 2*pi*1e7*L36*dv/Zcm);

    % ------------------------------------------- emission and the limits
    f = logspace(log10(0.15e6), log10(30e6), 1400);
    pr('EMISSION');
    for tr = [trS trW]
        V = cm_envelope(f, Vdc, fsw, tr);
        I = V./abs(Zamn + cm_zin(f, Zcm, v, ell, Cwf));
        if tr == trS, VamnS = I*Zamn; else, VamnW = I*Zamn; end
    end
    f0 = [0.15e6 0.5e6 1e6];
    for k = 1:numel(f0)
        [~,i] = min(abs(f-f0(k)));
        fprintf('  %5.2f MHz: %6.1f dBuV, above C3 by %5.1f dB, above C1 by %5.1f dB\n',...
                f(i)/1e6, db(VamnS(i)), db(VamnS(i))-limit_C3(f(i)),...
                db(VamnS(i))-limit_C1(f(i)));
    end
    fprintf('  cable closed on C_wf: resonances spaced by v/2l = %.2f MHz (v/4l = %.2f MHz if open)\n', v/(2*ell)/1e6, v/(4*ell)/1e6);
    Z150 = Zamn + cm_zin(0.15e6, Zcm, v, ell, Cwf);   % complex, not its modulus
    for L = [1e-3 2e-3 5e-3]
        fprintf('  choke %.0f mH at 150 kHz: IL = %.1f dB\n', 1e3*L,...
                20*log10(abs(Z150 + 1i*2*pi*0.15e6*L)/abs(Z150)));
    end
    fprintf('  |50/3 + Z_in| at 150 kHz = %.1f ohm\n', abs(Z150));

    % ------------------------------------------------------------ figures
    figs(f, VamnS, VamnW, Vdc, fsw, trS, trW, v, G, Zcm, ell, BVR);
end
% ======================================================================
function V = cm_envelope(f, Vdc, fsw, tr)
% Asymptotic envelope of the common-mode staircase, treated as a trapezoidal
% train of amplitude V_dc/3, repetition 3*fsw and duty 1/2.
    A = Vdc/3;  fp = 3*fsw;  T = 1/fp;  tau = T/2;
    V = 2*A*(tau/T).*min(1,1./(pi*tau*f)).*min(1,1./(pi*tr*f));
end
function Z = cm_zin(f, Zcm, v, ell, Cwf)
% Input impedance of the common mode of the cable closed on C_wf.
    w  = 2*pi*f;  ZL = 1./(1i*w*Cwf);  t = tan(w/v*ell);
    Z  = Zcm*(ZL + 1i*Zcm*t)./(Zcm + 1i*ZL.*t);
end
function y = db(x), y = 20*log10(x/1e-6); end
function L = limit_C1(f)
    fM = f/1e6;
    if fM < 0.5,  L = 66 - 10*log10(fM/0.15)/log10(0.5/0.15);
    elseif fM <= 5, L = 56; else, L = 60; end
end
function L = limit_C3(f)
    fM = f/1e6;
    if fM < 0.5, L = 100; elseif fM <= 5, L = 86;
    else, L = 90 - 17*log10(fM/5)/log10(6); end
end
function p = motor_peak(L, tr, v, G, Vdc)
%MOTOR_PEAK  Largest voltage at the motor for an edge that rises linearly in tr.
%   The converter is an ideal voltage source (reflection coefficient -1) and
%   the motor reflects with G: the voltage at the motor is the sum of the
%   arrivals (1+G)*(-G)^k*vs(t-(2k+1)*TD). It is piecewise linear in time, so
%   its maximum is at one of the instants at which a ramp begins or ends.
%   The sum is truncated at 200 arrivals, enough for any length above l_crit/200.
    K = 200;  k = 0:K-1;  w = (-G).^k;
    p = zeros(size(L));
    for n = 1:numel(L)
        ta = (2*k+1)*L(n)/v;                   % arrivals at the motor
        t  = [ta, ta+tr];                      % candidate instants
        r  = bsxfun(@minus, t(:), ta)/tr;      % progress of every ramp
        r  = min(max(r,0),1);
        p(n) = (1+G)*Vdc*max(r*w(:));
    end
end
function pr(s), fprintf('\n--- %s %s\n', s, repmat('-',1,max(0,56-numel(s)))); end
% ======================================================================
function figs(f, VS, VW, Vdc, fsw, trS, trW, v, G, Zcm, ell, BVR)
    set(0,'defaulttextinterpreter','latex');
    set(0,'defaultaxesticklabelinterpreter','latex');
    try, set(0,'defaultlegendinterpreter','latex'); catch, end

    figure(1); clf
    fe = logspace(4,8,600);
    semilogx(fe/1e6, db(cm_envelope(fe,Vdc,fsw,trS)), 'k-', 'linewidth',1.2); hold on
    semilogx(fe/1e6, db(cm_envelope(fe,Vdc,fsw,trW)), 'k--','linewidth',1.2);
    grid on; xlabel('$f$ [MHz]','fontsize',12);
    ylabel('envelope of $v_{cm}$ [dB$\mu$V]','fontsize',12);
    legend({'$\tau_r=100$ ns','$\tau_r=20$ ns'},'location','southwest');
    set(gca,'fontsize',12);

    figure(2); clf
    L = logspace(log10(0.2),log10(60),1500);
    semilogx(L,motor_peak(L,trS,v,G,Vdc),'k-','linewidth',1.2); hold on
    semilogx(L,motor_peak(L,trW,v,G,Vdc),'k--','linewidth',1.2);
    grid on; xlabel('cable length $\ell$ [m]','fontsize',12);
    ylabel('peak at the motor [V]','fontsize',12);
    legend({'$\tau_r=100$ ns','$\tau_r=20$ ns'},'location','east');
    set(gca,'fontsize',12); xlim([0.2 60]); ylim([500 1150]);

    figure(3); clf
    semilogx(f/1e6, db(VS), 'k-','linewidth',1.2); hold on
    semilogx(f/1e6, db(VW), 'k-','linewidth',0.5);
    fl = [0.15 0.5 0.5 5 5 30];
    semilogx(fl,[66 56 56 56 60 60],'k--');
    semilogx(fl,[79 79 73 73 73 73],'k:');
    semilogx(fl,[100 100 86 86 90 73],'k-.');
    grid on; xlabel('$f$ [MHz]','fontsize',12);
    ylabel('$V_{AMN}$ [dB$\mu$V]','fontsize',12); ylim([50 145]);
    legend({'estimate','$\tau_r=20$ ns','C1','C2','C3, $I\le100$ A'},...
           'location','southwest');
    set(gca,'fontsize',12);

    figure(4); clf
    Vd = linspace(300,1200,200);
    plot(Vd,0.02*Vd/2,'k:', Vd,BVR*Vd/2,'k-', Vd,0.08*Vd/2,'k--','linewidth',1.2);
    hold on; plot([300 1200],[7.5 7.5],'color',[.5 .5 .5]);
    grid on; xlabel('$V_{dc}$ [V]','fontsize',12);
    ylabel('shaft voltage $v_{sh}$ [V]','fontsize',12);
    legend({'BVR $=2\%$',sprintf('BVR $=%.2f\\%%$',100*BVR),'BVR $=8\%$'},...
           'location','northwest');
    set(gca,'fontsize',12);
end
