% pq_substation.m
%
% Voltage distortion at the LV busbar of a 630 kVA MV/LV substation that feeds
% 200 kW of six-pulse drives and 250 kW of other loads, with and without a
% 200 kvar power-factor correction bank, plain or detuned (chapter on
% low-frequency disturbances of power systems, Section on propagation).
%
%   transformer 630 kVA, 20/0.4 kV, uk = 6 %, load losses 6.5 kW
%   MV network 500 MVA short-circuit power (reactive)
%   drives: harmonic currents from pq_bridge6, without and with 3 % reactor
%   other loads: 250 kW, represented by a resistance at every frequency
%   capacitor bank: 200 kvar at 400 V, plain or with a p = 7 % reactor
%
% The drives are treated as harmonic current sources, independent of the
% voltage they produce. The script prints the network impedance and the
% short-circuit power at the busbar, the resonant orders, the harmonic
% voltages, the THD of the voltage and the r.m.s. current of the plain bank,
% and draws |Z(f)| seen from the busbar for the three arrangements.
%
% Requires: pq_bridge6.m, pq_harmonics.m, fig_style.m, save_fig.m (optional).

clear;  close all
if exist('fig_style', 'file'), fig_style; end
f = 50;  w = 2*pi*f;  U = 400;  Uph = U/sqrt(3);

% --------------------------------------------------------------- network
Sn = 630e3;  uk = 0.06;  Pk = 6.5e3;  SkMV = 500e6;
ZT = uk*U^2/Sn;  RT = Pk*U^2/Sn^2;  XT = sqrt(ZT^2 - RT^2);  XMV = U^2/SkMV;
Rn = RT;  Xn = XT + XMV;  Sk = U^2/abs(Rn + 1i*Xn);
fprintf('\nTransformer: ZT = %.2f mohm, RT = %.2f, XT = %.2f; MV network X = %.2f mohm\n', ...
    1e3*[ZT RT XT XMV]);
fprintf('Busbar: Rn + jXn = %.2f + j%.2f mohm, X/R = %.1f, Sk = %.2f MVA\n', ...
    1e3*Rn, 1e3*Xn, Xn/Rn, Sk/1e6);

% ----------------------------------------------------------------- loads
RL  = Uph^2/(250e3/3);                 % other loads, per phase (star)
Qc  = 200e3;  XC1 = Uph^2/(Qc/3);      % plain bank: reactance at 50 Hz
p   = 0.07;   XCd = XC1/(1-p);  Xr = p*XCd;   % detuned bank, same 200 kvar
fprintf('Plain bank: h_r = sqrt(Sk/Qc) = %.2f; with steps of 50 kvar:', sqrt(Sk/Qc));
fprintf(' %.1f', sqrt(Sk./(50e3*(1:4))));  fprintf('\n');
fprintf('Detuned bank: tuned at h_s = %.2f (%.0f Hz), parallel resonance at h = %.2f;\n', ...
    1/sqrt(p), 50/sqrt(p), sqrt(XCd/(Xn + Xr)));
fprintf('  capacitor voltage %.3f x Uph at 50 Hz, Lr = %.0f uH, C = %.0f uF per phase (star)\n', ...
    1/(1-p), 1e6*Xr/w, 1e6/(w*XCd));
Zbus = @(h, cs) 1./(1./(Rn + 1i*h*Xn) + 1/RL + (cs==2).*(1i*h/XC1) ...
                 + (cs==3)./(1i*h*Xr - 1i*XCd./h));

% ------------------------------------------------------ drive harmonics
P = 200e3;  I1n = P/(sqrt(3)*U*0.95);  Lr = 0.03*Uph/I1n/w;
Ih = zeros(40, 2);
for d = 1:2
    ia = pq_bridge6(U, f, P, 15e-3, Xn/w + (d-1)*Lr, Rn);
    Ih(:,d) = pq_harmonics(ia);
end
names = {'no bank', 'plain 200 kvar', 'detuned 7 %'};
dnames = {'drives without reactor', 'drives with 3 % reactor'};
h = (2:40)';
for d = 1:2
    fprintf('\n%s (I1 = %.0f A, I5 = %.0f A, I7 = %.0f A)\n', dnames{d}, Ih(1,d), Ih(5,d), Ih(7,d));
    S1 = sqrt(3)*U*Ih(1,d);
    fprintf('  estimate u_h = h i_h S1/Sk: u5 = %.2f %%, u7 = %.2f %%\n', ...
        100*5*Ih(5,d)/Ih(1,d)*S1/Sk, 100*7*Ih(7,d)/Ih(1,d)*S1/Sk);
    for cs = 1:3
        uh = 100*abs(Zbus(h, cs)).*Ih(h,d)/Uph;
        fprintf('  %-15s THD = %5.2f %%   u5 = %5.2f   u7 = %5.2f   u11 = %4.2f   u13 = %4.2f %%', ...
            names{cs}, sqrt(sum(uh.^2)), uh(4), uh(6), uh(10), uh(12));
        if cs == 2
            fprintf('   I_C/I_C1 = %.2f', sqrt(1 + sum((h.*uh/100).^2)));
        end
        fprintf('\n');
    end
end

% ------------------------------------------------------- figure: |Z(f)|
hs = logspace(0, log10(40), 400);
figure(1);
loglog(50*hs, 1e3*abs(Zbus(hs,1)), 'k-', 50*hs, 1e3*abs(Zbus(hs,2)), 'k--', ...
       50*hs, 1e3*abs(Zbus(hs,3)), 'Color', [0.5 0.5 0.5]);
xlabel('$f$ [Hz]');  ylabel('$|Z|$ [m$\Omega$]');  grid on
legend(names, 'Location', 'northwest');
if exist('save_fig', 'file'), save_fig(1, 'pq_substation', 16, 9); end
