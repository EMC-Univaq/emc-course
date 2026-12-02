% pq_supraharmonics.m
%
% The band from 2 to 150 kHz (chapter on low-frequency disturbances,
% Section on supraharmonics):
%
%  (1) the coordination of levels between 9 and 150 kHz: compatibility
%      level of IEC 61000-2-2 (differential mode, quasi-peak, 200 Hz),
%      emission limit of IEC 61000-6-3:2026 at the a.c. port (V-AMN,
%      quasi-peak) and test levels 2 and 3 of IEC 61000-4-19 (differential,
%      open circuit), all in dB(uV);
%  (2) the amplification of a supraharmonic voltage along a low-voltage
%      cable that ends on the input capacitors of electronic loads: a
%      series R-L for 62 m of cable (0.3 uH/m and 1.2 mohm/m at these
%      frequencies, phase and neutral together) and a shunt C chosen to
%      resonate at 10 kHz, without and with 6.3 ohm of resistive load in
%      parallel. The values are illustrative: they reproduce the order of
%      magnitude of the case reported in IEC TR 61000-2-15:2023, 5.2.
%
% Prints the levels at a few frequencies and the transfer ratio, and draws
% both.

clear;  close all
if exist('fig_style', 'file'), fig_style; end
loglin = @(f, f1, f2, v1, v2) v1 + (v2 - v1)*log10(f/f1)/log10(f2/f1);

% ---------------------------------------------------------------- (1)
f = logspace(log10(9), log10(150), 300);            % kHz
CL = zeros(size(f));  EM = CL;  I2 = CL;  I3 = CL;
for k = 1:numel(f)
    x = f(k);
    if x <= 30,     CL(k) = loglin(x, 9, 30, 129.5, 122);
    elseif x < 50,  CL(k) = loglin(x, 30, 50, 122, 119);
    else,           CL(k) = loglin(x, 50, 150, 113, 89);
    end
    if x < 50, EM(k) = loglin(x, 9, 50, 120.5, 110);
    else,      EM(k) = loglin(x, 50, 150, 104, 80);
    end
    lv = [3 0.6; 12 2.4];
    for q = 1:2
        if x < 95, V = 10^loglin(x, 9, 95, log10(lv(q,1)), log10(lv(q,2)));
        else,      V = lv(q,2);
        end
        if q == 1, I2(k) = 20*log10(V*1e6); else, I3(k) = 20*log10(V*1e6); end
    end
end
fprintf('\n   f [kHz]   compatibility   emission limit   difference   test level 2   test level 3  [dB(uV)]\n');
for x = [9 10 20 30 49 51 100 150]
    [~, k] = min(abs(f - x));
    fprintf('   %6.2f       %6.1f          %6.1f          %5.1f          %6.1f         %6.1f\n', ...
        f(k), CL(k), EM(k), CL(k) - EM(k), I2(k), I3(k));
end
fprintf('   (at 10 kHz the compatibility level is %.2f V)\n', 10^(loglin(10, 9, 30, 129.5, 122)/20)/1e6);
figure(1);
semilogx(f, CL, 'k-', f, EM, 'k--', f, I2, 'Color', [0.5 0.5 0.5]);  hold on
semilogx(f, I3, ':', 'Color', [0.5 0.5 0.5]);
xlabel('$f$ [kHz]');  ylabel('dB($\mu$V)');  grid on
legend('compatibility level, IEC 61000-2-2', 'emission limit, IEC 61000-6-3', ...
       'test level 2, IEC 61000-4-19', 'test level 3');
if exist('save_fig', 'file'), save_fig(1, 'pq_supra_levels', 16, 9); end

% ---------------------------------------------------------------- (2)
L = 62*0.3e-6;  R = 62*1.2e-3;  f0 = 10e3;  C = 1/((2*pi*f0)^2*L);
fh = logspace(log10(2e3), log10(150e3), 500);  s = 1i*2*pi*fh;
fprintf('\nCable: L = %.1f uH, R = %.0f mohm; C = %.1f uF resonates at %.0f kHz; Z0 = %.2f ohm\n', ...
    1e6*L, 1e3*R, 1e6*C, f0/1e3, sqrt(L/C));
figure(2);
Rp = [Inf 6.3];
for q = 1:2
    Zc = 1./(s*C + 1/Rp(q));
    H  = Zc./(R + s*L + Zc);
    [m, k] = max(abs(H));
    fprintf('  load in parallel %5.1f ohm: transfer ratio %.1f at %.1f kHz, %.2f at 30 kHz\n', ...
        Rp(q), m, fh(k)/1e3, abs(H(find(fh >= 30e3, 1))));
    loglog(fh/1e3, abs(H), 'Color', (q-1)*[0.5 0.5 0.5]);  hold on
end
xlabel('$f$ [kHz]');  ylabel('$|U_{JB}/U_{BB}|$');  grid on
legend('cable alone', '6.3 $\Omega$ of load');
if exist('save_fig', 'file'), save_fig(2, 'pq_supra_cable', 16, 8); end
