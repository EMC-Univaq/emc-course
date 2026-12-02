% pq_limits.m
%
% The harmonic limits of IEC 61000-3-2 and IEC 61000-3-12 applied to the
% rectifiers of the chapter on low-frequency disturbances (Section on
% limits):
%
%  (1) the 200 W single-phase bridge of pq_rectifiers.m, with the reference
%      impedance and with 3 mH more, against the limits of Class A (absolute
%      currents, Table 1 of IEC 61000-3-2) and of Class D (mA/W, Table 3,
%      capped by Class A);
%  (2) a 22 kW six-pulse drive with a 1.65 mF DC link and a 3 % line reactor,
%      fed from a supply with R_sce = 250, against Tables 3 and 4 of
%      IEC 61000-3-12; the script finds the minimum R_sce for which the drive
%      complies with each table, the phase angle of the fifth harmonic that
%      decides whether Table 4 may be used, and the short-circuit power that
%      the point of connection must then offer.
%
% Requires: pq_rect1.m, pq_bridge6.m, pq_harmonics.m.

clear;  close all
if exist('fig_style', 'file'), fig_style; end
f = 50;  w = 2*pi*f;

% ------------------------------------------------- (1) IEC 61000-3-2
U = 230;  P = 200;  C = 220e-6;  Rs = 0.4;  Ls0 = 0.25/w;
hA = [3 5 7 9 11 13];  vA = [2.30 1.14 0.77 0.40 0.33 0.21];
hD = [3 5 7 9 11];     vD = [3.4 1.9 1.0 0.5 0.35];        % mA/W
h  = 3:2:39;
limA = 0.15*15./h;  [~, ia] = ismember(hA, h);  limA(ia) = vA;
limD = 3.85./h;     [~, id] = ismember(hD, h);  limD(id) = vD;
limD = min(limD*P/1000, limA);
fprintf('\nIEC 61000-3-2, %g W single-phase bridge\n', P);
fprintf('   h   Class A   Class D    I_h (ref. imp.)   I_h (+3 mH)   [A]\n');
Ih = zeros(40, 2);
for c = 1:2
    i = pq_rect1(U, f, P, C, Rs, Ls0 + (c-1)*3e-3);
    Ih(:,c) = pq_harmonics(i);
end
for k = 1:numel(h)
    fprintf('  %2d   %6.3f    %6.3f    %6.3f (%4.2f, %4.2f)   %6.3f (%4.2f, %4.2f)\n', h(k), ...
        limA(k), limD(k), Ih(h(k),1), Ih(h(k),1)/limA(k), Ih(h(k),1)/limD(k), ...
        Ih(h(k),2), Ih(h(k),2)/limA(k), Ih(h(k),2)/limD(k));
end
fprintf('  (in brackets: ratio to the Class A and to the Class D limit)\n');
fprintf('  harmonic current per watt, h = 3 5 7 9 11 [mA/W]:');
fprintf(' %.2f', 1000*Ih(hD,1)/P);  fprintf('\n');

figure(1);
semilogy(h, Ih(h,1), 'ko', h, Ih(h,2), 'k^', h, limA, 'k-', h, limD, 'k--');
xlabel('$h$');  ylabel('$I_h$ [A]');  grid on
legend('reference impedance', '+ 3 mH', 'Class A', 'Class D, 200 W');
if exist('save_fig', 'file'), save_fig(1, 'pq_limits_32', 16, 9); end

% ------------------------------------------------ (2) IEC 61000-3-12
U = 400;  Uph = U/sqrt(3);  P = 22e3;
Iequ = P/(sqrt(3)*U*0.93);  Sequ = sqrt(3)*U*Iequ;          % rated
Lr   = 0.03*Uph/Iequ/w;                                      % 3 % reactor
Ls   = U^2/(250*Sequ)/w;                                     % supply, R_sce = 250
[ia, ~, t] = pq_bridge6(U, f, P, 1.65e-3, Lr + Ls, 0);
[Ih, ~, Iref] = pq_harmonics(ia);
X   = fft(ia)/numel(ia)*2;  Xu = fft(sin(w*t))/numel(t)*2;
phi5 = mod(rad2deg(angle(X(6)) - 5*angle(Xu(2))), 360);
r   = 100*Ih/Iref;
THC = 100*sqrt(sum(Ih(2:40).^2))/Iref;
PWHC = 100*sqrt(sum((14:40)'.*Ih(14:40).^2))/Iref;
fprintf('\nIEC 61000-3-12, %g kW drive, 3 %% reactor (%.0f uH), I_equ = %.1f A, S_equ = %.1f kVA\n', ...
    P/1e3, 1e6*Lr, Iequ, Sequ/1e3);
fprintf('  I_ref = %.2f A; I5 %.1f, I7 %.1f, I11 %.1f, I13 %.1f, THC %.1f, PWHC %.1f %% of I_ref\n', ...
    Iref, r(5), r(7), r(11), r(13), THC, PWHC);
fprintf('  phase of I5 relative to the fundamental voltage: %.0f deg\n', phi5);
Rs3 = [33 66 120 250 350];
T3 = [10.7 14 19 31 40; 7.2 9 12 20 25; 3.1 5 7 12 15; 2 3 4 7 10; 13 16 22 37 48; 22 25 28 38 46];
Rs4 = [33 120];
T4 = [10.7 40; 7.2 25; 3.1 15; 2 10; 13 48; 22 46];
v  = [r(5) r(7) r(11) r(13) THC PWHC];
names = {'I5', 'I7', 'I11', 'I13', 'THC', 'PWHC'};
for tb = 1:2
    if tb == 1, R = Rs3; T = T3; else, R = Rs4; T = T4; end
    need = zeros(1, 6);
    for k = 1:6
        if v(k) <= T(k,1), need(k) = R(1);
        elseif v(k) > T(k,end), need(k) = Inf;
        else, need(k) = interp1(T(k,:), R, v(k));
        end
    end
    fprintf('  Table %d: minimum R_sce', tb + 2);
    for k = 1:6, fprintf('  %s %.0f', names{k}, need(k)); end
    fprintf('  -> %.0f, S_sc >= %.2f MVA\n', max(need), max(need)*Sequ/1e6);
end
