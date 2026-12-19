% three_phase_cable.m
%
% Three-phase medium-voltage cable, three conductors in trefoil inside a common
% grounded screen (chapter on multiconductor transmission lines, worked
% exercises of the sections "Per-unit-length
% parameters of cylindrical conductors" and "General solution of MTLs").
% The script
%
%   1) builds the matrix P of the potential coefficients with the method of
%      images in a cylindrical screen, and from it C = inv(P), L = mu*eps*P;
%   2) builds R at d.c. and at 50 Hz (skin and proximity factors of IEC 60287)
%      and G = omega*tan(delta)*C, and checks that L*C = mu*eps*eye(3);
%   3) diagonalizes L and C: zero-sequence mode [1 1 1]/sqrt(3) and the two
%      degenerate differential modes, modal impedances Zc0 and Zc1, Zc = v*L;
%   4) computes the chain parameters of 500 m of cable with EXPM and solves the
%      terminal problem for a positive-sequence and for a zero-sequence feed,
%      comparing the 3x3 solution with the scalar modal formula;
%   5) prints the numbers quoted in the notes and draws the frequency response;
%   6) repeats the terminal problem with the losses, at 50 Hz and with the
%      skin effect, for part (d) of the exercise.
%
% Produces MTL_cable_response.png.
%
% Inclusion width in the notes:
%   MTL_cable_response   0.9\linewidth (10.9 cm) -> canvas 14.5 cm
%
% Requires: fig_style.m, save_fig.m, tpc_level.m

clear
close all
fig_style;

% ================= physical constants =================
mu0  = 4*pi*1e-7;
eps0 = 8.854187817e-12;
c0   = 1/sqrt(mu0*eps0);

% ================= cable data =================
rc    = 9.8e-3;         % radius of a phase conductor [m]  (301.7 mm^2)
d     = 22.0e-3;        % radius of the circle of the conductor axes [m]
Rs    = 41.0e-3;        % inner radius of the common screen [m]
epsr  = 2.3;            % XLPE
tand  = 4e-4;           % loss factor of the XLPE
epsd  = epsr*eps0;
v     = 1/sqrt(mu0*epsd);
Llen  = 500;            % length of the cable [m]

s     = d*sqrt(3);      % center-to-center distance of two phases

% ================= 1. potential coefficients (images) =================
% A line charge at the distance d from the axis of a grounded cylinder of
% radius Rs has its image, of opposite sign, at Rs^2/d on the same ray.
kP   = 1/(2*pi*epsd);
Pii  = kP*log((Rs^2 - d^2)/(Rs*rc));
Pij  = kP*log(sqrt(d^4 + Rs^4 + Rs^2*d^2)/(sqrt(3)*Rs*d));
P    = Pii*eye(3) + Pij*(ones(3) - eye(3));

C = inv(P);
L = mu0*epsd*P;

fprintf('\n--- geometry ---\n');
fprintf('conductor section     %8.1f mm^2\n', pi*rc^2*1e6);
fprintf('center distance s     %8.3f mm\n', s*1e3);
fprintf('image distance Rs^2/d %8.3f mm\n', Rs^2/d*1e3);
fprintf('v = c0/sqrt(epsr)     %8.4e m/s\n', v);

fprintf('\n--- per-unit-length parameters ---\n');
fprintf('P_ii = %.4e m/F   P_ij = %.4e m/F\n', Pii, Pij);
fprintf('C [nF/km]\n');  disp(C*1e12);
fprintf('L [mH/km]\n');  disp(L*1e6);
fprintf('L*C/(mu*eps) - I, max = %.2e\n', ...
       max(max(abs(L*C/(mu0*epsd) - eye(3)))));

% ================= 2. R and G =================
sigma = 5.8e7;                       % copper
rdc   = 1/(sigma*pi*rc^2);
f50   = 50;
delta = 1/sqrt(sigma*pi*f50*mu0);    % skin depth (chapter on equivalent circuit models)

xs4   = (8*pi*f50/rdc*1e-7)^2;       % IEC 60287, solid conductor, ks = kp = 1
ys    = xs4/(192 + 0.8*xs4);
dcs   = 2*rc/s;
yp    = ys*dcs^2*(0.312*dcs^2 + 1.18/(ys + 0.27));
rac   = rdc*(1 + ys + yp);

tsh   = 2e-3;                        % aluminum sheath, 2 mm wall
rhoal = 2.83e-8;
r0    = rhoal/(2*pi*(Rs + tsh/2)*tsh);

Rdc   = rdc*eye(3) + r0*ones(3);
R50   = rac*eye(3) + r0*ones(3);
G50   = 2*pi*f50*tand*C;

fprintf('\n--- losses ---\n');
fprintf('skin depth at 50 Hz   %6.3f mm   rc/delta = %.3f\n', delta*1e3, rc/delta);
fprintf('y_s = %.4f   y_p = %.4f   r_ac/r_dc = %.4f\n', ys, yp, rac/rdc);
fprintf('r_c,dc = %6.2f mOhm/km   r_c,ac = %6.2f mOhm/km   r_0 = %6.2f mOhm/km\n', ...
       rdc*1e6, rac*1e6, r0*1e6);
fprintf('R at 50 Hz [mOhm/km]\n'); disp(R50*1e6);
fprintf('G at 50 Hz [nS/km]\n');   disp(G50*1e12);

% ================= 3. modes =================
% L and C are circulant and symmetric: the eigenvectors are the zero-sequence
% vector [1 1 1]/sqrt(3) and any pair orthogonal to it.
p0 = Pii + 2*Pij;        % zero sequence
p1 = Pii - Pij;          % differential (positive and negative sequence)
l0 = mu0*epsd*p0;   c0m = 1/p0;
l1 = mu0*epsd*p1;   c1m = 1/p1;
Zc0 = v*l0;
Zc1 = v*l1;
Zc  = v*L;

fprintf('\n--- modes ---\n');
fprintf('l0 = %.5f mH/km  c0 = %7.3f nF/km  Zc0 = %7.3f Ohm\n', l0*1e6, c0m*1e12, Zc0);
fprintf('l1 = %.5f mH/km  c1 = %7.3f nF/km  Zc1 = %7.3f Ohm\n', l1*1e6, c1m*1e12, Zc1);
fprintf('Zc = v*L [Ohm]\n'); disp(Zc);
fprintf('quarter wave       %8.3f kHz\n', v/(4*Llen)/1e3);
fprintf('electrically short  up to %8.3f kHz\n', v/(10*Llen)/1e3);

% ================= 4. terminal problem =================
ZS = 5;                  % source impedance per phase [Ohm]
ZL = 30;                 % load per phase to the screen [Ohm]
ZSm = ZS*eye(3);
ZLm = ZL*eye(3);
a   = exp(2j*pi/3);
Vpos  = [1; a^2; a];     % positive sequence
Vzero = [1; 1; 1];       % zero sequence

f  = logspace(log10(50), 7, 2000);
Hp = zeros(size(f));  Hz = zeros(size(f));
Hpo = zeros(size(f)); Hzo = zeros(size(f));
for k = 1:numel(f)
    w  = 2*pi*f(k);
    Zp = 1j*w*L;                     % lossless line: see the notes
    Yp = 1j*w*C;
    A  = [zeros(3), -Zp; -Yp, zeros(3)];
    Phi = expm(A*Llen);
    p11 = Phi(1:3,1:3);  p12 = Phi(1:3,4:6);
    p21 = Phi(4:6,1:3);  p22 = Phi(4:6,4:6);
    M   = p12 - p11*ZSm - ZLm*p22 + ZLm*p21*ZSm;
    for seq = 1:2
        if seq == 1, VS = Vpos; else, VS = Vzero; end
        I0 = M\(-(p11 - ZLm*p21)*VS);
        IL = p21*VS + (p22 - p21*ZSm)*I0;
        VL = ZLm*IL;
        if seq == 1, Hp(k) = abs(VL(1)); else, Hz(k) = abs(VL(1)); end
    end
    % open far end, scalar modal formula
    bl = w*Llen/v;
    Hpo(k) = abs(1/(cos(bl) + 1j*ZS*sin(bl)/Zc1));
    Hzo(k) = abs(1/(cos(bl) + 1j*ZS*sin(bl)/Zc0));
end

% scalar modal formula, same terminations, as a check of the 3x3 solution
Hmode = @(f, Zcm) abs(1./((1 + ZS/ZL)*cos(2*pi*f*Llen/v) ...
                        + 1j*(Zcm/ZL + ZS/Zcm)*sin(2*pi*f*Llen/v)));
fprintf('\n--- 3x3 chain parameters against the scalar modal formula ---\n');
fprintf('max relative difference, positive sequence %.2e\n', ...
       max(abs(Hp - Hmode(f, Zc1))./Hmode(f, Zc1)));
fprintf('max relative difference, zero sequence     %.2e\n', ...
       max(abs(Hz - Hmode(f, Zc0))./Hmode(f, Zc0)));

fprintf('\n--- receiving-end voltage, 1 V feed ---\n');
ft = [50 1e3 1e4 39.53e3 1e5 2e5 5e5 1e6 5e6 1e7];
fprintf('%12s %10s %10s %10s %10s\n', 'f [Hz]', 'pos', 'zero', 'pos dB', 'zero dB');
for k = 1:numel(ft)
    hp = Hmode(ft(k), Zc1);  hz = Hmode(ft(k), Zc0);
    fprintf('%12.1f %10.4f %10.4f %10.2f %10.2f\n', ...
           ft(k), hp, hz, 20*log10(hp), 20*log10(hz));
end
fprintf('\nquarter-wave frequencies and levels\n');
for k = 1:4
    fk = (2*k-1)*v/(4*Llen);
    fprintf('  k = %d : %9.3f kHz   pos %.4f   zero %.4f   open: pos %6.3f zero %6.3f\n', ...
           k, fk/1e3, Hmode(fk, Zc1), Hmode(fk, Zc0), Zc1/ZS, Zc0/ZS);
end

% ================= 5. figure =================
figure
loglog(f, Hp, 'b-', f, Hz, 'r-', f, Hpo, 'b--', f, Hzo, 'r--')
hold on
fshort = v/(10*Llen);
line([fshort fshort], [0.2 30], 'Color', [0.4 0.4 0.4], 'LineStyle', ':')
grid on
axis([1e3 1e6 0.2 30])
xlabel('$f$ [Hz]')
ylabel('$|\mbox{\boldmath$V$}_1(\mathcal L)|$ [V]')
legend({'positive seq., $30\ \Omega$', 'zero seq., $30\ \Omega$', ...
        'positive seq., open', 'zero seq., open'}, 'Location', 'northwest')
save_fig('MTL_cable_response', 14.5, 9)

% ================= 6. losses =================
% The curves above are those of the lossless line. Here the same terminal
% problem is solved with Z' = R + j*omega*L and Y' = G + j*omega*C, first
% with R held at its 50 Hz value and G = omega*tan(delta)*C, then with the
% skin effect: above the frequency at which the penetration depth equals
% the radius each conductor has r = 1/(2*pi*rc*delta*sigma), and the
% screen, whose return current flows on its inner surface,
% r0 = 1/(2*pi*Rs*delta_al*sigma_al) (proximity effect neglected).
sigal = 1/rhoal;
rcf = @(f) max(rac, 1./(2*pi*rc*sigma./sqrt(pi*f*mu0*sigma)));
r0f = @(f) max(r0, 1./(2*pi*Rs*sigal./sqrt(pi*f*mu0*sigal)));
fprintf('\n--- losses: R(f) at 10 MHz ---\n');
fprintf('conductor %.1f Ohm/km   screen %.1f Ohm/km\n', ...
        rcf(1e7)*1e3, r0f(1e7)*1e3);
% fh(f, case, seq, open): |V_1(L)| with
%   case 1 lossless, 2 R50 + G, 3 R50 only, 4 G only, 5 R(f) + G
fq  = [v/(4*Llen) 1e6 1e7];
fprintf('reduction of the level with the 30 Ohm load [%%]\n');
fprintf('%12s %8s %8s %8s %8s %8s %8s\n', 'f [Hz]', 'R50+G p', ...
        'R50+G z', 'R50 p', 'R50 z', 'R(f)+G p', 'R(f)+G z');
for k = 1:numel(fq)
    h = zeros(5, 2);
    for cs = 1:5
        for seq = 1:2
            h(cs, seq) = tpc_level(fq(k), cs, seq, false, L, C, ...
                rac, r0, rcf, r0f, tand, Llen, ZS, ZL);
        end
    end
    red = 100*(1 - h(2:5,:)./h(1,:));
    fprintf('%12.1f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f\n', fq(k), ...
            red(1,1), red(1,2), red(2,1), red(2,2), red(4,1), red(4,2));
end
% zero sequence between the half-wave frequencies next to 10 MHz
fhw = v/(2*Llen);
n   = floor(1e7/fhw);
fz  = linspace(n*fhw, (n+1)*fhw, 201);
rz  = zeros(size(fz));
for k = 1:numel(fz)
    rz(k) = 1 - tpc_level(fz(k), 5, 2, false, L, C, rac, r0, rcf, ...
            r0f, tand, Llen, ZS, ZL)/tpc_level(fz(k), 1, 2, false, L, ...
            C, rac, r0, rcf, r0f, tand, Llen, ZS, ZL);
end
fprintf('zero sequence, %.2f-%.2f MHz: reduction %.0f to %.0f %%\n', ...
        fz(1)/1e6, fz(end)/1e6, 100*min(rz), 100*max(rz));
% peaks of the open-ended cable, at the quarter-wave frequencies
fprintf('open far end: peaks lowered by [dB]\n');
for f0 = [1e5 1e6 1e7]
    kq = round((f0/(v/(4*Llen)) + 1)/2);
    fp = (2*kq - 1)*v/(4*Llen);
    for seq = 1:2
        h1 = tpc_level(fp, 1, seq, true, L, C, rac, r0, rcf, r0f, ...
             tand, Llen, ZS, ZL);
        h5 = tpc_level(fp, 5, seq, true, L, C, rac, r0, rcf, r0f, ...
             tand, Llen, ZS, ZL);
        h4 = tpc_level(fp, 4, seq, true, L, C, rac, r0, rcf, r0f, ...
             tand, Llen, ZS, ZL);
        fprintf('  %9.1f kHz seq %d: all losses %.2f dB, G only %.2f dB\n', ...
                fp/1e3, seq, 20*log10(h1/h5), 20*log10(h1/h4));
    end
end

