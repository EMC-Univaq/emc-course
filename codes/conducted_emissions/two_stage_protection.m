% two_stage_protection.m
%
% Time-domain simulation of the two-stage surge
% protection of the chapter on conducted emissions
% (gas arrester or varistor, decoupling inductance
% L_d, suppressor diode; worked exercise of the
% section on the choice among the three families).
%
% Generator: the circuit of Fig. 1 of IEC 61000-4-5
% (C_c charged to U, R_s1 across it, R_m and L_r in
% series, R_s2 across the output). The standard gives
% no component values: the six below meet the six
% nominal figures (2 kV, 1.2/50 us on open circuit,
% 1 kA, 8/20 us on short circuit), and the first part
% of the script measures them again. A lower test
% level scales U in proportion.
% First stage: gas arrester, open until |v| = V_B,
% then V_arc until its current crosses zero; or a
% zinc-oxide varistor, i = I_0 (v/V_0)^alpha.
% Second stage: the diode, V_CL in avalanche, 1 V in
% the forward direction, open in between. The follow
% current of the arrester is not modelled.
% Integration: Heun's method, fixed step of 1 ns.
%
% Prints the generator check, the estimate of L_d
% from the average steepness of the front, the
% threshold of L_d found by simulation at 2 kV and at
% 1 kV, the diode current at the levels 0.5, 1 and
% 2 kV with 10 uH and with 30 uH, and the varistor
% case (2 kV over a range of L_d, then 155 and
% 200 uH at the three levels). Produces no figure.

clear;

% generator, 2 kV level
U = 2123.1;  Cc = 6.0949e-6;  Rs1 = 19.639;
Rm = 0.84218;  Lr = 10.804e-6;  Rs2 = 25.976;
% protection
VB = 700;  Varc = 20;            % arrester
V0 = 700;  I0 = 1000;  alpha = 30;  % varistor
VCL = 30;  VF = 1;  Imax = 100;  % diode

% ---- 1. the generator alone (linear, exact) ----
t = (0:0.5e-9:150e-6)';
lab = {'open circuit ', 'short circuit'};
for k = 1:2
    Ro = Rs2*(k == 1);
    A = [-1/(Rs1*Cc), -1/Cc; 1/Lr, -(Rm + Ro)/Lr];
    [W, D] = eig(A);
    c = W\[U; 0];
    iL = real(exp(t*diag(D).')*(W(2, :).'.*c));
    y = iL*(Ro + (k == 2));
    [pk, n] = max(y);
    up = y(1:n);  dn = y(n:end);
    t1 = interp1(up, t(1:n), [0.1 0.3 0.5 0.9]*pk);
    t2 = interp1(flipud(dn), flipud(t(n:end)), ...
        0.5*pk);
    if k == 1
        Tf = 1.67*(t1(4) - t1(2));
        Td = t2 - t1(3);
        unit = ' V';
    else
        Tf = 1.25*(t1(4) - t1(1));
        Td = 1.18*(t2 - t1(3));
        unit = ' A';
    end
    disp([lab{k}, ': peak ', num2str(pk, '%.0f'), ...
        unit, ', front ', num2str(Tf*1e6, '%.2f'), ...
        ' us, duration ', num2str(Td*1e6, '%.1f'), ...
        ' us']);
    if k == 2
        dy = diff(y)./diff(t);
        disp(['   largest di/dt ', ...
            num2str(max(dy)/1e6, '%.0f'), ...
            ' A/us, average over the front ', ...
            num2str(pk/8e-6/1e6, '%.0f'), ' A/us']);
    end
end

% ---- 2. the runs: [level kV, stage, L_d uH, T us] --
% stage 1 = gas arrester, 2 = varistor
Lg = 5.30:0.02:5.60;                 % threshold, 2 kV
L1 = 14:1:30;                        % threshold, 1 kV
Lv = [130 145 150 155 160 175];      % varistor, 2 kV
R = [2*ones(numel(Lg), 1), ones(numel(Lg), 1), ...
    Lg', 4*ones(numel(Lg), 1)];
R = [R; ones(numel(L1), 1), ones(numel(L1), 1), ...
    L1', 6*ones(numel(L1), 1)];
R = [R; 2 1 5.4 40; 2 1 5.5 40; 2 1 10 40; ...
    1 1 10 40; 0.5 1 10 40; 2 1 30 40; ...
    1 1 30 40; 0.5 1 30 40];
R = [R; 2*ones(numel(Lv), 1), 2*ones(numel(Lv), 1), ...
    Lv', 50*ones(numel(Lv), 1)];
R = [R; 1 2 155 50; 0.5 2 155 50; 2 2 200 50; ...
    1 2 200 50; 0.5 2 200 50];
nr = size(R, 1);
ipk = zeros(nr, 1);  tst = NaN(nr, 1);
ist = NaN(nr, 1);    vpk = zeros(nr, 1);
dt = 1e-9;
for r = 1:nr
    Ug = U*R(r, 1)/2;  dev = R(r, 2);
    Ld = R(r, 3)*1e-6;  N = round(R(r, 4)*1e-6/dt);
    x = [Ug; 0; 0];      % v_Cc, i_Lr, i_diode
    arc = 0;  dm = 0;  vo = 0;
    for n = 1:N
        xs = x;  dx = zeros(3, 2);
        for s = 1:3
            % node voltage for the state xs
            if arc ~= 0
                vo = arc*Varc;
            elseif dev == 2
                ix = xs(2) - xs(3);
                for it = 1:50
                    iv = I0*sign(vo)*abs(vo/V0)^alpha;
                    f = vo/Rs2 + iv - ix;
                    g = 1/Rs2 + alpha*abs(iv)/ ...
                        max(abs(vo), 1e-3);
                    vo = vo - f/g;
                    if abs(f) < 1e-9*(1 + abs(ix))
                        break;
                    end
                end
            else
                vo = Rs2*(xs(2) - xs(3));
            end
            if s == 3
                break;
            end
            if dm == 1
                vd = VCL;
            elseif dm == -1
                vd = -VF;
            else
                vd = vo;
            end
            dx(:, s) = [(-xs(1)/Rs1 - xs(2))/Cc; ...
                (xs(1) - Rm*xs(2) - vo)/Lr; ...
                (vo - vd)/Ld];
            if s == 1
                xs = x + dt*dx(:, 1);
            else
                x = x + dt/2*(dx(:, 1) + dx(:, 2));
                xs = x;
            end
        end
        % the diode
        if dm == 1 && x(3) <= 0
            x(3) = 0;  dm = 0;
        elseif dm == -1 && x(3) >= 0
            x(3) = 0;  dm = 0;
        elseif dm == 0
            x(3) = 0;
            if vo > VCL
                dm = 1;
            elseif vo < -VF
                dm = -1;
            end
        end
        % the arrester
        if dev == 1
            if arc == 0 && abs(vo) >= VB
                arc = sign(vo);
                if isnan(tst(r))
                    tst(r) = n*dt;  ist(r) = x(3);
                end
            elseif arc ~= 0
                ia = x(2) - arc*Varc/Rs2 - x(3);
                if arc*ia <= 0
                    arc = 0;
                end
            end
        end
        vpk(r) = max(vpk(r), abs(vo));
        ipk(r) = max(ipk(r), x(3));
    end
end

% ---- 3. results ---------------------------------
% estimate of the text: V_CL + L_d*Ipk/8us > V_B,
% with the average steepness of the front
Le = (VB - VCL)./([2 1]*1000/2/8e-6)*1e6;
disp(' ');
disp(['estimate with the average steepness: ', ...
    num2str(Le(1), '%.1f'), ' uH at 2 kV, ', ...
    num2str(Le(2), '%.1f'), ' uH at 1 kV']);
k = 1:numel(Lg);
j = find(~isnan(tst(k)), 1);
disp(['arrester, 2 kV: strikes for L_d >= ', ...
    num2str(Lg(j), '%.2f'), ' uH, not for ', ...
    num2str(Lg(j - 1), '%.2f'), ' uH']);
k = numel(Lg) + (1:numel(L1));
j = find(~isnan(tst(k)), 1);
disp(['arrester, 1 kV: strikes for L_d >= ', ...
    num2str(L1(j), '%.0f'), ' uH, not for ', ...
    num2str(L1(j - 1), '%.0f'), ' uH']);
disp(' ');
k0 = numel(Lg) + numel(L1);
for r = k0 + (1:8)
    s = [num2str(R(r, 1), '%.1f'), ' kV, L_d = ', ...
        num2str(R(r, 3), '%.1f'), ' uH: '];
    if isnan(tst(r))
        s = [s, 'no strike'];
    else
        s = [s, 'strike at ', ...
            num2str(tst(r)*1e6, '%.2f'), ...
            ' us (diode ', num2str(ist(r), '%.1f'), ...
            ' A)'];
    end
    disp([s, ', diode peak ', ...
        num2str(ipk(r), '%.1f'), ' A']);
end
k = k0 + 8 + (1:numel(Lv));
disp(' ');
disp(['varistor, 2 kV, L_d [uH]: ', mat2str(Lv)]);
disp(['   diode peak [A]: ', ...
    mat2str(round(ipk(k)'*10)/10)]);
Lx = interp1(ipk(k), Lv, Imax);
disp(['   L_d for ', num2str(Imax), ' A: ', ...
    num2str(Lx, '%.0f'), ' uH (volt-second', ...
    ' estimate ', num2str((VB - VCL)*25e-6/Imax ...
    *1e6, '%.0f'), ' uH)']);
for r = nr - 4:nr
    disp(['   ', num2str(R(r, 1), '%.1f'), ...
        ' kV, ', num2str(R(r, 3)), ...
        ' uH: diode peak ', ...
        num2str(ipk(r), '%.1f'), ' A']);
end
