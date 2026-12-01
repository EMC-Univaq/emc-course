function h = tpc_level(f, cs, seq, isopen, L, C, rac, r0, rcf, r0f, ...
                       tand, Llen, ZS, ZL)
%TPC_LEVEL  Receiving-end voltage of the three-phase cable.
%
%   H = TPC_LEVEL(F,CS,SEQ,ISOPEN,...) returns |V_1(L)| for a 1 V feed of
%   positive (SEQ = 1) or zero (SEQ = 2) sequence through ZS per phase,
%   with the far end on ZL per phase (ISOPEN false) or open (true).
%   CS selects the losses: 1 none, 2 R at 50 Hz and G, 3 R at 50 Hz
%   only, 4 G only, 5 R(f) with the skin effect and G.
%
%   Used by three_phase_cable.m.

    w = 2*pi*f;  R = zeros(3);  G = zeros(3);
    if cs == 2 || cs == 3, R = rac*eye(3) + r0*ones(3); end
    if cs == 5, R = rcf(f)*eye(3) + r0f(f)*ones(3); end
    if cs == 2 || cs == 4 || cs == 5, G = w*tand*C; end
    Zp = R + 1j*w*L;  Yp = G + 1j*w*C;
    Phi = expm([zeros(3), -Zp; -Yp, zeros(3)]*Llen);
    p11 = Phi(1:3,1:3);  p12 = Phi(1:3,4:6);
    p21 = Phi(4:6,1:3);  p22 = Phi(4:6,4:6);
    a = exp(2j*pi/3);
    if seq == 1, VS = [1; a^2; a]; else, VS = [1; 1; 1]; end
    if isopen
        % I(L) = 0: p21*V(0) + p22*I(0) = 0, V(0) = VS - ZS*I(0)
        I0 = (p22 - p21*ZS)\(-p21*VS);
        VL = p11*(VS - ZS*I0) + p12*I0;
    else
        ZSm = ZS*eye(3);  ZLm = ZL*eye(3);
        M = p12 - p11*ZSm - ZLm*p22 + ZLm*p21*ZSm;
        I0 = M\(-(p11 - ZLm*p21)*VS);
        IL = p21*VS + (p22 - p21*ZSm)*I0;
        VL = ZLm*IL;
    end
    h = abs(VL(1));
end
