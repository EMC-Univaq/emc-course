function s = ring_state(Cs, w, M, Ms1, Ms2, Ls, Rs, P)
%RING_STATE  Currents of a WPT link with a passive shielding ring.
%
%   S = RING_STATE(CS,W,M,MS1,MS2,LS,RS,P) returns the r.m.s. currents of the
%   ground coil (S.I1), of the vehicle coil (S.I2, in quadrature with I1) and
%   of the ring (S.IS), and the reactance reflected by the ring into the
%   ground coil (S.XR), for a ring of self-inductance LS and resistance RS
%   closed on the series capacitor CS (Inf: ring closed on itself), coupled
%   with the coils through MS1 and MS2, the coils being coupled through M,
%   with the currents scaled to transfer the power P:
%
%     Is = -jw (Ms1 I1 + Ms2 I2)/(Rs + jXs),  Xs = w Ls - 1/(w Cs)
%     P  = Re{ -jw (M I1 + Ms2 Is) conj(I2) }
%
%   Used by wpt_road_coil.m.

    Zs = Rs + 1i*(w*Ls - 1/(w*Cs));
    I1 = 1;  I2 = -1i;
    Is = -1i*w*(Ms1*I1 + Ms2*I2)/Zs;
    p1 = real(-1i*w*(M*I1 + Ms2*Is)*conj(I2));
    I  = sqrt(P/p1);
    s.I1 = I*I1;  s.I2 = I*I2;  s.Is = I*Is;
    s.Xr = imag((w*Ms1)^2/Zs);
end
