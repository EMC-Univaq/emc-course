function [i, vC, t] = pq_rect1(U, f, P, C, Rs, Ls, N, ncyc)
%PQ_RECT1  Single-phase diode bridge with a smoothing capacitor.
%
%   [I, VC, T] = PQ_RECT1(U, F, P, C, RS, LS, N, NCYC) returns one period of
%   the line current I [A] and of the capacitor voltage VC [V] of a bridge
%   fed from a sinusoidal source of r.m.s. voltage U and frequency F through
%   the series impedance RS + j*2*pi*F*LS (the line and the equipment ahead
%   of the bridge), and loaded by a resistance chosen so that the power into
%   the capacitor is P. T is the time [s], N the number of steps per period,
%   NCYC the number of periods simulated before the one returned.
%
%   The diodes are ideal and only one pair conducts at a time, so the bridge
%   reduces to the rectified source in series with RS and LS charging C:
%
%       LS di/dt = |v_s| - RS i - vC,   i >= 0;   C dvC/dt = i - vC/R
%
%   integrated with a step of 1/(F*N). The line current is i with the sign
%   of v_s. Chapter on low-frequency disturbances, Section on harmonics.

    if nargin < 7, N = 10000; end
    if nargin < 8, ncyc = 15; end
    w  = 2*pi*f;  Vm = sqrt(2)*U;  dt = 1/(f*N);
    R  = Vm^2/P;                       % first guess of the load
    for it = 1:8                       % adjust R so that P is delivered
        [i, vC, t] = simulate(R);
        R = R*mean(vC.^2)/R/P;
    end
    [i, vC, t] = simulate(R);

    function [ii, vv, tt] = simulate(Rl)
        v = 0.9*Vm;  il = 0;
        ii = zeros(1, N);  vv = ii;  tt = ii;
        for k = 0:ncyc*N-1
            tk = k*dt;  vs = Vm*sin(w*tk);
            il = il + dt*(abs(vs) - Rs*il - v)/Ls;
            if il < 0, il = 0; end
            v = v + dt*(il - v/Rl)/C;
            m = k - (ncyc-1)*N;
            if m >= 0
                ii(m+1) = sign(vs)*il;  vv(m+1) = v;  tt(m+1) = m*dt;
            end
        end
    end
end
