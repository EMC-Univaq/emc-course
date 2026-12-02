function [ia, vdc, t] = pq_bridge6(U, f, P, C, L, R, N, ncyc)
%PQ_BRIDGE6  Three-phase six-pulse diode bridge with a DC-link capacitor.
%
%   [IA, VDC, T] = PQ_BRIDGE6(U, F, P, C, L, R, N, NCYC) returns one period of
%   the current IA [A] of phase a and of the DC-link voltage VDC [V] of a
%   bridge fed by a symmetrical source of line-to-line r.m.s. voltage U and
%   frequency F through a series R + L in each phase (network, and any line
%   reactor of the drive), and loaded by a resistance chosen so that the
%   power into the capacitor C is P. N steps per period, NCYC periods.
%
%   Unlike the single-phase case, two diodes of the same half of the bridge
%   conduct together during each commutation, which the inductance makes
%   last a finite time; the bridge is therefore solved node by node. Each
%   diode is a conductance (1e3 S on, 1e-7 S off), each R-L branch a
%   backward-Euler companion, and at every step the states of the diodes are
%   iterated until they agree with the node voltages.
%   Unknowns: source neutral, the three bridge inputs and the positive rail
%   (the negative rail is the reference). Chapter on low-frequency
%   disturbances, Section on harmonics.

    if nargin < 7, N = 4000; end
    if nargin < 8, ncyc = 12; end
    w = 2*pi*f;  dt = 1/(f*N);  Vm = sqrt(2)*U/sqrt(3);
    Gon = 1e3;  Goff = 1e-7;
    g = (dt/L)/(1 + R*dt/L);
    Rl = (1.35*U)^2/P;
    for it = 1:3
        [ia, vdc, t] = simulate(Rl);
        Rl = Rl*mean(vdc.^2)/Rl/P;
    end
    [ia, vdc, t] = simulate(Rl);

    function [ia, vd, tt] = simulate(Rl)
        il = zeros(3,1);  vC = 0.98*1.35*U;  st = false(6,1);
        ia = zeros(1,N);  vd = ia;  tt = ia;
        ph = [0; -2*pi/3; 2*pi/3];
        for k = 1:ncyc*N
            tk = k*dt;  e = Vm*sin(w*tk + ph);
            h = il/(1 + R*dt/L);
            for itr = 1:20
                G = Goff*ones(6,1);  G(st) = Gon;
                A = zeros(5);  b = zeros(5,1);
                A(1,1) = 3*g;  A(1,2:4) = -g;  b(1) = -(g*sum(e) + sum(h));
                for q = 1:3
                    r = q + 1;
                    A(r,1) = A(r,1) - g;  A(r,r) = A(r,r) + g + G(q) + G(3+q);
                    A(r,5) = A(r,5) - G(q);  b(r) = b(r) + g*e(q) + h(q);
                    A(5,r) = A(5,r) - G(q);  A(5,5) = A(5,5) + G(q);
                end
                A(5,5) = A(5,5) + C/dt + 1/Rl;  b(5) = b(5) + C/dt*vC;
                x  = A\b;
                vk = x(2:4);  vP = x(5);
                new = [vk - vP > 0; -vk > 0];
                if isequal(new, st), break; end
                st = new;
            end
            il = g*(x(1) + e - vk) + h;  vC = vP;
            m = k - (ncyc-1)*N;
            if m >= 1
                ia(m) = il(1);  vd(m) = vC;  tt(m) = (m-1)*dt;
            end
        end
    end
end
