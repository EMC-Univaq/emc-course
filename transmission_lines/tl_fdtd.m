function [t, v0, vL] = tl_fdtd(vs, l, c, r, len, RS, RL, nz, cfl, tmax)
%TL_FDTD  Finite-difference time-domain solution of a two-conductor line.
%
%   [T, V0, VL] = TL_FDTD(VS, L, C, R, LEN, RS, RL, NZ, CFL, TMAX) solves
%   the telegrapher's equations of a line with per-unit-length inductance L,
%   capacitance C and resistance R, of length LEN, fed by a source of e.m.f.
%   VS (a function handle of the time) with internal resistance RS and closed
%   on the finite resistance RL (for an open end use a large value). The line is divided into NZ cells; the time step is
%   CFL times the Courant limit dz/v, so that CFL = 1 is the magic time step
%   and CFL > 1 is unstable. The solution runs up to TMAX. It returns the
%   instants T and the voltages V0 at the source end and VL at the load end.
%
%   Voltages are computed at the NZ+1 ends of the cells and at the whole
%   steps, currents at the NZ centres of the cells and at the half steps
%   (leapfrog scheme). The terminal equations average the current of the
%   termination over the step.
%
%   See also TL_BOUNCE, TL_SURGE.

    v  = 1/sqrt(l*c);
    dz = len/nz;
    dt = cfl*dz/v;
    nt = round(tmax/dt);
    t  = (0:nt)'*dt;
    src = vs(t);

    V  = zeros(nz+1, 1);
    I  = zeros(nz, 1);
    v0 = zeros(nt+1, 1);
    vL = zeros(nt+1, 1);

    rhoS = RS*c*dz/dt;
    rhoL = RL*c*dz/dt;
    ci1  = (l/dt - r/2)/(l/dt + r/2);
    ci2  = 1/((l/dt + r/2)*dz);

    for n = 1:nt
        V1 = ((rhoS - 1)*V(1) - 2*RS*I(1) + src(n+1) + src(n))/(rhoS + 1);
        VN = ((rhoL - 1)*V(nz+1) + 2*RL*I(nz))/(rhoL + 1);
        V(2:nz) = V(2:nz) - dt/(c*dz)*(I(2:nz) - I(1:nz-1));
        V(1)    = V1;
        V(nz+1) = VN;
        I = ci1*I - ci2*(V(2:nz+1) - V(1:nz));
        v0(n+1) = V(1);
        vL(n+1) = V(nz+1);
    end
end
