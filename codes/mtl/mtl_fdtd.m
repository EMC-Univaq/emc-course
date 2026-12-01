function [t, V0, VL] = mtl_fdtd(L, C, R, G, len, Nz, dt, Nt, RS, RL, vS, vL)
%MTL_FDTD  Time-domain solution of a lossy multiconductor line (FDTD).
%
%   [T,V0,VL] = MTL_FDTD(L,C,R,G,LEN,NZ,DT,NT,RS,RL,VS,VL) solves the
%   telegrapher's equations of an (n+1)-conductor line of per-unit-length
%   matrices L, C, R, G (n x n) and length LEN with the leapfrog scheme
%   of the section on the FDTD method: NZ cells, NT steps of DT. The ends
%   are closed on the resistance matrices RS and RL (n x n) with the
%   sources VS(t) and VL(t), function handles that return n x 1 vectors
%   (Thevenin form, V(0) = vS - RS*IS, V(L) = vL + RL*IL). It returns the
%   instants T (1 x NT+1) and the voltages V0 and VL (n x NT+1) at the
%   two ends. The scheme is stable for DT <= LEN/NZ/vmax.
%
%   Used by cable_surge_fdtd.m.

    n  = size(L, 1);  dz = len/Nz;  In = eye(n);
    Cp = dz/dt*C + dz/2*G;  Cm = dz/dt*C - dz/2*G;
    Lp = dz/dt*L + dz/2*R;  Lm = dz/dt*L - dz/2*R;
    Av = Cp\Cm;  Bv = inv(Cp);
    Ai = Lp\Lm;  Bi = inv(Lp);
    AS = (RS*Cp + In)\(RS*Cm - In);  BS = inv(RS*Cp + In);
    AL = (RL*Cp + In)\(RL*Cm - In);  BL = inv(RL*Cp + In);
    V = zeros(n, Nz+1);  I = zeros(n, Nz);
    t = (0:Nt)*dt;
    V0 = zeros(n, Nt+1);  VL = zeros(n, Nt+1);
    for k = 1:Nt
        tn = t(k);  tn1 = t(k+1);
        Vn = V;
        % voltages: interior nodes, then the two ends
        V(:,2:Nz) = Av*Vn(:,2:Nz) - Bv*(I(:,2:Nz) - I(:,1:Nz-1));
        V(:,1) = AS*Vn(:,1) + BS*(-2*RS*I(:,1) + vS(tn1) + vS(tn));
        V(:,Nz+1) = AL*Vn(:,Nz+1) ...
                    + BL*(2*RL*I(:,Nz) + vL(tn1) + vL(tn));
        % currents
        I = Ai*I - Bi*(V(:,2:Nz+1) - V(:,1:Nz));
        V0(:,k+1) = V(:,1);  VL(:,k+1) = V(:,Nz+1);
    end
end
