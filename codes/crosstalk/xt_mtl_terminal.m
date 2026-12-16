function [V0, I0, Vl, Il] = xt_mtl_terminal(f, ell, R, L, C, ZS, ZL, VS)
%XT_MTL_TERMINAL  Terminal voltages and currents of a multiconductor line.
%
%   [V0,I0,VL,IL] = XT_MTL_TERMINAL(F,ELL,R,L,C,ZS,ZL,VS) solves, at the
%   frequency F [Hz], the line of length ELL [m] with per-unit-length
%   matrices R, L, C (G = 0), terminated at z = 0 by the generalized
%   Thevenin equivalent V(0) = VS - ZS*I(0) and at z = ELL by the load
%   V(ELL) = ZL*I(ELL). The chain-parameter matrix is the exponential of
%   [0 -Z; -Y 0]*ELL, with Z = R + j*w*L and Y = j*w*C.
%
%   Used by motor_cable_4_20mA.m.

  n  = size(L,1);  w = 2*pi*f;
  Z  = R + 1i*w*L;  Y = 1i*w*C;
  Phi = expm([zeros(n), -Z; -Y, zeros(n)]*ell);
  P11 = Phi(1:n,1:n);      P12 = Phi(1:n,n+1:end);
  P21 = Phi(n+1:end,1:n);  P22 = Phi(n+1:end,n+1:end);
  A  = (P12 - P11*ZS) - ZL*(P22 - P21*ZS);
  b  = -(P11*VS - ZL*(P21*VS));
  I0 = A\b;  V0 = VS - ZS*I0;
  Vl = P11*V0 + P12*I0;  Il = P21*V0 + P22*I0;
end
