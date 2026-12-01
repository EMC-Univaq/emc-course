function I = kernel(gam, kx, Lx, kind)
%KERNEL  Integral of cosh or sinh of gam*(Lx-x) times exp(-j*kx*x) on (0,Lx).
%
%   I = KERNEL(GAM,KX,LX,KIND) returns, in closed form,
%
%       int_0^LX cosh(GAM*(LX-x))*exp(-j*KX*x) dx     if KIND = 'c'
%       int_0^LX sinh(GAM*(LX-x))*exp(-j*KX*x) dx     if KIND = 's'
%
%   that is the integral that turns a distributed source of the form
%   exp(-j*KX*x) into the lumped sources of a line of propagation constant
%   GAM and length LX. The limit GAM = +-j*KX, in which one of the two
%   exponentials of the hyperbolic function is matched to the source, is
%   taken explicitly.
%
%   Used by line_field_coupling.m, shield_transfer_impedance.m and
%   three_phase_line_coupling.m, through TERMINALS, EXTERNAL_LINE and
%   MTL_TERMINALS.
%
%   See also TERMINALS, EXTERNAL_LINE, MTL_TERMINALS.

    I = 0;
    for s = [1 -1]
      d = s*gam + 1i*kx;
      if abs(d)*Lx < 1e-9
        v = exp(s*gam*Lx)*Lx;
      else
        v = exp(s*gam*Lx)*(1 - exp(-d*Lx))/d;
      end
      if kind == 'c' || s == 1, I = I + v; else, I = I - v; end
    end
    I = I/2;
end
