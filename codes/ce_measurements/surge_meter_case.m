function [ve, iv] = surge_meter_case(Vp, phi, withvar, p, tt)
%SURGE_METER_CASE  Line-to-line surge on the ac port of a meter, in time.
%
%   [VE,IV] = SURGE_METER_CASE(VP,PHI,WITHVAR,P,TT) returns the voltage VE
%   [V] at the terminals of the meter and the current IV [A] in its varistor
%   at the instants TT [s], for a surge of open-circuit peak VP [V] applied
%   at the phase angle PHI [deg] of the line voltage. WITHVAR = false
%   removes the varistor. P is a structure with the fields
%       Cc, Rs1, Rm, Lr, Rs2   combination wave generator
%       kV                     open-circuit peak per volt on Cc
%       Ccp, Ldec              coupling capacitor, decoupling inductance
%       Vm, w                  peak and angular frequency of the line voltage
%       CX                     X capacitor of the meter
%       I1, V1, alpha          varistor law i = I1*(v/V1)^alpha
%   States: voltage on Cc, current in Lr, voltage on the coupling capacitor,
%   current in the decoupling inductance, voltage at the terminals. The
%   initial values are the 50 Hz steady state at the phase angle PHI. The
%   equations, stiff because of the varistor, are integrated with the
%   trapezoidal rule on the time grid TT, with Newton iterations.
%
%   Used by surge_meter_varistor.m.

  phr = phi*pi/180;  w = p.w;
  Ze  = 1/(1i*w*p.CX + 1/(1/(1i*w*p.Ccp) + p.Rs2));
  Ve  = p.Vm*Ze/(Ze + 1i*w*p.Ldec);
  Ide = p.Vm/(Ze + 1i*w*p.Ldec);
  Ib  = Ve/(1/(1i*w*p.Ccp) + p.Rs2);
  ve0 = imag(Ve*exp(1i*phr));  id0 = imag(Ide*exp(1i*phr));
  vg0 = imag(Ib*p.Rs2*exp(1i*phr));
  x0  = [Vp/p.kV; 0; vg0 - ve0; id0; ve0];
  if withvar
      ivar = @(v) sign(v).*p.I1.*(abs(v)/p.V1).^p.alpha;
  else
      ivar = @(v) 0*v;
  end
  % linear part x' = A*x + bvec*vm(t) - e5*ivar(x5)/CX, integrated with the
  % trapezoidal rule and Newton iterations on the varistor term
  A = [-1/(p.Rs1*p.Cc), -1/p.Cc, 0, 0, 0; ...
        1/p.Lr, -p.Rm/p.Lr, -1/p.Lr, 0, -1/p.Lr; ...
        0, 1/p.Ccp, -1/(p.Rs2*p.Ccp), 0, -1/(p.Rs2*p.Ccp); ...
        0, 0, 0, 0, -1/p.Ldec; ...
        0, 1/p.CX, -1/(p.Rs2*p.CX), 1/p.CX, -1/(p.Rs2*p.CX)];
  bv = [0; 0; 0; 1/p.Ldec; 0];
  N  = numel(tt);  X = zeros(N, 5);  X(1,:) = x0.';
  dt = tt(2) - tt(1);  M = eye(5) - dt/2*A;
  x  = x0;
  if withvar
      g = @(v) ivar(v);  dg = @(v) p.alpha*p.I1/p.V1*(abs(v)/p.V1).^(p.alpha-1);
  else
      g = @(v) 0;  dg = @(v) 0;
  end
  fn = A*x + bv*p.Vm*sin(w*tt(1) + phr);  fn(5) = fn(5) - g(x(5))/p.CX;
  for n = 1:N-1
      rhs = x + dt/2*fn + dt/2*bv*p.Vm*sin(w*tt(n+1) + phr);
      y = x;
      for it = 1:30
          G = M*y + [0;0;0;0; dt/2*g(y(5))/p.CX] - rhs;
          J = M;  J(5,5) = J(5,5) + dt/2*dg(y(5))/p.CX;
          dy = J\G;  y = y - dy;
          if abs(dy(5)) < 1e-6*max(1, abs(y(5))), break; end
      end
      x = y;  X(n+1,:) = x.';
      fn = A*x + bv*p.Vm*sin(w*tt(n+1) + phr);  fn(5) = fn(5) - g(x(5))/p.CX;
  end
  ve = X(:,5);  iv = ivar(ve);
end
