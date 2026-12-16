function [Ez, Bphi] = rs_tl_step_fields(r, t, v, I0, ng)
%RS_TL_STEP_FIELDS  Fields at the ground of a return stroke, step current.
%
%   [EZ,BPHI] = RS_TL_STEP_FIELDS(R,T,V,I0) returns the vertical electric
%   field EZ [V/m] and the azimuthal magnetic flux density BPHI [T] at the
%   surface of a perfectly conducting ground, at the horizontal distance R
%   [m] from a vertical channel and at the time T [s] (arrays of the same
%   size), for the transmission-line model with the current step
%
%       i(zeta,t) = I0 u(t - zeta/v).
%
%   Each element of the channel and its image form a vertical dipole; the
%   electric field is the sum of the electrostatic, induction and radiation
%   terms (Master and Uman), and the derivative of the step in the radiation
%   term is an impulse, which leaves a single term at the front, the height
%   ell(t) at which t = ell/v + sqrt(ell^2+r^2)/c. The magnetic field has the
%   closed form  Bphi = mu0 I0/(2 pi r) v t/sqrt(v^2 t^2 + (1-v^2/c^2) r^2).
%   Both are zero before t = r/c.  EZ is negative for a positive I0, the
%   upward current of a negative flash, with the sign convention of the
%   formula (field pointing down).
%
%   NG (default 160) is the number of Gauss-Legendre nodes over the channel.
%
%   Used by lightning_induced_rusck.m.
%
%   See also GL_NODES.

    if nargin < 5, ng = 160; end
    c = 299792458;  mu0 = 4*pi*1e-7;  eps0 = 1/(mu0*c^2);
    sz = size(r);  r = r(:);  t = t(:);
    Ez = zeros(size(r));  Bphi = zeros(size(r));
    on = t > r/c;
    if ~any(on), Ez = reshape(Ez, sz); Bphi = reshape(Bphi, sz); return, end
    r = r(on);  t = t(on);
    % height of the front seen at (r,t): root of t = z/v + sqrt(z^2+r^2)/c
    A = c^2/v^2 - 1;  B = -2*t*c^2/v;  C = c^2*t.^2 - r.^2;
    ell = max((-B - sqrt(max(B.^2 - 4*A*C, 0)))/(2*A), 0);
    % quadrature in the angle th = atan(z/r), which spreads the nodes near z ~ r
    [xg, wg] = gl_nodes(ng);
    th1 = atan2(ell, r);
    th  = (xg(:).' + 1)/2 .* th1;          % [N x ng]
    wt  = (wg(:).'/2) .* th1;
    z   = r .* tan(th);  dz = r ./ cos(th).^2 .* wt;
    R   = sqrt(z.^2 + r.^2);
    q   = max(t - R/c - z/v, 0);           % integral in time of the step
    stat = sum((2*z.^2 - r.^2)./R.^5 .* q .* dz, 2);
    ind  = sum((2*z.^2 - r.^2)./(c*R.^4) .* dz, 2);
    Rl   = sqrt(ell.^2 + r.^2);  jac = 1/v + ell./(c*Rl);
    rad  = -(r.^2./(c^2*Rl.^3))./jac;
    Ez(on)   = I0/(2*pi*eps0)*(stat + ind + rad);
    Bphi(on) = mu0*I0/(2*pi)*(sum(r./R.^3 .* dz, 2) + r./(c*Rl.^2)./jac);
    Ez = reshape(Ez, sz);  Bphi = reshape(Bphi, sz);
end
