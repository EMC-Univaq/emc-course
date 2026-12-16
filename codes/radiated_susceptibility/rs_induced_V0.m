function V = rs_induced_V0(d, tt, v, h, I0, xx, wx)
%RS_INDUCED_V0  Voltage induced at the point of an infinite line closest to a stroke.
%
%   V = RS_INDUCED_V0(D,TT,V,H,I0,XX,WX) returns the voltage [V] induced at
%   the times TT [s] at the point x = 0 of an infinitely long line at the
%   height H [m] over a perfect ground, by a return stroke at the horizontal
%   distance D [m] (transmission-line model, current step I0 [A], speed V):
%
%     V(0,t) = -h d/dt Int_0^inf [ E_y/c + mu0 H_z ](x', 0, t - x'/c) dx'
%
%   XX and WX are quadrature nodes and weights on [0,1]; the integral runs up
%   to x' = (c^2 t^2 - d^2)/(2 c t), beyond which the field has not arrived.
%
%   Used by lightning_induced_rusck.m.
%
%   See also RS_TL_STEP_FIELDS.

    c = 299792458;  F = zeros(size(tt));
    for k = 1:numel(tt)
        t = tt(k);  ct = c*t;
        if ct <= d, continue, end
        xmax = (ct^2 - d^2)/(2*ct);
        xs = xmax*xx;  r = sqrt(xs.^2 + d^2);
        [Ez, Bp] = rs_tl_step_fields(r, t - xs/c, v, I0);
        F(k) = sum((Ez/c - Bp.*xs./r) .* wx) * xmax;
    end
    V = -h*gradient(F, tt);
end
