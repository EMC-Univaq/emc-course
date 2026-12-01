function i = rlc_discharge(t, R, L, C, V0)
%RLC_DISCHARGE  Current in a series RLC circuit discharging a capacitor.
%
%   I = RLC_DISCHARGE(T,R,L,C,V0) returns the current that flows when the
%   capacitor C, charged to V0, is discharged through R and L in series. The
%   three regimes are selected by the damping ratio zeta = (R/2)*sqrt(C/L):
%
%       zeta < 1   i(t) = V0/(L*wd)*exp(-a*t)*sin(wd*t)
%       zeta = 1   i(t) = V0/L*t*exp(-a*t)
%       zeta > 1   i(t) = V0/(2*L*s)*(exp(-(a-s)*t) - exp(-(a+s)*t))
%
%   with a = R/(2L), w0 = 1/sqrt(LC), wd = sqrt(w0^2 - a^2), s = sqrt(a^2-w0^2).
%
%   See also ESD_RLC.

    a  = R/(2*L);
    w0 = 1/sqrt(L*C);
    if abs(a - w0) < 1e-9*w0
        i = V0/L*t.*exp(-a*t);
    elseif a < w0
        wd = sqrt(w0^2 - a^2);
        i  = V0/(L*wd)*exp(-a*t).*sin(wd*t);
    else
        s = sqrt(a^2 - w0^2);
        i = V0/(2*L*s)*(exp(-(a - s)*t) - exp(-(a + s)*t));
    end
end
