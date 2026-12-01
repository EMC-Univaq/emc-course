function y = double_exp(t, tau1, tau2)
%DOUBLE_EXP  Normalized double-exponential pulse.
%
%   Y = DOUBLE_EXP(T,TAU1,TAU2) returns exp(-t/TAU1) - exp(-t/TAU2),
%   normalized to unit peak. It is the shape used for the fast transient of
%   IEC 61000-4-4 and for the open-circuit voltage of the combination wave
%   of IEC 61000-4-5.
%
%   See also HEIDLER, WAVE_METRICS.

    y = exp(-t/tau1) - exp(-t/tau2);
    y = y/max(y);
end
