function y = double_exp(t, tau1, tau2)
%DOUBLE_EXP  Normalized double-exponential pulse.
%
%   Y = DOUBLE_EXP(T,TAU1,TAU2) returns exp(-t/TAU2) - exp(-t/TAU1),
%   normalized to unit peak. TAU1 is the time constant of the front and
%   TAU2 that of the tail, as in the course notes. It is the shape used
%   for the fast transient of IEC 61000-4-4 and for the open-circuit
%   voltage of the combination wave of IEC 61000-4-5.
%
%   See also HEIDLER, WAVE_METRICS.

    y = exp(-t/tau2) - exp(-t/tau1);
    y = y/max(y);
end
