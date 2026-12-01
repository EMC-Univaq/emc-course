function y = heidler(t, tau1, tau2, n)
%HEIDLER  Normalized Heidler function.
%
%   Y = HEIDLER(T,TAU1,TAU2,N) returns
%
%       (t/TAU1)^N / (1 + (t/TAU1)^N) * exp(-t/TAU2)
%
%   normalized to unit peak. With N = 3 it is the shape used for the
%   short-circuit current of the combination wave of IEC 61000-4-5, whose
%   front-to-half-value ratio a double exponential cannot reproduce.
%
%   See also DOUBLE_EXP, WAVE_METRICS.

    if nargin < 4, n = 3; end
    x = (t/tau1).^n;
    y = x./(1 + x).*exp(-t/tau2);
    y = y/max(y);
end
