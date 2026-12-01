function [Tf, Td, Tw] = wave_metrics(y, t, lo, hi, k, kd)
%WAVE_METRICS  Front time and duration of an impulse, as the standards define them.
%
%   [TF,TD,TW] = WAVE_METRICS(Y,T,LO,HI,K,KD) measures the waveform Y sampled
%   at the instants T. The front time TF is K times the interval between the
%   fractions LO and HI of the peak; it is a VIRTUAL parameter, K being the
%   reciprocal of HI-LO. TW is the width between the two 50 % points, on the
%   front and on the tail, and the duration TD is KD*TW. Neither TF nor TD is
%   a time measured to half value from a virtual origin: that is a different
%   convention, used for lightning impulses, and it is not the one of
%   IEC 61000-4-4 and IEC 61000-4-5.
%
%   IEC 61000-4-4, fast transient : LO = 0.1, HI = 0.9, K = 1,    KD = 1
%                                   (5 ns front, 50 ns pulse width)
%   IEC 61000-4-5, surge voltage  : LO = 0.3, HI = 0.9, K = 1.67, KD = 1
%                                   (1.2 us front time, 50 us duration)
%   IEC 61000-4-5, surge current  : LO = 0.1, HI = 0.9, K = 1.25, KD = 1.18
%                                   (8 us front time, 20 us duration)
%
%   See also DOUBLE_EXP, HEIDLER.

    if nargin < 6, kd = 1; end
    y  = y/max(y);
    kp = find(y == max(y), 1);
    t_lo = interp1(y(1:kp), t(1:kp), lo);
    t_hi = interp1(y(1:kp), t(1:kp), hi);
    Tf = k*(t_hi - t_lo);
    tail = flipud(y(kp:end));  ttail = flipud(t(kp:end));
    t50b = interp1(tail, ttail, 0.5);              % 50 % point on the tail
    t50a = interp1(y(1:kp), t(1:kp), 0.5);         % 50 % point on the front
    Tw = t50b - t50a;
    Td = kd*Tw;
end
