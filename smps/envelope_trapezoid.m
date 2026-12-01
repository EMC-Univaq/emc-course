function e = envelope_trapezoid(f, A, D, tr, f0)
%ENVELOPE_TRAPEZOID  Envelope of the unilateral spectrum of a trapezoid.
%
%   E = ENVELOPE_TRAPEZOID(F,A,D,TR,F0) returns the envelope of the
%   unilateral amplitude spectrum of a train of trapezoidal pulses of
%   amplitude A, duty cycle D, transition time TR and repetition frequency
%   F0: flat at 2*A*D up to f1 = F0/(pi*D), falling at 20 dB per decade up
%   to f2 = 1/(pi*TR) and at 40 dB per decade beyond it.
%
%   See also TRAPEZOID.

    f1 = f0/(pi*D);
    f2 = 1/(pi*tr);
    e  = 2*A*D ./ max(1, f/f1) ./ max(1, f/f2);
end
