function y = trapezoid(t, A, D, tr, T)
%TRAPEZOID  Train of trapezoidal pulses.
%
%   Y = TRAPEZOID(T,A,D,TR,TPER) returns the value at the instants T of a
%   train of trapezoidal pulses of amplitude A, duty cycle D, transition
%   time TR and period TPER. The rise begins at the origin of each period.
%
%   See also ENVELOPE_TRAPEZOID.

    x = mod(t, T);
    y = zeros(size(x));
    y(x < tr)            = A*x(x < tr)/tr;
    y(x >= tr & x < D*T) = A;
    k                    = x >= D*T & x < D*T + tr;
    y(k)                 = A*(1 - (x(k) - D*T)/tr);
end
