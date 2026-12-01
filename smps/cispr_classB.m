function L = cispr_classB(f, det)
%CISPR_CLASSB  Class B limits for the voltage at the mains terminals.
%
%   L = CISPR_CLASSB(F) returns, in dB above one microvolt, the quasi-peak
%   limit of class B: 66 dBuV falling linearly with the logarithm of the
%   frequency to 56 dBuV between 150 and 500 kHz, 56 dBuV up to 5 MHz and
%   60 dBuV up to 30 MHz.
%
%   L = CISPR_CLASSB(F,'AV') returns the average limit, which lies 10 dB
%   below the quasi-peak one at every frequency. It is the limit that
%   decides for a disturbance made of sinusoids, on which the quasi-peak
%   and the average detector give the same reading.

    if nargin < 2, det = 'QP'; end
    fM = f/1e6;
    L  = zeros(size(f));
    k  = fM < 0.5;
    L(k) = 66 - 10*log10(fM(k)/0.15)/log10(0.5/0.15);
    L(fM >= 0.5 & fM <= 5) = 56;           % the lower limit applies at 5 MHz
    L(fM > 5)              = 60;
    if strcmpi(det, 'AV'), L = L - 10; end
end
