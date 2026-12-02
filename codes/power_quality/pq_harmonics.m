function [Ih, thd, Irms] = pq_harmonics(i)
%PQ_HARMONICS  Harmonic content of one period of a current.
%
%   [IH, THD, IRMS] = PQ_HARMONICS(I) returns the r.m.s. values IH(h) of the
%   harmonics h = 1..40 (a column vector) of the samples I, taken over exactly one period, the
%   total harmonic distortion THD = sqrt(sum_{h=2}^{40} IH(h)^2)/IH(1) and the
%   r.m.s. value IRMS of all the samples.
    N  = numel(i);
    X  = fft(i(:).')/N*2;
    Ih = abs(X(2:41)).'/sqrt(2);          % column
    thd  = sqrt(sum(Ih(2:40).^2))/Ih(1);
    Irms = sqrt(mean(i.^2));
end
