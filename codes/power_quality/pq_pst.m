function P = pq_pst(pinst)
%PQ_PST  Short-term flicker severity from the instantaneous flicker sensation.
%
%   P = PQ_PST(PINST) applies the formula of IEC 61000-4-15,
%   Pst = sqrt(0.0314 P0.1 + 0.0525 P1s + 0.0657 P3s + 0.28 P10s + 0.08 P50s),
%   with the smoothed percentiles of the standard, to the samples PINST of a
%   whole observation period. The percentiles are taken directly from the
%   sorted samples instead of from a classifier.
    s = sort(pinst(:));  n = numel(s);
    Pp = @(p) s(max(1, min(n, round((1 - p/100)*n))));
    P50 = (Pp(30) + Pp(50) + Pp(80))/3;
    P10 = (Pp(6) + Pp(8) + Pp(10) + Pp(13) + Pp(17))/5;
    P3  = (Pp(2.2) + Pp(3) + Pp(4))/3;
    P1  = (Pp(0.7) + Pp(1) + Pp(1.5))/3;
    P = sqrt(0.0314*Pp(0.1) + 0.0525*P1 + 0.0657*P3 + 0.28*P10 + 0.08*P50);
end
