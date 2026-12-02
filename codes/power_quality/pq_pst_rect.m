function P = pq_pst_rect(cpm, d, fs, U, G)
%PQ_PST_RECT  Pst of rectangular voltage changes, by the flickermeter of PQ_FLICKERMETER.
%
%   P = PQ_PST_RECT(CPM, D, FS, U, G) returns the short-term flicker severity
%   over 10 min of rectangular changes of D percent of the r.m.s. voltage U
%   (CPM changes per minute, that is CPM/2 periods of a square-wave
%   modulation), sampled at FS, after 20 s of settling; G is the
%   calibration gain of the flickermeter (see PQ_FLICKER).
    t  = (0:620*fs-1)'/fs;
    sq = sign(sin(2*pi*cpm/120*(t - 20) + 1e-9));  sq(t < 20) = 1;
    u  = sqrt(2)*U*(1 + d/200*sq).*sin(2*pi*50*t);
    y  = G*pq_flickermeter(u, fs);
    P  = pq_pst(y(20*fs+1:end));
end
