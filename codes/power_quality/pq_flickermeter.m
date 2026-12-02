function pinst = pq_flickermeter(u, fs)
%PQ_FLICKERMETER  Instantaneous flicker sensation of IEC 61000-4-15 (230 V, 50 Hz).
%
%   PINST = PQ_FLICKERMETER(U, FS) returns the output of block 4 of the
%   flickermeter for the samples U of the line voltage, sampled at FS
%   (at least 800 Hz), before the scaling that makes a sinusoidal
%   modulation of 0.25 % at 8.8 Hz read one unit; see PQ_FLICKER for that.
%
%   Block 1  normalization to the r.m.s. value of the record (adequate for
%            the steady test signals used here; the standard uses a 27.3 s
%            first-order average of the half-cycle r.m.s. values);
%   Block 2  squaring demodulator;
%   Block 3  first-order high-pass at 0.05 Hz, sixth-order Butterworth
%            low-pass at 35 Hz and the lamp-eye weighting filter
%            F(s) = k w1 s/(s^2 + 2 lambda s + w1^2) (1 + s/w2)/((1 + s/w3)(1 + s/w4))
%            with the parameters of Table 3 of the standard for a 230 V lamp;
%   Block 4  squaring and first-order low-pass with a 300 ms time constant.
%
%   Every filter is discretized with PQ_BILINEAR.
    x = u(:)/(sqrt(2)*sqrt(mean(u(:).^2)));
    y = x.^2;
    [b, a] = pq_bilinear([1 0], [1 2*pi*0.05], fs);       y = filter(b, a, y);
    wc = 2*pi*35;  p = wc*exp(1i*pi*(2*(0:5) + 7)/12);
    [b, a] = pq_bilinear(wc^6, real(poly(p)), fs);         y = filter(b, a, y);
    k = 1.74802;  lam = 2*pi*4.05981;  w1 = 2*pi*9.15494;
    w2 = 2*pi*2.27979;  w3 = 2*pi*1.22535;  w4 = 2*pi*21.9;
    num = conv([k*w1 0], [1/w2 1]);
    den = conv(conv([1 2*lam w1^2], [1/w3 1]), [1/w4 1]);
    [b, a] = pq_bilinear(num, den, fs);                    y = filter(b, a, y);
    [b, a] = pq_bilinear(1, [0.3 1], fs);                  pinst = filter(b, a, y.^2);
end
