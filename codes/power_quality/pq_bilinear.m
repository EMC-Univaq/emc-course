function [bz, az] = pq_bilinear(b, a, fs)
%PQ_BILINEAR  Bilinear (Tustin) transform of an analog transfer function.
%
%   [BZ, AZ] = PQ_BILINEAR(B, A, FS) maps H(s) = B(s)/A(s), with the
%   coefficients in descending powers of s, to H(z) by s = 2 FS (1 - 1/z)/(1 + 1/z),
%   with AZ(1) = 1. Base MATLAB only (no Signal Processing Toolbox).
    n = max(numel(a), numel(b)) - 1;
    b = [zeros(1, n + 1 - numel(b)), b(:).'];
    a = [zeros(1, n + 1 - numel(a)), a(:).'];
    K = 2*fs;  bz = zeros(1, n + 1);  az = bz;
    for k = 0:n
        p = 1;
        for q = 1:n-k, p = conv(p, [1 -1]); end
        for q = 1:k,   p = conv(p, [1  1]); end
        bz = bz + b(k+1)*K^(n-k)*p;
        az = az + a(k+1)*K^(n-k)*p;
    end
    bz = bz/az(1);  az = az/az(1);
end
