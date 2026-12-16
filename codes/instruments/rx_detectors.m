function [pk, qp, av] = rx_detectors(s, fs, B, tc, td)
%RX_DETECTORS  Peak, quasi-peak and average readings of an EMI receiver.
%
%   [PK,QP,AV] = RX_DETECTORS(S,FS,B,TC,TD) passes the complex baseband
%   signal S, sampled at FS [Hz] and centered on the tuned frequency, through
%   a Gaussian intermediate-frequency filter of bandwidth B [Hz] at -6 dB,
%       |H(f)| = 2^(-(2f/B)^2),
%   and applies to its envelope the three detectors:
%     peak         the largest value of the envelope;
%     quasi-peak   a capacitor charged through a diode with the time constant
%                  TC while the envelope exceeds its voltage, and discharged
%                  with TD otherwise; the meter reads its mean value;
%     average      the mean value of the envelope.
%   The second half of the record is used, so that the quasi-peak detector
%   has settled. The readings are in the units of the amplitude of S.
%
%   Used by pv_inverter_receiver.m.

  s  = s(:).';  N = numel(s);
  f  = [0:ceil(N/2)-1, -floor(N/2):-1]*fs/N;
  e  = abs(ifft(fft(s).*2.^(-(2*f/B).^2)));
  ac = exp(-1/(fs*tc));  ad = exp(-1/(fs*td));
  v  = 0;  vq = zeros(1, N);
  for k = 1:N
      if e(k) > v
          v = e(k) + (v - e(k))*ac;
      else
          v = v*ad;
      end
      vq(k) = v;
  end
  h  = floor(N/2)+1:N;
  pk = max(e(h));  qp = mean(vq(h));  av = mean(e(h));
end
