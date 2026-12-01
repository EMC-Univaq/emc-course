function i = esd_current(t, kv)
%ESD_CURRENT  Contact-discharge current of IEC 61000-4-2.
%
%   I = ESD_CURRENT(T,KV) returns the current of the standard contact
%   discharge at the charging voltage KV, in kilovolts, sampled at the
%   instants T.
%
%   What a generator must meet is five numbers
%   (first peak, rise time, second peak, current at
%   30 ns and at 60 ns); the analytical reference
%   waveform of the standard is not used here. The
%   expression used is the sum of two Heidler terms,
%
%       i(t) = AF*h(t,tauA)*exp(-t/tauB) + AS*h(t,tauC)*exp(-t/tauD)
%       h(t,tau) = (t/tau)^3/(1 + (t/tau)^3)
%
%   whose parameters were obtained by imposing the
%   first peak, the rise time and the two later
%   values at 8 kV (the second peak, 21.9 A, then
%   falls inside its tolerance); the amplitude
%   scales with the charging voltage. The first term produces the
%   narrow peak of the tip and of the arc, the second the discharge of the
%   150 pF through the 330 ohm.
%
%   See also ESD_WAVEFORM, ESD_SPECTRUM.

    AF = 172.796;  tauA = 1.345e-9;  tauB = 1.224e-9;    % fast term
    AS =  32.482;  tauC = 6.000e-9;  tauD = 4.285e-8;    % slow term

    hf = (t/tauA).^3./(1 + (t/tauA).^3);
    hs = (t/tauC).^3./(1 + (t/tauC).^3);
    i  = (kv/8)*(AF*hf.*exp(-t/tauB) + AS*hs.*exp(-t/tauD));
end
