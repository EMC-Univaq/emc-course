function IL = IL_cm(f, L, Cy, Cepc, nst, eslY)
%IL_CM  Insertion loss of a common-mode filter of one or more sections.
%
%   IL = IL_CM(F,L,CY,CEPC,NST,ESLY) returns the insertion loss, in dB, of
%   NST identical sections made of a common-mode choke L, shunted by its
%   parallel parasitic capacitance CEPC, and of two Y capacitors CY, which
%   the common-mode current sees in parallel and which carry the series
%   inductance ESLY and 10 mohm of series resistance. The filter works
%   between a source impedance much larger than the shunt branch, which is
%   the case of a stray capacitance of a few tens of picofarads, and the
%   25 ohm that the stabilization network presents to the common mode.
%
%   With such a source the filter is driven by a current, and the insertion
%   loss is the ratio of that current to the one that reaches the load. The
%   sections are cascaded exactly, each one loaded by those that follow: at
%   every node the current divides between the capacitors and the series
%   branch. For one section the result is
%
%       IL = 20*log10| 1 + (ZL + 25)/ZC |
%
%   which shows the two ceilings: the numerator stops growing above the
%   self-resonance of the choke, the denominator stops falling above that
%   of the capacitors.

    w  = 2*pi*f;
    ZL = 1./(1./(1j*w*L) + 1j*w*Cepc);
    ZC = 1./(1j*w*2*Cy) + 1j*w*eslY + 0.01;
    Zin = 25*ones(size(f));                % seen looking towards the load
    r   = ones(size(f));                   % load current / source current
    for k = 1:nst
        Zs  = ZL + Zin;                    % series branch and what follows
        r   = r.*ZC./(ZC + Zs);            % current divider at the node
        Zin = ZC.*Zs./(ZC + Zs);
    end
    IL = -20*log10(abs(r));
end
