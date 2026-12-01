function s = freq_label(f)
%FREQ_LABEL  Frequency label with engineering prefix.
%   freq_label(1.33e5) -> '133 kHz'
%   freq_label(4.03e7) -> '40.3 MHz'
%   freq_label(1e10)   -> '10 GHz'
%
%   Avoids titles such as 'PDF at 1.33e+05 Hz' in the figures.

    units = {'Hz','kHz','MHz','GHz','THz'};
    k = 1;
    while abs(f) >= 1000 && k < numel(units)
        f = f/1000;
        k = k + 1;
    end
    s = sprintf('%.3g %s', f, units{k});
end
