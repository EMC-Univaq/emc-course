function f = grid_around(fmin, fmax, fres, nbase, nref)
%GRID_AROUND  Logarithmic frequency grid refined around a resonance.
%
%   F = GRID_AROUND(FMIN, FMAX, FRES, NBASE, NREF) returns a sorted row
%   vector of frequencies made of
%
%     - NBASE logarithmically spaced points between FMIN and FMAX;
%     - the resonance frequency FRES and 2*NREF points clustered around
%       it, FRES*(1-d) and FRES*(1+d), the relative detuning d taking NREF
%       logarithmically spaced values between 1e-5 and 0.25.
%
%   Only the added points that fall strictly between FMIN and FMAX are
%   kept, and repeated values are removed. The refinement is what lets a
%   narrow resonance peak or notch be drawn with a few hundred points.
%
%   Used by bode_real_components.m.

   fb = logspace(log10(fmin), log10(fmax), nbase);
   dd = logspace(-5, log10(0.25), nref);         % relative detuning
   fr = [fres*(1-fliplr(dd)), fres, fres*(1+dd)];
   f  = unique([fb, fr(fr > fmin & fr < fmax)]);
end
