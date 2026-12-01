function m = mur_f(mui, f, SNOEK)
%MUR_F  Relative permeability corrected for relaxation (Snoek's law).
%
%   M = MUR_F(MUI,F,SNOEK) returns the complex relative permeability at the
%   frequency F of a material of initial permeability MUI,
%
%       mu_r(f) = 1 + (MUI-1)/(1 + j*f/f_r),   f_r = SNOEK/MUI,
%
%   that is the first-order relaxation model with the product
%   MUI*f_r = SNOEK kept constant (Snoek's law), written so that it tends
%   to unity and not to zero at high frequency. For a non-magnetic
%   material, MUI = 1, the result is 1.
%
%   Used by enclosure_three_requirements.m.

    if mui == 1
      m = 1;
    else
      m = 1 + (mui-1)./(1+1i*f*mui/SNOEK);
    end
end
