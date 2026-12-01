function chi = chi_vance(alpha)
%CHI_VANCE  Correction factor of Vance's hole inductance of a braid.
%
%   CHI = CHI_VANCE(ALPHA) returns the factor chi of the hole inductance
%
%       M' = pi*mu0/(6*nf)*(1-K)^(3/2)*chi
%
%   of a braided shield with braid angle ALPHA [rad], for apertures that
%   are ellipses with axes in the ratio tan(ALPHA) (Vance):
%
%     ALPHA < 45 deg:  e = sqrt(1 - tan(ALPHA)^2),
%                      chi = e^2/(E(e) - (1 - e^2)*K(e))
%     ALPHA > 45 deg:  e = sqrt(1 - cot(ALPHA)^2),
%                      chi = e^2/sqrt(1 - e^2)/(K(e) - E(e))
%
%   K(e) and E(e) being the complete elliptic integrals of the first and
%   second kind of modulus e; chi = 4/pi at 45 deg, where the apertures
%   are circular. ELLIPKE takes the parameter m = e^2.
%
%   Used by braid_parameters.m and shield_transfer_impedance.m.

    if abs(alpha - pi/4) < 1e-6
        chi = 4/pi;
    elseif alpha < pi/4
        m = 1 - tan(alpha)^2;
        [Kc, Ec] = ellipke(m);
        chi = m/(Ec - (1 - m)*Kc);
    else
        m = 1 - cot(alpha)^2;
        [Kc, Ec] = ellipke(m);
        chi = m/sqrt(1 - m)/(Kc - Ec);
    end
end
