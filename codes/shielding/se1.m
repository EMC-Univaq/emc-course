function [R,A,B,S] = se1(f, sg, mu, d, ZW)
%SE1  Shielding effectiveness of a single planar layer, exact expressions.
%
%   [R,A,B,S] = SE1(F,SG,MU,D,ZW) returns, in dB, the reflection term R,
%   the absorption term A, the multiple-reflection term B and their sum,
%   the shielding effectiveness S, of a planar layer of conductivity SG,
%   permeability MU (absolute, possibly complex) and thickness D at the
%   frequency F, for an incident field of wave impedance ZW:
%
%       R = 20*log10|(eta_S+ZW)^2/(4*eta_S*ZW)|
%       A = 20*log10|exp(m_S*D)|
%       B = 20*log10|1 - ((eta_S-ZW)/(eta_S+ZW))^2*exp(-2*m_S*D)|
%
%   with eta_S = sqrt(j*w*MU/SG) and m_S = sqrt(j*w*MU*SG). ZW is eta_0 for
%   a plane wave and j*w*mu0*r for a magnetic source in the near field.
%
%   Used by enclosure_three_requirements.m.
%
%   See also SE_TWO_LAYERS, SE_CASCADE.

    e = sqrt(1i*2*pi*f*mu/sg);  m = sqrt(1i*2*pi*f*mu*sg);
    R = 20*log10(abs((e+ZW).^2./(4*e.*ZW)));
    A = 20*log10(abs(exp(m*d)));
    B = 20*log10(abs(1-((e-ZW)./(e+ZW)).^2.*exp(-2*m*d)));
    S = R+A+B;
end
