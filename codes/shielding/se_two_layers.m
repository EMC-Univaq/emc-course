function [R,A,B,S] = se_two_layers(f, sg1, mu1, d1, sg2, mu2, d2, ZW)
%SE_TWO_LAYERS  Shielding effectiveness of a two-layer planar shield, exact expressions.
%
%   [R,A,B,S] = SE_TWO_LAYERS(F,SG1,MU1,D1,SG2,MU2,D2,ZW) returns, in dB, the
%   reflection term R, the absorption term A, the multiple-reflection term
%   B and their sum, the shielding effectiveness S, of a wall made of two
%   planar layers in contact, at the frequency F and for an incident field
%   of wave impedance ZW. Layer 1, of conductivity SG1, permeability MU1
%   (absolute, possibly complex) and thickness D1, faces the source; layer
%   2, of parameters SG2, MU2 and D2, follows it. The expressions are those
%   of the section on multilayer planar shields.
%
%   Used by enclosure_three_requirements.m. The name is not SE2 because
%   MATLAB has a class of that name (rigid transformations in the plane,
%   in the Robotics and Navigation toolboxes), which would be called
%   instead of this file.
%
%   See also SE1, SE_CASCADE.

    e1 = sqrt(1i*2*pi*f*mu1/sg1);  m1 = sqrt(1i*2*pi*f*mu1*sg1);
    e2 = sqrt(1i*2*pi*f*mu2/sg2);  m2 = sqrt(1i*2*pi*f*mu2*sg2);
    xi2 = ZW;
    xi1 = e2.*(xi2.*cosh(m2*d2)+e2.*sinh(m2*d2))./(e2.*cosh(m2*d2)+xi2.*sinh(m2*d2));
    q1 = (e1-ZW).*(e1-xi1)./((e1+ZW).*(e1+xi1));
    q2 = (e2-e1).*(e2-xi2)./((e2+e1).*(e2+xi2));
    R = 20*log10(abs((1/8)*(1+e1./ZW).*(1+e2./e1).*(1+ZW./e2)));
    A = 20*log10(abs(exp(m1*d1+m2*d2)));
    B = 20*log10(abs((1-q1.*exp(-2*m1*d1)).*(1-q2.*exp(-2*m2*d2))));
    S = R+A+B;
end
