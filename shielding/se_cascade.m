function S = se_cascade(f, lay, ZW)
%SE_CASCADE  Shielding effectiveness of a multilayer shield by ABCD matrices.
%
%   S = SE_CASCADE(F,LAY,ZW) returns, in dB, the shielding effectiveness at
%   the frequency F of a wall made of planar layers in contact, for an
%   incident field of wave impedance ZW. LAY is a cell array with one row
%   for each layer, {conductivity, permeability, thickness}, starting from
%   the side of the source. Each layer is a transmission-line section of
%   characteristic impedance eta_S and propagation constant m_S, and the
%   chain matrices of the layers are multiplied in order.
%
%   It is the independent check of the closed-form
%   expressions of SE1 and SE_TWO_LAYERS.
%
%   Used by enclosure_three_requirements.m.
%
%   See also SE1, SE_TWO_LAYERS.

    M = eye(2);
    for k = 1:size(lay,1)
      sg = lay{k,1}; mu = lay{k,2}; d = lay{k,3};
      e = sqrt(1i*2*pi*f*mu/sg);  m = sqrt(1i*2*pi*f*mu*sg);
      M = M*[cosh(m*d), e*sinh(m*d); sinh(m*d)/e, cosh(m*d)];
    end
    S = 20*log10(abs(((M(1,1)*ZW+M(1,2))+ZW*(M(2,1)*ZW+M(2,2)))/(2*ZW)));
end
