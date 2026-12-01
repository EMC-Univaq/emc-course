function [VNE, VFE] = exact_xt(f, lG, lR, lm, cGt, cRt, cm, Lc, RS, RL, RNE, RFE, mu0, eps0)
%EXACT_XT  Exact near- and far-end crosstalk of a lossless coupled line.
%
%   [VNE, VFE] = EXACT_XT(F, LG, LR, LM, CGT, CRT, CM, LC, RS, RL, RNE, RFE,
%   MU0, EPS0) returns the phasors of the near-end and of the far-end
%   voltage of the receiver circuit of a three-conductor line, for a source
%   voltage VS = 1 V, from the closed-form solution of the lossless line
%   in a homogeneous medium. The solution holds at any frequency, also
%   where the line is no longer electrically short.
%
%   F          frequency [Hz], scalar or vector
%   LG, LR     per-unit-length self inductances of the generator and of
%              the receiver circuit [H/m]
%   LM         per-unit-length mutual inductance [H/m]
%   CGT, CRT   diagonal entries of the per-unit-length capacitance matrix,
%              cG+cm and cR+cm [F/m]
%   CM         per-unit-length mutual capacitance [F/m]
%   LC         length of the line [m]
%   RS, RL     source and load resistances of the generator circuit [ohm]
%   RNE, RFE   near-end and far-end resistances of the receiver circuit [ohm]
%   MU0, EPS0  permeability [H/m] and permittivity [F/m] of the medium
%
%   VNE and VFE have the size of F.
%
%   Used by crosstalk_wires_over_plane.m.

  w    = 2*pi*f;
  v    = 1/sqrt(mu0*eps0);
  beta = w*sqrt(mu0*eps0);
  k    = lm/sqrt(lG*lR);
  ZCG  = sqrt(lG/cGt);  ZCR = sqrt(lR/cRt);
  aSG  = RS/ZCG; aLG = RL/ZCG; aSR = RNE/ZCR; aLR = RFE/ZCR;
  tauG = lG*Lc/(RS+RL) + cGt*Lc*RS*RL/(RS+RL);
  tauR = lR*Lc/(RNE+RFE) + cRt*Lc*RNE*RFE/(RNE+RFE);
  VGdc = RL/(RS+RL);  IGdc = 1/(RS+RL);
  CC = cos(beta*Lc);
  SS = sin(beta*Lc)./(beta*Lc);
  br = 1 - k^2*((1-aSG*aLR).*(1-aLG*aSR))/((1+aSR*aLR)*(1+aSG*aLG));
  Den = CC.^2 - SS.^2.*w.^2*tauG*tauR*br + 1i*w.*CC.*SS*(tauG+tauR);
  bI = CC + 1i*(beta*Lc).*(aLG/sqrt(1-k^2)).*SS;
  bC = CC + 1i*(beta*Lc).*(1/(aLG*sqrt(1-k^2))).*SS;
  VNE = (SS./Den)*(RNE/(RNE+RFE)).*( 1i*w*lm*Lc.*bI*IGdc ...
        + RFE*1i*w*cm*Lc.*bC*VGdc );
  VFE = (SS./Den).*( -(RFE/(RNE+RFE))*1i*w*lm*Lc*IGdc ...
        + (RNE*RFE/(RNE+RFE))*1i*w*cm*Lc*VGdc );
end
