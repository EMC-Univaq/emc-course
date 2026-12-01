function dbdh=dmul(h)
%DMUL  Differential permeability dB/dH of a saturable material, as a function
%   of the magnetic field H (A/m); integrating it gives the B-H characteristic.
mumin=1.67e-4; % (H/m)
Bs=1.53; % (T)
Hc=140; % (A/m)
dbdh=mumin+Bs.*exp(-abs(h)./Hc)./Hc;
