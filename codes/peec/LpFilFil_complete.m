function Lp_fil_fil=LpFilFil_complete(l,d)
%LPFILFIL_COMPLETE  Mutual partial inductance between two parallel filaments
%   of length l at distance d (Hoer and Love); with d = r_w it gives the
%   external self partial inductance of a round wire (chapter on equivalent circuit models).

global mu0

Lp_fil_fil=mu0/(2*pi)*l*(log(l/d+sqrt((l/d)^2+1))+d/l-sqrt((d/l)^2+1));
