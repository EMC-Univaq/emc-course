function B = wpt_ring_field(Cs, rho, g, w, M, Ms1, Ms2, Ls, Rs, P)
%WPT_RING_FIELD  Field beside a WPT link with a shielding ring, at constant power.
%
%   B = WPT_RING_FIELD(CS,RHO,G,W,M,MS1,MS2,LS,RS,P) returns the largest
%   flux density [T] along the vertical line at the distance RHO [m], with
%   the ring closed on the series capacitor CS and the currents of the coils
%   scaled to transfer the power P (RING_STATE, WPT_FIELD_MAX).  It is the
%   function minimized by wpt_road_coil.m to choose the capacitor.
%
%   See also RING_STATE, WPT_FIELD_MAX.

    s = ring_state(Cs, w, M, Ms1, Ms2, Ls, Rs, P);
    B = wpt_field_max(rho, g, s.I1, s.I2, s.Is);
end
