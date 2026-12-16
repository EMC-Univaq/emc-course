function B = wpt_field_max(rho, g, I1, I2, Is)
%WPT_FIELD_MAX  Largest flux density on a vertical line beside a WPT link.
%
%   B = WPT_FIELD_MAX(RHO,G,I1,I2,IS) returns the largest r.m.s. resultant
%   flux density [T] along the vertical line at the distance RHO [m] from the
%   axis, for heights from G.zobs(1) to G.zobs(end), produced by the ground
%   coil (G.N1 turns, radius G.a1, at z = 0, current I1), the vehicle coil
%   (G.N2, G.a2, at z = G.h, current I2) and the ring (radius G.b, at z = 0,
%   current IS).  Currents are r.m.s. phasors.
%
%   Used by wpt_road_coil.m.
%
%   See also LOOP_FIELD.

    B = zeros(size(rho));
    for k = 1:numel(rho)
        [r1, z1] = loop_field(g.a1, 0,   g.N1*I1, rho(k), g.zobs);
        [r2, z2] = loop_field(g.a2, g.h, g.N2*I2, rho(k), g.zobs);
        [r3, z3] = loop_field(g.b,  0,   Is,      rho(k), g.zobs);
        Br = r1 + r2 + r3;  Bz = z1 + z2 + z3;
        B(k) = max(sqrt(abs(Br).^2 + abs(Bz).^2));
    end
end
