function B = plate_field(x, y, xk, yk, Ik, xc, ys, dx, Is, Dj)
%PLATE_FIELD  Flux density of line currents and of a plate (two unknowns).
%
%   B = PLATE_FIELD(X,Y,XK,YK,IK,XC,YS,DX,IS,DJ) returns the r.m.s.
%   resultant flux density at the points (X,Y) produced by the filaments at
%   (XK,YK) carrying IK and by the plate of PLATE_TWO_UNKNOWNS: the strip
%   currents IS, taken as filaments at (XC,YS), and the double layers DJ, the
%   potential of each being DJ/(2 pi) times the angle under which its strip
%   [XC-DX/2, XC+DX/2] is seen.  Bx = dA/dy, By = -dA/dx.
%
%   Used by open_shield_flat_line.m.
%
%   See also BFILC, PLATE_TWO_UNKNOWNS.

    [Bx, By] = Bfilc(x, y, [xk(:).' xc(:).'], [yk(:).' ys*ones(1,numel(xc))], [Ik(:).' Is(:).']);
    a = xc(:) - dx/2;  b = xc(:) + dx/2;
    for j = 1:numel(xc)
        Y  = y - ys;
        Ra = (x - a(j)).^2 + Y.^2;  Rb = (x - b(j)).^2 + Y.^2;
        Wx = Dj(j)/(2*pi)*(-Y./Rb + Y./Ra);
        Wy = Dj(j)/(2*pi)*((x - b(j))./Rb - (x - a(j))./Ra);
        Bx = Bx + Wy;  By = By - Wx;
    end
    B = sqrt(abs(Bx).^2 + abs(By).^2);
end
