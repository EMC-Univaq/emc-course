function patch_map(xc, yc, w, l, val)
%PATCH_MAP  Draw rectangular panels coloured by a value.
%
%   PATCH_MAP(XC,YC,W,L,VAL) draws in the current axes
%   the panels of centres XC, YC and sides W (along x)
%   and L (along y), all column vectors of the same
%   length, each filled with the colour of the
%   corresponding entry of VAL (no edge lines). Used by
%   example2_square_plate.m for the map of the charge
%   density.
%
%   Companion code for "Teaching Capacitance Extraction
%   with PEEC", submitted to IEEE Transactions on
%   Education.

X = [xc-w/2, xc+w/2, xc+w/2, xc-w/2].';
Y = [yc-l/2, yc-l/2, yc+l/2, yc+l/2].';
patch(X, Y, val(:).', 'EdgeColor','none');
end
