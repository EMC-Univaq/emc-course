function x = graded_grid(W, dmin, rg)
%GRADED_GRID  1-D graded grid on [0, W], refined
%   towards both ends.
%
%   X = GRADED_GRID(W,DMIN,RG) returns the row vector of
%   the cell boundaries on [0, W]: the cell size is DMIN
%   at both ends and grows geometrically with ratio RG
%   (> 1) towards the center. The half-grid is rescaled
%   so that the cells exactly tile [0, W/2], then
%   mirrored. Used by Zint_rect_graded_mesh.m.

h = []; s = 0; d = dmin;
while s + d < W/2
    h(end+1) = d;                       %#ok<AGROW>
    s = s + d;
    d = d*rg;
end
if isempty(h), h = W/2; s = W/2; end
% exact tiling of the half width
h = h*(W/2)/s;
x = [0, cumsum(h)];
% mirror onto [W/2, W]
x = [x, W - fliplr(x(1:end-1))];
end
