function msh = build_cells(ye, ze)
%BUILD_CELLS  Tensor-product cells of a rectangular
%   cross section.
%
%   MSH = BUILD_CELLS(YE,ZE) builds the cells bounded by
%   the 1-D grids YE (along the width y) and ZE (along
%   the thickness z) and returns the structure MSH with
%   the column vectors y0, z0 (lower-left corner of each
%   cell), dy, dz (cell sizes) and the number of cells
%   N. Used by Zint_rect_graded_mesh.m.

dy1 = diff(ye(:)); dz1 = diff(ze(:));
[Y0, Z0] = ndgrid(ye(1:end-1), ze(1:end-1));
[DY, DZ] = ndgrid(dy1, dz1);
% lower-left corner of each cell
msh.y0 = Y0(:); msh.z0 = Z0(:);
% cell sizes
msh.dy = DY(:); msh.dz = DZ(:);
msh.N  = numel(msh.y0);
end
