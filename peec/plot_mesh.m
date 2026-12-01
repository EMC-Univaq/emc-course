function plot_mesh(msh)
%PLOT_MESH  Draw the cells of a cross-section mesh.
%
%   PLOT_MESH(MSH) draws in the current axes the cells
%   of the structure MSH returned by BUILD_CELLS, as
%   rectangles with coordinates in mm, with equal axis
%   scaling and LaTeX axis labels. Used by
%   Zint_rect_graded_mesh.m.

hold on;
for n = 1:msh.N
    rectangle('Position', ...
        [msh.y0(n) msh.z0(n) msh.dy(n) msh.dz(n)]*1e3, ...
        'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.25);
end
axis equal tight;
xlabel('y [mm]', 'Interpreter','latex');
ylabel('z [mm]', 'Interpreter','latex');
end
