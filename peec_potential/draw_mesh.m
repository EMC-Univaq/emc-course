function draw_mesh(e)
%DRAW_MESH  Plot the panel edges of a tensor-product
%           mesh.
%
%   DRAW_MESH(E) draws in the current axes the lines
%   x = E(k) and y = E(k), k = 1..numel(E), of the
%   square mesh whose panel edges are E along both
%   axes (as returned by UNIFORM_EDGES or GRADED_EDGES),
%   with equal axis scaling and no ticks. Used by
%   example2_square_plate.m.
%
%   Companion code for "Teaching Capacitance Extraction
%   with PEEC", submitted to IEEE Transactions on
%   Education.

hold on;
for k = 1:numel(e)
    plot([e(k) e(k)], [e(1) e(end)], 'k-', ...
         'LineWidth', 0.5);
    plot([e(1) e(end)], [e(k) e(k)], 'k-', ...
         'LineWidth', 0.5);
end
axis equal tight; box on;
set(gca, 'XTick', [], 'YTick', []);
end
