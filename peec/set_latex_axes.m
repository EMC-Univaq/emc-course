function set_latex_axes(ax, fs_tick, fs_lab)
%SET_LATEX_AXES  LaTeX interpreter and font sizes of a
%   pair of axes.
%
%   SET_LATEX_AXES(AX,FS_TICK,FS_LAB) sets the LaTeX
%   interpreter for the tick labels and the x and y
%   labels of the axes AX, with font size FS_TICK for
%   the ticks and FS_LAB for the labels, consistent with
%   the other figures of the paper. Used by
%   Zint_rect_graded_mesh.m.

set(ax, 'TickLabelInterpreter', 'latex', ...
    'FontSize', fs_tick);
set(get(ax,'XLabel'), 'Interpreter', 'latex', ...
    'FontSize', fs_lab);
set(get(ax,'YLabel'), 'Interpreter', 'latex', ...
    'FontSize', fs_lab);
end
