function dump_addplot(name, x, y, nd)
%DUMP_ADDPLOT  Print a curve as a pgfplots \addplot coordinate list.
%
%   DUMP_ADDPLOT(NAME, X, Y, ND) prints on the screen a comment line with
%   the label NAME, followed by the line
%
%       \addplot[black,thick] coordinates {(x1,y1) (x2,y2) ... };
%
%   ready to be pasted into the pgfplots figure of the notes. The abscissas
%   are written with 4 significant digits, the ordinates with ND decimals.
%
%   NAME   label of the curve, printed as a TeX comment
%   X, Y   vectors with the same number of elements
%   ND     number of decimals of the ordinates
%
%   Used by crosstalk_wires_over_plane.m and crosstalk_remedies.m.

  fprintf('\n%% %s\n', name);
  fprintf('    \\addplot[black,thick] coordinates {');
  for i = 1:numel(x)
    fprintf('(%.4g,%.*f) ', x(i), nd, y(i));
  end
  fprintf('};\n');
end
