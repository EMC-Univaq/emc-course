function paperStyle()
%PAPERSTYLE  Common figure style for the companion code of
%   "Teaching Capacitance Extraction with PEEC" (IEEE Trans. Education).
%
%   Sets the LaTeX interpreter for every text object and a font size
%   suitable for single-column IEEE figures. Call it once at the top of
%   a script; every math symbol in labels, titles and legends must then
%   be wrapped in $...$.

set(groot, 'defaultTextInterpreter',            'latex');
set(groot, 'defaultLegendInterpreter',          'latex');
set(groot, 'defaultAxesTickLabelInterpreter',   'latex');
set(groot, 'defaultColorbarTickLabelInterpreter','latex');
set(groot, 'defaultAxesFontSize',   14);
set(groot, 'defaultLineLineWidth',  1.8);
set(groot, 'defaultFigureColor',    'w');
end
