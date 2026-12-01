function fig_style()
%FIG_STYLE  Graphic conventions of the MATLAB figures of these notes.
%
%   Figures are drawn on a canvas 1.33 times wider than the width at which
%   they are included in the notes, with 12 pt fonts. The text printed on the
%   page is therefore 12/1.33 = 9 pt, against the 10 pt of the body text:
%   clearly readable, and visibly subordinate to it.
%
%     full-width inclusion (12.13 cm)  ->  canvas 16 cm  ->  save_fig(name)
%     half-width inclusion ( 5.9 cm)   ->  canvas  8 cm  ->  save_fig(name,8,6)
%
%   Call it at the beginning of the script; export with SAVE_FIG, which sets
%   the canvas size.
%
%   WARNING: it makes the LaTeX interpreter the default, so ALL the labels of
%   the script must be written in LaTeX syntax, between dollars. A Greek
%   letter in plain TeX, such as '\mu_{ass} [H/m]', is not rendered: write
%   '$\mu_{\mathrm{ass}}\ [\mathrm{H/m}]$'. The same holds for LEGEND, TITLE
%   and TEXT.
%
%   See also SAVE_FIG.

%   Under GNU Octave, the defaults that Octave does not recognise (for
%   instance defaultLegendInterpreter) are skipped instead of stopping the
%   script: each one is set inside TRY.

    props = {'defaultTextInterpreter',           'latex'
             'defaultLegendInterpreter',         'latex'
             'defaultAxesTickLabelInterpreter',  'latex'
             'defaultAxesFontName',              'Times New Roman'
             'defaultTextFontName',              'Times New Roman'
             'defaultAxesFontSize',              12
             'defaultTextFontSize',              12
             'defaultLegendFontSize',            12
             'defaultAxesLineWidth',             0.75
             'defaultLineLineWidth',             1.4};
    for k = 1:size(props,1)
        try
            set(groot, props{k,1}, props{k,2});
        catch
            % property not supported by this interpreter (e.g. Octave)
        end
    end
end
