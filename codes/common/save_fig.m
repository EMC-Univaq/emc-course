function save_fig(varargin)
%SAVE_FIG  Export the current figure according to the conventions of the notes.
%
%   SAVE_FIG(NAME)            canvas 16 x 10 cm: figure included at \linewidth.
%   SAVE_FIG(NAME,W,H)        canvas W x H cm.
%   SAVE_FIG(FIG,NAME,...)    the same, on the figure FIG, which is made
%                             current first.
%
%   The canvas width is what sets the size of the text on the page: a 12 pt
%   font on a 16 cm canvas, included at 12.13 cm, prints at 9.1 pt. Changing
%   only the height does not alter the text size.
%
%   Saves PNG and PDF at 300 dpi, EPS and FIG.
%
%   See also FIG_STYLE.

    args = varargin;

    % optional leading figure handle
    if ~isempty(args) && ~ischar(args{1})
        figure(args{1});
        args(1) = [];
    end

    if isempty(args)
        error('save_fig:name', 'the name of the file is missing');
    end
    name = args{1};

    W = 16;  H = 10;
    if numel(args) >= 2 && ~isempty(args{2}), W = args{2}; end
    if numel(args) >= 3 && ~isempty(args{3}), H = args{3}; end

    set(gcf,'Units','centimeters','Position',[2 2 W H]);
    set(gcf,'PaperUnits','centimeters', ...
            'PaperPosition',[0 0 W H], 'PaperSize',[W H]);

    print(gcf, name, '-dpng',  '-r300');
    print(gcf, name, '-dpdf',  '-r300');
    print(gcf, name, '-depsc', '-r300');
    savefig(gcf, name);
end
