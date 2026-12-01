function save_fig(fig, name, outdir)
%SAVE_FIG  Export a figure as EPS (vector) and PNG (200 dpi).
%
%   SAVE_FIG(FIG,NAME) writes NAME.eps and NAME.png into ./figures.
%   The base name is the one used by \includegraphics{pict/NAME} in the
%   paper, so the EPS files can be copied into pict/ without renaming.

if nargin < 3 || isempty(outdir), outdir = 'figures'; end

% NOTE: exist(NAME,'dir') searches the whole MATLAB path, so it returns
% true for any folder called "figures" anywhere on it. ISFOLDER on an
% absolute path is the only reliable test here.
outdir = fullfile(pwd, outdir);
if ~isfolder(outdir), mkdir(outdir); end

base = fullfile(outdir, name);
try
    print(fig, '-depsc2', '-vector', [base '.eps']);
catch ME
    warning('save_fig:eps', 'EPS export of %s failed: %s', name, ME.message);
end
try
    exportgraphics(fig, [base '.png'], 'Resolution', 200);
catch ME
    warning('save_fig:png', 'PNG export of %s failed: %s', name, ME.message);
end
end
