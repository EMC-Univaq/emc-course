function run_all_scripts(root, only, skip, append)
% RUN_ALL_SCRIPTS  Runs every script of the course notes and writes a log.
%
%   run_all_scripts          runs the scripts in the folder of this file and
%                            in its subfolders
%   run_all_scripts(root)    does the same for the folder root
%   run_all_scripts('', s)   runs only the files whose path contains s,
%                            for instance run_all_scripts('', 'shielding');
%                            s can be a cell array of strings
%   run_all_scripts('', s, k)       leaves out the files whose path
%                                   contains k (a string or a cell array)
%   run_all_scripts('', s, k, true) adds to the two files written by a
%                                   previous run instead of replacing them
%
% Every script is run in its own workspace, with the figures invisible and
% from a temporary working folder, so that the files a script writes do not
% end up among the sources. The folder of the script comes first on the
% path, then common, then every other folder of the notes, because a few
% scripts use a function that is kept with another chapter. Functions that
% need input arguments are helpers of the scripts and are listed as
% skipped. Two files are written in root:
%
%   run_all_log.txt      one line per file: OK, ERROR or SKIP, and the time
%   run_all_output.txt   what every script printed, and the error messages
%
% Written for MATLAB R2016b or later.

    if nargin < 1 || isempty(root)
        root = fileparts(mfilename('fullpath'));
    end
    if nargin < 2
        only = '';
    end
    if nargin < 3
        skip = '';
    end
    if nargin < 4
        append = false;
    end
    if ischar(only)
        only = {only};
    end
    if ischar(skip)
        skip = {skip};
    end
    only = only(~cellfun('isempty', only));
    skip = skip(~cellfun('isempty', skip));
    logfile = fullfile(root, 'run_all_log.txt');
    outfile = fullfile(root, 'run_all_output.txt');
    d = dir(fullfile(root, '**', '*.m'));
    work = tempname;
    mkdir(work);
    oldpwd  = pwd;
    oldpath = path;
    oldvis  = get(0, 'DefaultFigureVisible');
    oldpause = pause('off');
    restore = onCleanup(@() put_back(oldpwd, oldpath, oldvis, oldpause));
    set(0, 'DefaultFigureVisible', 'off');

    mode = 'w';
    if append
        mode = 'a';
    end
    put(logfile, mode, sprintf('MATLAB %s, started %s\n', version, datestr(now)));
    put(outfile, mode, sprintf('MATLAB %s, started %s\n', version, datestr(now)));
    nok = 0;  nerr = 0;  nskip = 0;
    for k = 1:numel(d)
        f = fullfile(d(k).folder, d(k).name);
        [~, name] = fileparts(f);
        rel = strrep(f, [root filesep], '');
        if strcmp(name, 'run_all_scripts')
            continue
        end
        if ~isempty(only) && ~has_any(rel, only)
            continue
        end
        if has_any(rel, skip)
            nskip = nskip + 1;
            put(logfile, 'a', sprintf('SKIP   %-60s left out on request\n', rel));
            continue
        end
        kind = classify(f);
        if strcmp(kind, 'function')
            nskip = nskip + 1;
            put(logfile, 'a', sprintf('SKIP   %-60s function with arguments\n', rel));
            continue
        end
        path(oldpath);
        addpath(genpath(root), '-end');
        addpath(genpath(fullfile(root, 'common')));
        addpath(d(k).folder);
        cd(work);
        t0 = tic;
        txt = '';
        try
            txt = evalc('run_one(kind, name)');
            status = 'OK    ';
            msg = '';
            nok = nok + 1;
        catch err
            status = 'ERROR ';
            msg = strrep(err.message, sprintf('\n'), ' ');
            if ~isempty(err.stack)
                msg = sprintf('%s [%s, line %d]', msg, err.stack(1).name, err.stack(1).line);
            end
            nerr = nerr + 1;
        end
        close all force
        put(logfile, 'a', sprintf('%s %-60s %7.1f s  %s\n', status, rel, toc(t0), msg));
        put(outfile, 'a', sprintf('\n===== %s (%s) =====\n%s\n%s\n', rel, strtrim(status), txt, msg));
    end
    put(logfile, 'a', sprintf('finished %s: %d OK, %d ERROR, %d skipped\n', ...
        datestr(now), nok, nerr, nskip));

    fprintf('%d OK, %d ERROR, %d skipped: see %s\n', nok, nerr, nskip, logfile);
end

function put_back(oldpwd, oldpath, oldvis, oldpause)
% runs at the end, and also when the run is interrupted with Ctrl+C
    cd(oldpwd);
    path(oldpath);
    set(0, 'DefaultFigureVisible', oldvis);
    pause(oldpause);
end

function tf = has_any(s, list)
% true if s contains one of the strings of the cell array list
    tf = false;
    for k = 1:numel(list)
        if ~isempty(strfind(s, list{k}))
            tf = true;
            return
        end
    end
end

function run_one(kind, name)
% the script runs here: a "clear" inside it cannot touch the caller
    if strcmp(kind, 'script')
        eval(name);      % found on the path: the working folder stays the temporary one
    else
        feval(name);
    end
end

function kind = classify(f)
% 'script', 'function0' (a function without input arguments) or 'function'
    kind = 'script';
    fid = fopen(f, 'r');
    while true
        s = fgetl(fid);
        if ~ischar(s)
            break
        end
        s = strtrim(s);
        if isempty(s) || s(1) == '%'
            continue
        end
        if strncmp(s, 'function', 8)
            tok = regexp(s, '\(([^)]*)\)', 'tokens', 'once');
            if isempty(tok) || isempty(strtrim(tok{1}))
                kind = 'function0';
            else
                kind = 'function';
            end
        end
        break
    end
    fclose(fid);
end

function put(file, mode, s)
% opens, writes and closes: a script that closes every file does no harm
    fid = fopen(file, mode);
    fprintf(fid, '%s', s);
    fclose(fid);
end
