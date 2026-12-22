function install(option)
% INSTALL - Put GEWtool on the Matlab path.
%
% Usage:
%   install()          - set the path for the current session
%   install('startup') - additionally make it permanent (see below)
%
% Removes every other GEWtool copy from the path first, so that exactly one is
% active afterwards. You can execute this function from any current folder, e.g.,
%   >> run('<folder of GEWtool>/install.m')
%
% The path is NOT saved (no savepath): it is valid for the current session only.
% With the option 'startup', the following line is also written to your
% startup.m (in userpath), so that GEWtool is on the path in every future
% session and Matlab version:
%   run('<folder of GEWtool>/install.m'); % added by GEWtool
% Lines of previous GEWtool installations in startup.m (marked by the comment)
% are replaced. Other lines of startup.m remain untouched.
%
% OPTIONAL:
% It is a good idea to collect material files in a folder outside the GEWtool
% folder. In this way, when replacing GEWtool with a new version, you keep your
% material files. For this end, create a folder where to collect your material
% files and add it to the path in your startup.m:
%   addpath('~/Documents/MATLAB/materialDB'); % change to the full path of your folder
%
% To uninstall GEWtool, remove the line marked "% added by GEWtool" from your
% startup.m. If you installed an older version with savepath, also remove all
% entries containing "GEWtool" in the Matlab GUI (Home -> Set Path) and save.
%
% See also: path, userpath, startup
%
% 2022-2026 - Daniel A. Kiefer, Institut Langevin, CNRS, ESPCI Paris, France

arguments
    option (1,:) char {mustBeMember(option, {'', 'startup'})} = ''
end
root = fileparts(mfilename('fullpath')); % the GEWtool copy to add (any current folder works)
marker = '% added by GEWtool'; % marks the line in startup.m

%% remove other GEWtool copies from the path
p = strsplit(path, pathsep);
p = p(~cellfun(@isempty, p));
oldRoots = unique(cellfun(@findRoot, p, 'UniformOutput', false)); % local function findRoot() finds GEWtool copies
oldRoots = oldRoots(~cellfun(@isempty, oldRoots));
remove = false(size(p));
for r = 1:numel(oldRoots) % case-insensitive: Matlab paths may differ in case on Windows and macOS
    remove = remove | strcmpi(p, oldRoots{r}) | startsWith(p, [oldRoots{r}, filesep], 'IgnoreCase', true);
end
if any(remove), rmpath(p{remove}); end

%% add this copy
sub = {'dependencies', 'examples', 'layers', 'material', ...
    fullfile('material', 'database'), 'solvers', 'utilities', ...
    'waveguides', 'UI'};
for k = 1:numel(sub)
    addpath(fullfile(root, sub{k}));
end
addpath(root);

%% make permanent via startup.m
if ~strcmp(option, 'startup')
    fprintf('GEWtool has been added to the current session''s path.\n');
    fprintf('To make it permanent execute the following line in Matlab:\n');
    fprintf('install(''startup'')\n');
    return;
end
startupLine = sprintf('[~] = evalc("run(''%s'')"); %s', strrep(fullfile(root, 'install.m'), '''', ''''''), marker);
up = strsplit(userpath, pathsep); % userpath can contain several folders
up = up(~cellfun(@isempty, up));
if isempty(up)
    warning('GEWTOOL:install:noUserpath', ['Matlab''s userpath is empty. ', ...
        'Add the following line to your startup.m manually:\n%s'], startupLine);
    return;
end
startupFile = fullfile(up{1}, 'startup.m');
lines = {}; % all lines of startup.m
if isfile(startupFile)
    lines = splitlines(fileread(startupFile));
    if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end % trailing newline
    lines(contains(strtrim(lines), marker)) = []; % replace previous installations
end
lines{end+1} = startupLine;
fid = fopen(startupFile, 'w');
if fid < 0
    warning('GEWTOOL:install:startupNotWritable', ['Cannot write to %s. ', ...
        'Add the following line to your startup.m manually:\n%s'], startupFile, startupLine);
    return;
end
fprintf(fid, '%s\n', lines{:});
fclose(fid);
fprintf('Added GEWtool to %s.\n', startupFile);

% warn if another startup.m is found on the path (the current folder does not
% count: Matlab's startup folder is not known here)
others = which('-all', 'startup');
others = others(~strcmpi(others, startupFile) & ...
    ~cellfun(@(o) strcmpi(fileparts(o), pwd), others)); % all except the edited file and the current folder
if ~isempty(others)
    warning('GEWTOOL:install:startupShadowed', ['Matlab may run another ', ...
        'startup.m instead of %s:\n  %s\nIn that case, add the following line ', ...
        'to that file:\n%s'], startupFile, strjoin(others, '\n  '), startupLine);
end
end

function root = findRoot(d)
% Return d if it is the root folder of a GEWtool copy, otherwise ''. The root
% folder is recognized by a readme.md whose first line starts with "# GEWtool".
root = '';
f = fullfile(d, 'readme.md');
if ~isfile(f), return; end
fid = fopen(f, 'r');
if fid < 0, return; end
first = fgetl(fid);
fclose(fid);
if ischar(first) && startsWith(strtrim(first), '# GEWtool', 'IgnoreCase', true)
    root = d;
end
end
