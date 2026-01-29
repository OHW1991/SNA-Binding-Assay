function dataTree = mapImageData(rootDir)
%MAPIMAGEDATA  Build a hierarchical map ("tree") of the image data.
%
%   dataTree = MAPIMAGEDATA(rootDir)
%
%   rootDir: path to the ImageData folder (the one containing protein folders).
%
%   Output structure (nested):
%   dataTree(p).name                    - protein folder name
%   dataTree(p).path                    - full path to protein folder
%   dataTree(p).conditions(c).name      - 'null' or 'R8'
%   dataTree(p).conditions(c).path      - full path
%   dataTree(p).conditions(c).dates(d).name  - yyyymmdd
%   dataTree(p).conditions(c).dates(d).path  - full path
%   dataTree(p).conditions(c).dates(d).fovs(f):
%       .folderName                     - original FoV folder name
%       .path                           - full path to FoV folder
%       .RNA                            - true if 'R8', false if 'R-'
%       .proteinSymbol                  - single letter after R8/R-
%       .lectinToken                    - char token: '-', '0', '1', ...
%       .lectinIndex                    - numeric: NaN for '-', else 0,1,2...
%       .FoV                            - FoV number (numeric)
%       .channels.red                   - full path to c1 TIFF (or '')
%       .channels.green                 - full path to c2 TIFF (or '')
%       .channels.blue                  - full path to c3 TIFF (or '')

    if nargin < 1 || isempty(rootDir)
        rootDir = pwd;
    end

    if ~isfolder(rootDir)
        error('mapImageData:InvalidRoot', 'Root directory "%s" does not exist.', rootDir);
    end

    % --- list protein folders ---
    proteinDirs = dir(rootDir);
    proteinDirs = proteinDirs([proteinDirs.isdir]);
    % remove . and ..
    proteinDirs = proteinDirs(~ismember({proteinDirs.name}, {'.','..'}));

    dataTree = struct('name', {}, 'path', {}, 'conditions', {});

    pCount = 0;
    for p = 1:numel(proteinDirs)
        proteinName = proteinDirs(p).name;
        proteinPath = fullfile(rootDir, proteinName);

        % Inside each protein folder: expect 'null' and/or 'R8', but be general
        condDirs = dir(proteinPath);
        condDirs = condDirs([condDirs.isdir]);
        condDirs = condDirs(~ismember({condDirs.name}, {'.','..'}));

        if isempty(condDirs)
            continue;
        end

        pCount = pCount + 1;
        dataTree(pCount).name = proteinName;
        dataTree(pCount).path = proteinPath;
        dataTree(pCount).conditions = struct('name', {}, 'path', {}, 'dates', {});

        cCount = 0;
        for c = 1:numel(condDirs)
            condName = condDirs(c).name;  % usually 'null' or 'R8'
            condPath = fullfile(proteinPath, condName);

            % Inside condition: date folders (yyyymmdd)
            dateDirs = dir(condPath);
            dateDirs = dateDirs([dateDirs.isdir]);
            dateDirs = dateDirs(~ismember({dateDirs.name}, {'.','..'}));

            if isempty(dateDirs)
                continue;
            end

            cCount = cCount + 1;
            dataTree(pCount).conditions(cCount).name = condName;
            dataTree(pCount).conditions(cCount).path = condPath;
            dataTree(pCount).conditions(cCount).dates = struct('name', {}, 'path', {}, 'fovs', {});

            dCount = 0;
            for d = 1:numel(dateDirs)
                dateName = dateDirs(d).name;
                datePath = fullfile(condPath, dateName);

                % Optionally enforce yyyymmdd pattern (8 digits)
                if ~isDateFolderName(dateName)
                    continue;
                end

                % Inside date: FoV folders with pattern like:
                %   R8A 0 FoV1-Image Export-01
                %   R-A - FoV2-Image Export-03
                fovDirs = dir(datePath);
                fovDirs = fovDirs([fovDirs.isdir]);
                fovDirs = fovDirs(~ismember({fovDirs.name}, {'.','..'}));

                if isempty(fovDirs)
                    continue;
                end

                dCount = dCount + 1;
                dataTree(pCount).conditions(cCount).dates(dCount).name = dateName;
                dataTree(pCount).conditions(cCount).dates(dCount).path = datePath;
                dataTree(pCount).conditions(cCount).dates(dCount).fovs = struct( ...
                    'folderName', {}, 'path', {}, ...
                    'RNA', {}, 'proteinSymbol', {}, ...
                    'lectinToken', {}, 'lectinIndex', {}, ...
                    'FoV', {}, 'channels', {});

                fCount = 0;
                for f = 1:numel(fovDirs)
                    fovName = fovDirs(f).name;
                    fovPath = fullfile(datePath, fovName);

                    % Try to parse metadata from FoV folder name
                    meta = parseFoVFolderName(fovName);

                    % Get channel files
                    [chanRed, chanGreen, chanBlue] = findChannelTiffs(fovPath);

                    fCount = fCount + 1;
                    F = dataTree(pCount).conditions(cCount).dates(dCount).fovs;
                    F(fCount).folderName   = fovName;
                    F(fCount).path         = fovPath;
                    F(fCount).RNA          = meta.RNA;
                    F(fCount).proteinSymbol= meta.proteinSymbol;
                    F(fCount).lectinToken  = meta.lectinToken;
                    F(fCount).lectinIndex  = meta.lectinIndex;
                    F(fCount).FoV          = meta.FoV;
                    F(fCount).channels.red   = chanRed;
                    F(fCount).channels.green = chanGreen;
                    F(fCount).channels.blue  = chanBlue;

                    dataTree(pCount).conditions(cCount).dates(dCount).fovs = F;
                end
            end
        end
    end
end


%% --- Helper: check if folder name looks like yyyymmdd ---
function tf = isDateFolderName(name)
    tf = (numel(name) == 8) && all(isstrprop(name, 'digit'));
end


%% --- Helper: parse FoV folder name ---
function meta = parseFoVFolderName(folderName)
    % Default values
    meta.RNA           = NaN;
    meta.proteinSymbol = '';   % no longer used, keep for compatibility
    meta.lectinToken   = '';
    meta.lectinIndex   = NaN;
    meta.FoV           = NaN;

    % New, more forgiving pattern:
    %   ^(R8|R-)\S*\s+(-|\d+)\s+FoV(\d+)
    %
    % Examples it should match:
    %   'R8A - FoV1-Image Export-01'
    %   'R8NXSTm.V1x1 3 FoV5-Image Export-03'
    %   'R8mm 1 FoV2-Image Export-217'
    expr = '^(R8|R-)\S*\s+(-|\d+)\s+FoV(\d+)';
    tokens = regexp(folderName, expr, 'tokens', 'once');

    if isempty(tokens)
        % As a fallback, allow extra junk before R8/R- just in case
        expr2 = '.*(R8|R-)\S*\s+(-|\d+)\s+FoV(\d+)';
        tokens = regexp(folderName, expr2, 'tokens', 'once');
    end

    if ~isempty(tokens)
        RNAstr  = tokens{1};   % 'R8' or 'R-'
        lectTok = tokens{2};   % '-', '0', '1', ... '9'
        FoVstr  = tokens{3};

        meta.RNA         = strcmp(RNAstr, 'R8'); % true for R8, false for R-
        meta.lectinToken = lectTok;

        if strcmp(lectTok, '-')
            meta.lectinIndex = NaN;
        else
            meta.lectinIndex = str2double(lectTok);
        end

        meta.FoV = str2double(FoVstr);
    end
end


%% --- Helper: find TIFF channels in a FoV folder ---
function [chanRed, chanGreen, chanBlue] = findChannelTiffs(fovPath)
    chanRed   = '';
    chanGreen = '';
    chanBlue  = '';

    tifs = dir(fullfile(fovPath, '*.tif'));
    tifNames = {tifs.name};

    for i = 1:numel(tifs)
        fn = tifNames{i};
        fullp = fullfile(fovPath, fn);

        if contains(lower(fn), 'c1')
            chanRed = fullp;
        elseif contains(lower(fn), 'c2')
            chanGreen = fullp;
        elseif contains(lower(fn), 'c3')
            chanBlue = fullp;
        end
    end
end
