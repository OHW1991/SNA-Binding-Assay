function analyzeFoVEvents(dataTree)
%ANALYZEFOVEVENTS  Detect red events and classify pixels by RGB co-localization.
%
% For each FoV:
%   1. Threshold red, green, blue channels:
%        - G >= cfg.green
%        - B >= cfg.blue
%        - R >= getRedThreshold(proteinName, hasSNA)
%   2. Find connected components in the red mask (4-connectivity) with
%      area >= cfg.minEventSize pixels → "events".
%   3. For each event, count:
%        - # of red-only pixels
%        - # of red+green pixels
%        - # of red+blue pixels
%        - # of red+green+blue pixels
%   4. Save an Excel file per FoV: one row per event.
%
% Output location:
%   "<pwd>/Analysis/<protein>/<condition>/<date>/<FoVName>_events.xlsx"
%
% Usage:
%   analyzeFoVEvents(dataTree);

    if nargin < 1 || isempty(dataTree)
        error('analyzeFoVEvents:NoDataTree', ...
            'You must provide the dataTree from mapImageData.');
    end

    numProteins = numel(dataTree);
    if numProteins == 0
        warning('analyzeFoVEvents:EmptyTree', 'dataTree is empty.');
        return;
    end

    % ---------------------------------------------------------------------
    % Thresholds and constants from global config
    % ---------------------------------------------------------------------
    cfg = getEventThresholds();
    greenThresh       = cfg.green;
    blueThresh        = cfg.blue;
    minEventSizePixels = cfg.minEventSize;

    % ---------------------------------------------------------------------
    % Output root: Analysis in pwd
    % ---------------------------------------------------------------------
    rootDir      = pwd;
    analysisRoot = fullfile(rootDir, 'Analysis');
    if ~exist(analysisRoot, 'dir')
        mkdir(analysisRoot);
    end

    % ---------------------------------------------------------------------
    % Main loops: protein → condition → date → FoV
    % ---------------------------------------------------------------------
    for p = 1:numProteins
        protein     = dataTree(p);
        proteinName = protein.name;

        for c = 1:numel(protein.conditions)
            cond     = protein.conditions(c);
            condName = cond.name;

            for d = 1:numel(cond.dates)
                dateBlock = cond.dates(d);
                dateName  = dateBlock.name;

                % Output folder for this date
                outDateDir = fullfile(analysisRoot, proteinName, condName, dateName);
                if ~exist(outDateDir, 'dir')
                    mkdir(outDateDir);
                end

                for f = 1:numel(dateBlock.fovs)
                    fov = dateBlock.fovs(f);

                    % Load images
                    [R, G, B] = loadFoVChannels(fov.channels);

                    if isempty(R)
                        fprintf('No red channel, skipping FoV: %s\n', fov.path);
                        continue;
                    end

                    % Convert to double for thresholding
                    R = double(R);
                    if ~isempty(G), G = double(G); end
                    if ~isempty(B), B = double(B); end

                    % Decide red threshold based on lectin token and protein
                    lectTok = fov.lectinToken;
                    hasSNA  = ~(isempty(lectTok) || strcmp(lectTok, '-'));
                    redThresh = getRedThreshold(proteinName, hasSNA);

                    % Build masks
                    redMask = R >= redThresh;
                    if ~isempty(G)
                        greenMask = G >= greenThresh;
                    else
                        greenMask = false(size(R));
                    end
                    if ~isempty(B)
                        blueMask = B >= blueThresh;
                    else
                        blueMask = false(size(R));
                    end

                    % Find connected components in redMask
                    cc = bwconncomp(redMask, 8);  % 8-connectivity

                    % Prepare per-event outputs
                    eventIDs       = [];
                    areaPixels     = [];
                    redOnlyCounts  = [];
                    redGreenCounts = [];
                    redBlueCounts  = [];
                    rgbCounts      = [];

                    evCount = 0;
                    for ev = 1:cc.NumObjects
                        pixIdx = cc.PixelIdxList{ev};
                        if numel(pixIdx) < minEventSizePixels
                            continue;  % below size threshold
                        end

                        evCount = evCount + 1;

                        % For this event, determine green/blue co-localization
                        gVals = greenMask(pixIdx);
                        bVals = blueMask(pixIdx);

                        nRedOnly = sum(~gVals & ~bVals);
                        nRG      = sum(gVals & ~bVals);
                        nRB      = sum(~gVals &  bVals);
                        nRGB     = sum(gVals &  bVals);
                        area     = numel(pixIdx);  % same as sum of the four categories

                        eventIDs(evCount)       = ev;          %#ok<AGROW>
                        areaPixels(evCount)     = area;        %#ok<AGROW>
                        redOnlyCounts(evCount)  = nRedOnly;    %#ok<AGROW>
                        redGreenCounts(evCount) = nRG;         %#ok<AGROW>
                        redBlueCounts(evCount)  = nRB;         %#ok<AGROW>
                        rgbCounts(evCount)      = nRGB;        %#ok<AGROW>
                    end

                    if isempty(eventIDs)
                        % No events or only too-small components; still write an empty file
                        T = table([], [], [], [], [], [], ...
                                  'VariableNames', {'EventID','AreaPixels', ...
                                  'RedOnly','RedGreen','RedBlue','RedGreenBlue'});
                    else
                        T = table(eventIDs(:), areaPixels(:), ...
                                  redOnlyCounts(:), redGreenCounts(:), ...
                                  redBlueCounts(:), rgbCounts(:), ...
                                  'VariableNames', {'EventID','AreaPixels', ...
                                  'RedOnly','RedGreen','RedBlue','RedGreenBlue'});
                    end

                    % Write Excel file for this FoV
                    outFile = fullfile(outDateDir, [sanitizeName(fov.folderName) '_events.xlsx']);
                    try
                        if exist(outFile, 'file')
                            delete(outFile);
                        end
                        writetable(T, outFile);
                    catch ME
                        warning('Failed to write Excel for FoV %s: %s', fov.path, ME.message);
                    end
                end
            end
        end
    end
end

%% Helper: load the three channels
function [R, G, B] = loadFoVChannels(chStruct)
    R = [];
    G = [];
    B = [];

    if isfield(chStruct,'red') && ~isempty(chStruct.red) && isfile(chStruct.red)
        R = imread(chStruct.red);
        R = squeezeFirstPlane(R);
    end
    if isfield(chStruct,'green') && ~isempty(chStruct.green) && isfile(chStruct.green)
        G = imread(chStruct.green);
        G = squeezeFirstPlane(G);
    end
    if isfield(chStruct,'blue') && ~isempty(chStruct.blue) && isfile(chStruct.blue)
        B = imread(chStruct.blue);
        B = squeezeFirstPlane(B);
    end
end

%% Helper: in case TIFF has multiple planes, use max projection
function Iout = squeezeFirstPlane(I)
    if ndims(I) > 2
        Iout = max(I, [], 3);
    else
        Iout = I;
    end
end

%% Helper: sanitize a folder name for use as file name
function s = sanitizeName(nameIn)
    s = regexprep(nameIn, '[\/\\\:\*\?\"\<\>\|]', '_');
    s = regexprep(s, '\s+', '_');
end
