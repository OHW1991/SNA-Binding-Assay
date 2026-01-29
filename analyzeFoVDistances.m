function analyzeFoVDistances(dataTree)
%ANALYZEFOVDISTANCES  CoG distances between red and red+blue pixels per event.
%
% For each FoV:
%   1. Threshold red and blue:
%        - B >= cfg.blue
%        - R >= getRedThreshold(proteinName, hasSNA)
%   2. Find connected components in the red mask (8-connectivity) with
%      area >= cfg.minEventSize pixels → "events".
%   3. For each event, compute **INTENSITY-WEIGHTED** CoGs:
%        - CoG of all red pixels in the event (RedX, RedY), weighted by R.
%        - CoG of red+blue pixels in the event (RB_X, RB_Y), weighted by B.
%        - Distance between the two CoGs (in pixels)
%          (if no red+blue pixels in that event → RB_X/RB_Y/Distance = NaN)
%   4. Save an Excel file per FoV:
%        "<pwd>/AnalysisDistance/<protein>/<condition>/<date>/<FoVName>_distances.xlsx"
%
% Columns:
%   EventID, RedX, RedY, RB_X, RB_Y, DistancePixels
%
% Usage:
%   analyzeFoVDistances(dataTree);

    if nargin < 1 || isempty(dataTree)
        error('analyzeFoVDistances:NoDataTree', ...
            'You must provide the dataTree from mapImageData.');
    end

    numProteins = numel(dataTree);
    if numProteins == 0
        warning('analyzeFoVDistances:EmptyTree', 'dataTree is empty.');
        return;
    end

    % ---------------------------------------------------------------------
    % Thresholds and constants from global config
    % ---------------------------------------------------------------------
    cfg = getEventThresholds();
    blueThresh         = cfg.blue;
    minEventSizePixels = cfg.minEventSize;

    % ---------------------------------------------------------------------
    % Output root: AnalysisDistance in pwd
    % ---------------------------------------------------------------------
    rootDir      = pwd;
    analysisRoot = fullfile(rootDir, 'AnalysisDistance');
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

                    % Load R/B channels
                    [R, ~, B] = loadFoVChannels(fov.channels);

                    if isempty(R)
                        fprintf('No red channel, skipping FoV: %s\n', fov.path);
                        continue;
                    end

                    % Convert to double
                    R = double(R);
                    if ~isempty(B), B = double(B); end

                    % Decide red threshold based on lectin token and protein
                    lectTok = fov.lectinToken;
                    hasSNA  = ~(isempty(lectTok) || strcmp(lectTok, '-'));
                    redThresh = getRedThreshold(proteinName, hasSNA);

                    % Masks
                    redMask = R >= redThresh;
                    if ~isempty(B)
                        blueMask = B >= blueThresh;
                    else
                        blueMask = false(size(R));
                    end

                    % Connected components in red
                    cc = bwconncomp(redMask, 8);

                    % Image size for index → (row,col)
                    imSize = size(R);

                    eventIDs   = [];
                    redX       = [];
                    redY       = [];
                    rbX        = [];
                    rbY        = [];
                    distPixels = [];

                    evCount = 0;
                    for ev = 1:cc.NumObjects
                        pixIdx = cc.PixelIdxList{ev};
                        if numel(pixIdx) < minEventSizePixels
                            continue;
                        end

                        evCount = evCount + 1;

                        % All red pixels in this event
                        [rows, cols] = ind2sub(imSize, pixIdx);
                        Rvals = R(pixIdx);

                        % ---- INTENSITY-WEIGHTED CoG of red pixels ----
                        sumR = sum(Rvals);
                        if sumR > 0
                            CoG_red_x = sum(cols .* Rvals) / sumR;
                            CoG_red_y = sum(rows .* Rvals) / sumR;
                        else
                            % Fallback (should basically never happen)
                            CoG_red_x = mean(cols);
                            CoG_red_y = mean(rows);
                        end

                        % Pixels in this event that are red+blue
                        bVals = blueMask(pixIdx);
                        rbIdx = pixIdx(bVals);
                        if isempty(rbIdx)
                            CoG_rb_x = NaN;
                            CoG_rb_y = NaN;
                            distRB   = NaN;
                        else
                            [rbRows, rbCols] = ind2sub(imSize, rbIdx);
                            Bvals = B(rbIdx);

                            % ---- INTENSITY-WEIGHTED CoG of red+blue pixels (by B) ----
                            sumB = sum(Bvals);
                            if sumB > 0
                                CoG_rb_x = sum(rbCols .* Bvals) / sumB;
                                CoG_rb_y = sum(rbRows .* Bvals) / sumB;
                            else
                                % Fallback to geometric
                                CoG_rb_x = mean(rbCols);
                                CoG_rb_y = mean(rbRows);
                            end

                            dx = CoG_rb_x - CoG_red_x;
                            dy = CoG_rb_y - CoG_red_y;
                            distRB = sqrt(dx.^2 + dy.^2);
                        end

                        eventIDs(evCount)   = ev;         %#ok<AGROW>
                        redX(evCount)       = CoG_red_x;  %#ok<AGROW>
                        redY(evCount)       = CoG_red_y;  %#ok<AGROW>
                        rbX(evCount)        = CoG_rb_x;   %#ok<AGROW>
                        rbY(evCount)        = CoG_rb_y;   %#ok<AGROW>
                        distPixels(evCount) = distRB;     %#ok<AGROW>
                    end

                    if isempty(eventIDs)
                        T = table([], [], [], [], [], [], ...
                                  'VariableNames', {'EventID', ...
                                  'RedX','RedY','RB_X','RB_Y','DistancePixels'});
                    else
                        T = table(eventIDs(:), redX(:), redY(:), ...
                                  rbX(:), rbY(:), distPixels(:), ...
                                  'VariableNames', {'EventID', ...
                                  'RedX','RedY','RB_X','RB_Y','DistancePixels'});
                    end

                    outFile = fullfile(outDateDir, [sanitizeName(fov.folderName) '_distances.xlsx']);
                    try
                        if exist(outFile, 'file')
                            delete(outFile);
                        end
                        writetable(T, outFile);
                    catch ME
                        warning('Failed to write distance Excel for FoV %s: %s', fov.path, ME.message);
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

%% Helper: if TIFF stack, use max projection
function Iout = squeezeFirstPlane(I)
    if ndims(I) > 2
        Iout = max(I, [], 3);
    else
        Iout = I;
    end
end

%% Helper: sanitize FoV folder name for file name
function s = sanitizeName(nameIn)
    s = regexprep(nameIn, '[\/\\\:\*\?\"\<\>\|]', '_');
    s = regexprep(s, '\s+', '_');
end
