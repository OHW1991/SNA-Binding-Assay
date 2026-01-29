function makeFoVDebugFigures(dataTree, imageRoot)
%MAKEFOVDEBUGFIGURES
% For each FoV in dataTree, creates a 2x4 panel figure:
%
%   R   G   Rn  Gn
%   B   C   Bn  Cn
%
% Left 3 panels (R,G,B) = raw channels:
%   - shown with channel-specific colormap (red/green/blue)
%   - colorbar from 0 to 65535
%
% Right 3 panels (Rn,Gn,Bn) = normalised channels:
%   - same channel-specific colormap
%   - colorbar from 0 to 1
%
% C and Cn are RGB composites (no colormap / colorbar).
%
% Figures are saved into:
%   pwd/FoV Panels/<protein>/<condition>/<date>/<FoVFolder>/<FoVName>_FoVPanels.[pdf|jpg]
%
% Usage:
%   makeFoVDebugFigures(dataTree)
%   makeFoVDebugFigures(dataTree, 'C:\path\to\ImageData')

    if nargin < 1 || isempty(dataTree)
        error('makeFoVDebugFigures:NoDataTree', ...
              'You must provide the dataTree from mapImageData.');
    end

    if nargin < 2 || isempty(imageRoot)
        imageRoot = fullfile(pwd, 'ImageData');
    end

    if ~isfolder(imageRoot)
        error('makeFoVDebugFigures:BadRoot', ...
              'Image root folder not found: %s', imageRoot);
    end

    % Root for FoV panel figures (sibling of ImageData)
    fovRoot = fullfile(pwd, 'FoV Panels');
    if ~exist(fovRoot, 'dir')
        mkdir(fovRoot);
    end

    numProteins = numel(dataTree);
    if numProteins == 0
        warning('makeFoVDebugFigures:EmptyTree', 'dataTree is empty.');
        return;
    end

    for p = 1:numProteins
        protein  = dataTree(p);
        protName = protein.name;

        for c = 1:numel(protein.conditions)
            cond     = protein.conditions(c);
            condName = cond.name;

            for d = 1:numel(cond.dates)
                dateBlock = cond.dates(d);
                dateName  = dateBlock.name;

                for f = 1:numel(dateBlock.fovs)
                    fov = dateBlock.fovs(f);
                    fovFolderName = fov.folderName;

                    % Full path to the FoV folder under ImageData
                    fovFolder = fullfile(imageRoot, protName, condName, dateName, fovFolderName);
                    if ~isfolder(fovFolder)
                        warning('FoV folder not found: %s', fovFolder);
                        continue;
                    end

                    % Find c1/c2/c3 TIFFs
                    c1Path = findChannelTiff(fovFolder, 'c1');
                    c2Path = findChannelTiff(fovFolder, 'c2');
                    c3Path = findChannelTiff(fovFolder, 'c3');

                    if any(cellfun(@isempty, {c1Path, c2Path, c3Path}))
                        warning('Missing one or more channel TIFFs in %s (c1=%s, c2=%s, c3=%s)', ...
                            fovFolder, logicalToYesNo(~isempty(c1Path)), ...
                            logicalToYesNo(~isempty(c2Path)), logicalToYesNo(~isempty(c3Path)));
                        continue;
                    end

                    try
                        R_raw = imread(c1Path);   % likely uint16
                        G_raw = imread(c2Path);
                        B_raw = imread(c3Path);
                    catch ME
                        warning('Failed to read TIFFs for FoV "%s": %s', ...
                                fovFolderName, ME.message);
                        continue;
                    end

                    % Double versions for normalisation/composite
                    R = im2double(R_raw);
                    G = im2double(G_raw);
                    B = im2double(B_raw);

                    % Normalized channels [0,1]
                    Rn = normalizeChannel(R);
                    Gn = normalizeChannel(G);
                    Bn = normalizeChannel(B);

                    % Composites (double RGB)
                    C  = cat(3, R, G, B);
                    Cn = cat(3, Rn, Gn, Bn);

                    % Output dir: FoV Panels / protein / condition / date / FoVFolder
                    outDir = fullfile(fovRoot, protName, condName, dateName, fovFolderName);
                    if ~exist(outDir, 'dir')
                        mkdir(outDir);
                    end

                    % Make figure (non-visible for speed)
                    fig = figure('Visible','off', 'Color','w');
                    set(fig, 'Units','normalized', 'OuterPosition',[0 0 1 1]);

                    % Layout:
                    % R   G   Rn  Gn
                    % B   C   Bn  Cn
                    t = tiledlayout(2,4, 'Padding','compact', 'TileSpacing','compact');

                    % --- Top row: R, G, Rn, Gn ---
                    % R raw
                    showChan(R_raw, 'R', 'raw', 'R');
                    % G raw
                    showChan(G_raw, 'G', 'raw', 'G');
                    % R normalised
                    showChan(Rn, 'Rn', 'norm', 'R');
                    % G normalised
                    showChan(Gn, 'Gn', 'norm', 'G');

                    % --- Bottom row: B, C, Bn, Cn ---
                    % B raw
                    showChan(B_raw, 'B', 'raw', 'B');
                    % Composite C
                    showRGB(C, 'C');
                    % B normalised
                    showChan(Bn, 'Bn', 'norm', 'B');
                    % Composite Cn
                    showRGB(Cn, 'Cn');

                    title(t, fovFolderName, 'Interpreter','none');

                    % Build filename
                    baseName = [sanitizeName(fovFolderName) '_FoVPanels'];
                    pdfFile  = fullfile(outDir, [baseName '.pdf']);
                    jpgFile  = fullfile(outDir, [baseName '.jpg']);

                    % Save
                    try
                        exportgraphics(fig, pdfFile, 'ContentType','vector');
                    catch
                        saveas(fig, pdfFile);
                    end
                    try
                        exportgraphics(fig, jpgFile, 'Resolution',300);
                    catch
                        saveas(fig, jpgFile);
                    end

                    close(fig);
                end
            end
        end
    end

    fprintf('FoV panel figures saved under: %s\n', fovRoot);
end

%% ---- helpers ----

function pathOut = findChannelTiff(fovFolder, chanTag)
    % Find first TIFF containing chanTag (e.g. 'c1','c2','c3')
    pathOut = '';
    patt1 = fullfile(fovFolder, ['*' chanTag '*.tif']);
    patt2 = fullfile(fovFolder, ['*' chanTag '*.tiff']);

    d1 = dir(patt1);
    d2 = dir(patt2);

    if ~isempty(d1)
        pathOut = fullfile(fovFolder, d1(1).name);
    elseif ~isisempty(d2)
        pathOut = fullfile(fovFolder, d2(1).name);
    end
end

function s = logicalToYesNo(tf)
    if tf
        s = 'yes';
    else
        s = 'no';
    end
end

function imgN = normalizeChannel(img)
    maxVal = max(img(:));
    if maxVal > 0
        imgN = img ./ maxVal;
    else
        imgN = img;
    end
end

function showChan(img, ttl, mode, chan)
    % img  = raw (uint16/double) or normalised
    % mode = 'raw'  -> caxis [0 65535]
    %      = 'norm' -> caxis [0 1]
    % chan = 'R','G','B' for colormap choice

    nexttile;
    imagesc(img);
    axis image off;

    switch upper(chan)
        case 'R'
            cmap = makeChannelColormap('R');
        case 'G'
            cmap = makeChannelColormap('G');
        case 'B'
            cmap = makeChannelColormap('B');
        otherwise
            cmap = gray(256);
    end
    colormap(gca, cmap);

    switch lower(mode)
        case 'raw'
            caxis([0 65535]);
        case 'norm'
            caxis([0 1]);
        otherwise
            % default: auto
    end

    colorbar;
    title(ttl, 'Interpreter','none');
end

function showRGB(img, ttl)
    nexttile;
    imagesc(img);
    axis image off;
    title(ttl, 'Interpreter','none');
end

function cmap = makeChannelColormap(chan)
    % Simple black→pure-color colormap
    n = 256;
    r = zeros(n,1);
    g = zeros(n,1);
    b = zeros(n,1);
    switch upper(chan)
        case 'R'
            r = linspace(0,1,n)';
        case 'G'
            g = linspace(0,1,n)';
        case 'B'
            b = linspace(0,1,n)';
    end
    cmap = [r g b];
end

function s = sanitizeName(nameIn)
    % Make a filesystem-safe name from FoV folder name
    s = regexprep(nameIn, '[\/\\\:\*\?\"\<\>\|]', '_');
    s = regexprep(s, '\s+', '_');
end
