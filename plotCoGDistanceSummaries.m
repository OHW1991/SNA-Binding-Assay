function plotCoGDistanceSummaries(dataTree)
%PLOTCOGDISTANCESUMMARIES
%   Reads CoG distance Excel files from:
%       pwd/AnalysisDistance/<protein>/<condition>/<date>/<FoVName>_distances.xlsx
%   and generates:
%
%   1) 2x5 figure:
%        - one subplot per protein (specific order, see below)
%        - X: SNA concentration [mg/ml] (0 for '-')
%        - Y: distance (µm), log-scaled, 10^-3 to 10^1
%        - boxchart + swarmchart + mean (red X)
%
%   2) 2x5 figure:
%        - Low vs High SNA per protein:
%          Low  = '-', 9, 8
%          High = 2, 1, 0
%        - box + swarm + mean + N labels at y = 5
%        - also stores p-values from t-tests Low vs High
%
%   3) 1x1 scatter:
%        - X: putative sialylated sites
%        - Y: Delta D = mean(High) - mean(Low) (µm)
%        - Marker size & color ∝ -log10(p-value) for Low vs High
%        - Blue–white–red colormap
%        - Bootstrap Pearson r over all 8-of-10 subsets (or C(N,8)), shown as text.
%
%   4) 2x2 figure:
%        - tdPCPb vs tdPCPm (Low, High)
%        - NXST1b vs NXST1m (Low, High)
%        - Rows = Low / High, Cols = protein pair
%        - box + swarm + mean + N labels, log-scale
%        - titles annotated with p-values from bacterial vs human t-tests.
%
%   Usage:
%       plotCoGDistanceSummaries(dataTree);

    if nargin < 1 || isempty(dataTree)
        error('plotCoGDistanceSummaries:NoDataTree', ...
              'You must provide the dataTree from mapImageData.');
    end

    numProteins = numel(dataTree);
    if numProteins == 0
        warning('plotCoGDistanceSummaries:EmptyTree', 'dataTree is empty.');
        return;
    end

    pixToUm = 101.61 / 512;  % µm per pixel

    % Tokens and order for grouping
    tokensOrder = {'-','9','8','7','6','5','4','3','2','1','0'};
    numTokens   = numel(tokensOrder);

    lowTokens  = {'-','9','8'};
    highTokens = {'2','1','0'};

    tokenToIdx = containers.Map();
    for i = 1:numTokens
        tokenToIdx(tokensOrder{i}) = i;
    end

    % ----- SNA concentrations per token (mg/ml) -----
    c0 = 2*1.9/17.9;   % highest conc (token '0')
    concMap = containers.Map();
    concMap('-') = 0;
    for k = 0:9
        tok = num2str(k);
        concMap(tok) = c0 / (2^k);
    end
    concLabels = cell(size(tokensOrder));
    for i = 1:numTokens
        tok = tokensOrder{i};
        val = concMap(tok);
        concLabels{i} = sprintf('%.3g', val);
    end

    % AnalysisDistance root (under pwd)
    analysisRoot = fullfile(pwd, 'AnalysisDistance');

    % ----- protein meta (folderName must match dataTree.name) -----
    proteinInfo = struct( ...
        'folderName', {}, 'displayName', {}, 'sites', {});

    proteinInfo(1).folderName  = 'tdPP7-b';
    proteinInfo(1).displayName = 'tdPCPb';
    proteinInfo(1).sites       = 0;

    proteinInfo(2).folderName  = 'NXST-b.V1x1';
    proteinInfo(2).displayName = 'NXST1b';
    proteinInfo(2).sites       = 0;

    proteinInfo(3).folderName  = 'tdPP7-m';
    proteinInfo(3).displayName = 'tdPCPm';
    proteinInfo(3).sites       = 2;

    proteinInfo(4).folderName  = 'Fetuin';
    proteinInfo(4).displayName = 'Fetuin';
    proteinInfo(4).sites       = 4;

    proteinInfo(5).folderName  = 'NXST-m.V1x1';
    proteinInfo(5).displayName = 'NXST1m';
    proteinInfo(5).sites       = 7;

    proteinInfo(6).folderName  = 'NXST-m.V2x1';
    proteinInfo(6).displayName = 'NXST2m';
    proteinInfo(6).sites       = 7;

    proteinInfo(7).folderName  = 'NXST-m.V1x2';
    proteinInfo(7).displayName = 'tdNXST1m';
    proteinInfo(7).sites       = 12;

    proteinInfo(8).folderName  = 'ACE2';
    proteinInfo(8).displayName = 'ACE2';
    proteinInfo(8).sites       = 9;

    proteinInfo(9).folderName  = 'GYPA';
    proteinInfo(9).displayName = 'GYPA';
    proteinInfo(9).sites       = 15;

    proteinInfo(10).folderName  = 'LAMP1';
    proteinInfo(10).displayName = 'LAMP1';
    proteinInfo(10).sites       = 21;

    folderToMetaIdx = containers.Map('KeyType','char','ValueType','double');
    for i = 1:numel(proteinInfo)
        folderToMetaIdx(proteinInfo(i).folderName) = i;
    end

    % Desired panel order (folderName)
    desiredOrderFolders = { ...
        'tdPP7-b', 'NXST-b.V1x1', 'NXST-m.V2x1', 'Fetuin', 'ACE2', ...
        'tdPP7-m', 'NXST-m.V1x1', 'NXST-m.V1x2', 'GYPA', 'LAMP1'};

    % map folderName → index in dataTree
    folderToIdx = containers.Map('KeyType','char','ValueType','double');
    for p = 1:numProteins
        folderToIdx(dataTree(p).name) = p;
    end

    % ---------------------------------------------------------------------
    % Aggregate distances from Excel: distancesCells{p, t}
    % ---------------------------------------------------------------------
    distancesCells = cell(numProteins, numTokens);

    for p = 1:numProteins
        protein     = dataTree(p);
        proteinName = protein.name;

        for c = 1:numel(protein.conditions)
            cond     = protein.conditions(c);
            condName = cond.name;

            for d = 1:numel(cond.dates)
                dateBlock = cond.dates(d);
                dateName  = dateBlock.name;

                for f = 1:numel(dateBlock.fovs)
                    fov = dateBlock.fovs(f);

                    lectTok = fov.lectinToken;
                    if isempty(lectTok)
                        lectTok = '-';
                    end
                    if ~isKey(tokenToIdx, lectTok)
                        continue;
                    end
                    tokIdx = tokenToIdx(lectTok);

                    fovFileName = [sanitizeName(fov.folderName) '_distances.xlsx'];
                    distFile = fullfile(analysisRoot, proteinName, condName, dateName, fovFileName);
                    if ~isfile(distFile)
                        continue;
                    end

                    try
                        T = readtable(distFile);
                    catch
                        warning('Failed to read %s', distFile);
                        continue;
                    end

                    if ~ismember('DistancePixels', T.Properties.VariableNames)
                        warning('File %s lacks DistancePixels column', distFile);
                        continue;
                    end

                    dPix = T.DistancePixels(:);
                    dPix = dPix(~isnan(dPix) & dPix > 0);
                    if isempty(dPix)
                        continue;
                    end

                    dUm = dPix * pixToUm;

                    if isempty(distancesCells{p, tokIdx})
                        distancesCells{p, tokIdx} = dUm(:)';
                    else
                        distancesCells{p, tokIdx} = [distancesCells{p, tokIdx}, dUm(:)'];
                    end
                end
            end
        end

        fprintf('Aggregated distances from Excel for protein %d: %s\n', p, proteinName);
    end

    % ---------------------------------------------------------------------
    % 1) 2x5: per-concentration distributions
    % ---------------------------------------------------------------------
    fig1 = figure('Name','CoG Distances per SNA Conc','Color','w');
    set(fig1, 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);

    for k = 1:min(10, numel(desiredOrderFolders))
        subplot(2,5,k); hold on;

        if ~isKey(folderToIdx, desiredOrderFolders{k})
            title(desiredOrderFolders{k});
            formatAxesDistance();
            continue;
        end
        pIdx = folderToIdx(desiredOrderFolders{k});

        allVals   = [];
        allGroups = categorical([]);

        for t = 1:numTokens
            vals = distancesCells{pIdx, t};
            if isempty(vals), continue; end
            % use concentration labels as category names
            labs = repmat(categorical(concLabels(t), concLabels), numel(vals), 1);
            allVals   = [allVals;   vals(:)];
            allGroups = [allGroups; labs];
        end

        if isempty(allVals)
            title(getProteinLabel(dataTree, proteinInfo, pIdx));
            formatAxesDistance();
            continue;
        end

        boxchart(allGroups, allVals, 'BoxWidth',0.5);
        swarmchart(double(allGroups), allVals, 10, 'filled', ...
            'MarkerFaceAlpha',0.5, ...
            'XJitter','density', ...
            'XJitterWidth',0.4);

        % Means per token
        for t = 1:numTokens
            vals = distancesCells{pIdx, t};
            vals = vals(~isnan(vals) & vals > 0);
            if isempty(vals), continue; end
            m = mean(vals);
            plot(t, m, 'xr', 'MarkerSize',10, 'LineWidth',1.5);
        end

        title(getProteinLabel(dataTree, proteinInfo, pIdx));
        xlabel('SNA Conc. [mg/ml]');
        formatAxesDistance();
    end

    % ---------------------------------------------------------------------
    % 2) 2x5: Low vs High  + t-tests (Low vs High)
    % ---------------------------------------------------------------------
    meanLow   = nan(numProteins,1);
    meanHigh  = nan(numProteins,1);
    pLowHigh  = nan(numProteins,1);   % p-values for Low vs High

    fig2 = figure('Name','Low vs High SNA Distance per Protein','Color','w');
    set(fig2, 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);

    for k = 1:min(10, numel(desiredOrderFolders))
        subplot(2,5,k); hold on;

        if ~isKey(folderToIdx, desiredOrderFolders{k})
            title(desiredOrderFolders{k});
            formatAxesDistance();
            continue;
        end
        pIdx = folderToIdx(desiredOrderFolders{k});

        % Collect low / high values
        lowVals  = collectTokens(distancesCells, pIdx, tokensOrder, lowTokens);
        highVals = collectTokens(distancesCells, pIdx, tokensOrder, highTokens);

        lowVals  = lowVals(~isnan(lowVals) & lowVals > 0);
        highVals = highVals(~isnan(highVals) & highVals > 0);

        if ~isempty(lowVals),  meanLow(pIdx)  = mean(lowVals);  end
        if ~isempty(highVals), meanHigh(pIdx) = mean(highVals); end

        % t-test Low vs High
        if numel(lowVals) > 1 && numel(highVals) > 1
            [~, p] = ttest2(lowVals, highVals);
            pLowHigh(pIdx) = p;
        end

        % Box + swarm
        cats = categorical({'Low','High'}, {'Low','High'});
        vals = [lowVals(:); highVals(:)];
        groups = [repmat(cats(1), numel(lowVals), 1); ...
            repmat(cats(2), numel(highVals),1)];

        if isempty(vals)
            title(getProteinLabel(dataTree, proteinInfo, pIdx));
            formatAxesDistance();
            continue;
        end

        boxchart(groups, vals, 'BoxWidth',0.5);
        swarmchart(double(groups), vals, 10, 'filled', ...
            'MarkerFaceAlpha',0.5, ...
            'XJitter','density', ...
            'XJitterWidth',0.4);

        % Means
        if ~isempty(lowVals)
            plot(1, mean(lowVals), 'xr', 'MarkerSize',10, 'LineWidth',1.5);
            text(1, 5, sprintf('N=%d', numel(lowVals)), ...
                'HorizontalAlignment','center', 'VerticalAlignment','bottom');
        end
        if ~isempty(highVals)
            plot(2, mean(highVals), 'xr', 'MarkerSize',10, 'LineWidth',1.5);
            text(2, 5, sprintf('N=%d', numel(highVals)), ...
                'HorizontalAlignment','center', 'VerticalAlignment','bottom');
        end

        title(getProteinLabel(dataTree, proteinInfo, pIdx));
        xlabel('SNA group');
        formatAxesDistance();

        % ***** p-value at bottom centre (this is the new bit) *****
        if ~isnan(pLowHigh(pIdx))
            text(0.5, 0.02, sprintf('p=%.2g', pLowHigh(pIdx)), ...
                'Units','normalized', ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom');
        end
    end


    % ---------------------------------------------------------------------
    % 3) Scatter: Delta D vs putative sialylated sites + bootstrap r
    % ---------------------------------------------------------------------
    fig3 = figure('Name','Delta Distance vs Putative Sialylated Sites','Color','w');
    set(fig3, 'Units', 'normalized', 'OuterPosition', [0.2 0.2 0.4 0.5]);

    x_sites = [];
    y_delta = [];
    labels  = {};
    pvals   = [];

    for pIdx = 1:numProteins
        protName = dataTree(pIdx).name;
        if ~isKey(folderToMetaIdx, protName), continue; end
        idxMeta = folderToMetaIdx(protName);
        if isnan(meanLow(pIdx)) || isnan(meanHigh(pIdx)), continue; end

        x_sites(end+1,1) = proteinInfo(idxMeta).sites; %#ok<AGROW>
        y_delta(end+1,1) = abs(meanHigh(pIdx) - meanLow(pIdx));  %#ok<AGROW>
        labels{end+1,1}  = proteinInfo(idxMeta).displayName; %#ok<AGROW>
        pvals(end+1,1)   = pLowHigh(pIdx); %#ok<AGROW>
    end

    % -log10 p-values (for size & color)
    pvals(isnan(pvals)) = 1;                 % treat NaN as p=1 (non-sig)
    pMag = -log10(pvals);
    maxMag = max(pMag);
    if maxMag == 0
        sizeScale = ones(size(pMag));
    else
        sizeScale = pMag / maxMag;
    end
    markerSizes = 30 + 40*sizeScale;         % base size + scaled

    % blue-white-red colormap
    cmapSize = 256;
    baseCmap = [0 0 1; 1 1 1; 1 0 0];        % blue → white → red
    xC = [0 0.5 1];
    xq = linspace(0,1,cmapSize);
    cmap = [interp1(xC, baseCmap(:,1), xq)', ...
            interp1(xC, baseCmap(:,2), xq)', ...
            interp1(xC, baseCmap(:,3), xq)'];

    %scatter(x_sites, y_delta, markerSizes, pMag*2, 'filled', 'MarkerEdgeColor', 'k');
    scatter(x_sites, y_delta, markerSizes*2, pMag, 'filled', 'MarkerEdgeColor', 'k');
    colormap(cmap);
    cb = colorbar;
    ylabel(cb, '-log_{10}(p) for Low vs High');
    xticks(0:3:24);
    xlim([-0.5,max(x_sites)+4]);
    ylim([0,max(y_delta)+0.05]);

    xlabel('Putative sialylated sites');
    ylabel('\Delta Distance (High - Low) (\mum)');
    title('\Delta D vs Putative sialylated sites');
    grid on; hold on; box on;

    for i = 1:numel(x_sites)
        text(x_sites(i)+0.2, y_delta(i), labels{i}, 'FontSize',8);
    end

    % Bootstrap Pearson correlation (all 8-of-N subsets)
    N = numel(x_sites);
    if N >= 8
        combIdx = nchoosek(1:N, 8);
        rVals   = nan(size(combIdx,1),1);
        for i = 1:size(combIdx,1)
            xi = x_sites(combIdx(i,:));
            yi = y_delta(combIdx(i,:));
            r  = corr(xi, yi, 'type','Pearson','rows','complete');
            rVals(i) = r;
        end
        rMean = mean(rVals);
        rStd  = std(rVals);

        xPos = min(x_sites) + 0.05*(max(x_sites) - min(x_sites));
        yPos = min(y_delta) + 0.05*(max(y_delta) - min(y_delta));

        text(xPos, yPos, ...
            sprintf('Bootstrap Pearson r (8-of-%d): %.2f \\pm %.2f', N, rMean, rStd), ...
            'FontSize', 9, 'FontWeight','bold', ...
            'BackgroundColor','w','EdgeColor',[0.7 0.7 0.7]);
    end

    % ---------------------------------------------------------------------
    % 4) 2x2: bacterial vs human pairs (Low/High)
    % ---------------------------------------------------------------------
    findProtIdx = @(fname) find(strcmp({dataTree.name}, fname), 1, 'first');

    tdPP7b_idx = findProtIdx('tdPP7-b');
    tdPP7m_idx = findProtIdx('tdPP7-m');
    NXSTb_idx  = findProtIdx('NXST-b.V1x1');
    NXSTm_idx  = findProtIdx('NXST-m.V1x1');

    fig4 = figure('Name','Bacterial vs Human (Low/High)','Color','w');
    set(fig4, 'Units', 'normalized', 'OuterPosition', [0.1 0.1 0.5 0.8]);

    % Row 1 = Low, Row 2 = High; Col 1 = tdPCP, Col 2 = NXST1
    subplot(2,2,1); hold on;
    plotBactVsHumanPanel(distancesCells, tokensOrder, lowTokens, ...
        tdPP7b_idx, tdPP7m_idx, 'tdPCPb vs tdPCPm - Low conc');

    subplot(2,2,3); hold on;
    plotBactVsHumanPanel(distancesCells, tokensOrder, highTokens, ...
        tdPP7b_idx, tdPP7m_idx, 'tdPCPb vs tdPCPm - High conc');

    subplot(2,2,2); hold on;
    plotBactVsHumanPanel(distancesCells, tokensOrder, lowTokens, ...
        NXSTb_idx, NXSTm_idx, 'NXST1b vs NXST1m - Low conc');

    subplot(2,2,4); hold on;
    plotBactVsHumanPanel(distancesCells, tokensOrder, highTokens, ...
        NXSTb_idx, NXSTm_idx, 'NXST1b vs NXST1m - High conc');

    % ---------------------------------------------------------------------
    % 5) 4x1: bacterial vs human boxplots (for panel D layout)
    % ---------------------------------------------------------------------
    fig5 = figure('Name','Bacterial vs Human (4x1 for panel D)','Color','w');

    % Make it a narrow tall strip, roughly matching an A4 column
    set(fig5, 'Units','centimeters');
    % [left bottom width height] – tweak width/height if you like
    set(fig5, 'Position', [2 2 6 18]);

    % Top to bottom:
    % 1) tdPCP  Low
    % 2) tdPCP  High
    % 3) NXST1  Low
    % 4) NXST1  High
    %
    % Only the bottom subplot will show x-tick labels and xlabel.

    % 1) tdPCP Low
    subplot(4,1,1); hold on;
    plotBactVsHumanPanelTall(distancesCells, tokensOrder, lowTokens, ...
        tdPP7b_idx, tdPP7m_idx, 'tdPCP  (Low SNA)', false);

    % 2) tdPCP High
    subplot(4,1,2); hold on;
    plotBactVsHumanPanelTall(distancesCells, tokensOrder, highTokens, ...
        tdPP7b_idx, tdPP7m_idx, 'tdPCP  (High SNA)', false);

    % 3) NXST1 Low
    subplot(4,1,3); hold on;
    plotBactVsHumanPanelTall(distancesCells, tokensOrder, lowTokens, ...
        NXSTb_idx, NXSTm_idx, 'NXST1 (Low SNA)', false);

    % 4) NXST1 High (bottom – show x-axis labels here)
    subplot(4,1,4); hold on;
    plotBactVsHumanPanelTall(distancesCells, tokensOrder, highTokens, ...
        NXSTb_idx, NXSTm_idx, 'NXST1 (High SNA)', true);

end


%% ----------------- Helpers -----------------
function s = sanitizeName(nameIn)
    s = regexprep(nameIn, '[\/\\\:\*\?\"\<\>\|]', '_');
    s = regexprep(s, '\s+', '_');
end

function vals = collectTokens(distancesCells, pIdx, tokensOrder, tokenNames)
    vals = [];
    for i = 1:numel(tokenNames)
        tName = tokenNames{i};
        tIdx  = find(strcmp(tokensOrder, tName), 1, 'first');
        if isempty(tIdx), continue; end
        v = distancesCells{pIdx, tIdx};
        if ~isempty(v)
            vals = [vals, v(:)']; %#ok<AGROW>
        end
    end
end

function lbl = getProteinLabel(dataTree, proteinInfo, pIdx)
    protName = dataTree(pIdx).name;
    lbl = protName;
    for i = 1:numel(proteinInfo)
        if strcmp(proteinInfo(i).folderName, protName)
            lbl = proteinInfo(i).displayName;
            return;
        end
    end
end

function formatAxesDistance()
    set(gca,'YScale','log','YLim',[1e-4 1e1],'YTick',10.^(-4:1));
    ylabel('Distance (\mum)');
    box on;
end

function plotBactVsHumanPanel(distancesCells, tokensOrder, whichTokens, idxBact, idxHuman, panelTitle)
    if isempty(idxBact) || isempty(idxHuman) || isnan(idxBact) || isnan(idxHuman)
        title([panelTitle ' (missing protein index)']);
        formatAxesDistance();
        return;
    end

    valsB = collectTokens(distancesCells, idxBact, tokensOrder, whichTokens);
    valsH = collectTokens(distancesCells, idxHuman, tokensOrder, whichTokens);

    valsB = valsB(~isnan(valsB) & valsB > 0);
    valsH = valsH(~isnan(valsH) & valsH > 0);

    cats   = categorical({'bacterial','human'}, {'bacterial','human'});
    vals   = [valsB(:); valsH(:)];
    groups = [repmat(cats(1), numel(valsB), 1); ...
              repmat(cats(2), numel(valsH), 1)];

    if isempty(vals)
        title(panelTitle);
        formatAxesDistance();
        return;
    end

    boxchart(groups, vals, 'BoxWidth',0.5);
    swarmchart(double(groups), vals, 10, 'filled', ...
    'MarkerFaceAlpha',0.5, ...
    'XJitter','density', ...
    'XJitterWidth',0.4);

    % Means and N labels at y=5
    if ~isempty(valsB)
        plot(1, mean(valsB), 'xr', 'MarkerSize',10, 'LineWidth',1.5);
        text(1, 5, sprintf('N=%d', numel(valsB)), ...
            'HorizontalAlignment','center', 'VerticalAlignment','bottom');
    end
    if ~isempty(valsH)
        plot(2, mean(valsH), 'xr', 'MarkerSize',10, 'LineWidth',1.5);
        text(2, 5, sprintf('N=%d', numel(valsH)), ...
            'HorizontalAlignment','center', 'VerticalAlignment','bottom');
    end

    % t-test between bacterial and human
    pBH = NaN;
    if numel(valsB) > 1 && numel(valsH) > 1
        [~, pBH] = ttest2(valsB, valsH);
    end

    if ~isnan(pBH)
        title(sprintf('%s (p=%.2g)', panelTitle, pBH));
    else
        title(panelTitle);
    end

    xlabel('Origin');
    formatAxesDistance();
end

function plotBactVsHumanPanelTall(distancesCells, tokensOrder, whichTokens, ...
                                  idxBact, idxHuman, panelTitle, showXLabels)
    % Same logic as plotBactVsHumanPanel, but:
    %  - optional x-axis labels/ticks (for stacked 4×1 layout)
    %  - slightly tighter titles for panel D insertion

    if isempty(idxBact) || isempty(idxHuman) || isnan(idxBact) || isnan(idxHuman)
        title([panelTitle ' (missing protein index)']);
        formatAxesDistance();
        if ~showXLabels
            set(gca,'XTickLabel',[]); xlabel('');
        end
        return;
    end

    valsB = collectTokens(distancesCells, idxBact, tokensOrder, whichTokens);
    valsH = collectTokens(distancesCells, idxHuman, tokensOrder, whichTokens);

    valsB = valsB(~isnan(valsB) & valsB > 0);
    valsH = valsH(~isnan(valsH) & valsH > 0);

    cats   = categorical({'bacterial','human'}, {'bacterial','human'});
    vals   = [valsB(:); valsH(:)];
    groups = [repmat(cats(1), numel(valsB), 1); ...
              repmat(cats(2), numel(valsH), 1)];

    if isempty(vals)
        title(panelTitle);
        formatAxesDistance();
        if ~showXLabels
            set(gca,'XTickLabel',[]); xlabel('');
        end
        return;
    end

    boxchart(groups, vals, 'BoxWidth',0.5);
    swarmchart(double(groups), vals, 10, 'filled', ...
        'MarkerFaceAlpha',0.5, ...
        'XJitter','density', ...
        'XJitterWidth',0.4);

    % Means and N labels at y = 5 µm (same as original)
    if ~isempty(valsB)
        plot(1, mean(valsB), 'xr', 'MarkerSize',10, 'LineWidth',1.5);
        text(1, 5, sprintf('N=%d', numel(valsB)), ...
            'HorizontalAlignment','center', 'VerticalAlignment','bottom');
    end
    if ~isempty(valsH)
        plot(2, mean(valsH), 'xr', 'MarkerSize',10, 'LineWidth',1.5);
        text(2, 5, sprintf('N=%d', numel(valsH)), ...
            'HorizontalAlignment','center', 'VerticalAlignment','bottom');
    end

    % t-test between bacterial and human
    pBH = NaN;
    if numel(valsB) > 1 && numel(valsH) > 1
        [~, pBH] = ttest2(valsB, valsH);
    end

    if ~isnan(pBH)
        title(sprintf('%s (p=%.2g)', panelTitle, pBH));
    else
        title(panelTitle);
    end

    % Y-axis formatting (log-scale etc.)
    formatAxesDistance();

    % X-axis labels only on bottom panel
    if showXLabels
        xlabel('Origin');
    else
        xlabel('');
        set(gca,'XTickLabel',[]);
    end
end
