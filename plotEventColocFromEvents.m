function plotEventColocFromEvents(dataTree)
%PLOTEVENTCOLOCFROMEVENTS
%   Event-level colocalization vs SNA conc, Hill fits, -ΔΔG vs sites (ref=tdPCPb),
%   and heatmaps.
%
%   Event categories per event:
%     R   = red-only
%     RG  = red+green
%     RB  = red+blue
%     RGB = red+green+blue
%
%   Total red+ pixels per event:
%     N_ev = R + RG + RB + RGB
%
%   Fractions per event:
%     fB = (RB + RGB)/N_ev     (blue)
%     fG = (RG + RGB)/N_ev     (green)
%
%   Event classification:
%     coloc-blue only:    fB > 0.15 & fG <= 0.75
%     coloc-green only:   fG > 0.75 & fB <= 0.15
%     coloc-all:          fB > 0.15 & fG > 0.75
%     no coloc:           otherwise
%
%   Per protein × SNA token:
%     N_events, N_no, N_G, N_B, N_All  → fractions & error bars
%
%   - For concentration axes:
%       '-' → 0
%       '0' → c0 = 2*1.9/17.9 mg/ml
%       '1'..'9' → c0 / 2^k
%
%   - For -ΔΔG:
%       ref protein = tdPCPb (folder 'tdPP7-b')
%       -ΔΔG_i = ln(Kd_ref / Kd_i)
%
%   Heatmaps use SNA concentrations (mg/ml) on x-axis, labels rounded
%   to 4 decimals (0 → "0"), and stretched red→green / red→blue colormaps.
%
%   Usage:
%     plotEventColocFromEvents(dataTree);

    if nargin < 1 || isempty(dataTree)
        error('plotEventColocFromEvents:NoDataTree', ...
              'You must provide the dataTree from mapImageData.');
    end

    % -------------------------------------------------------------------------
    % Fit options
    % -------------------------------------------------------------------------
    forceHillN1 = true;   % set true to force Hill n = 1

    numProteins = numel(dataTree);
    if numProteins == 0
        warning('plotEventColocFromEvents:EmptyTree', 'dataTree is empty.');
        return;
    end

    % ---------- SNA tokens, order, and concentrations ----------
    tokensOrder = {'-','9','8','7','6','5','4','3','2','1','0'};
    numTokens   = numel(tokensOrder);

    tokenToIdx = containers.Map();
    for i = 1:numTokens
        tokenToIdx(tokensOrder{i}) = i;
    end

    % SNA concentrations [mg/ml]
    c0 = 2*1.9/17.9;   % highest conc
    concMap = containers.Map();
    concMap('-') = 0;
    for k = 0:9
        tok = num2str(k);
        concMap(tok) = c0 / (2^k);
    end
    concVals = zeros(1,numTokens);
    for i = 1:numTokens
        concVals(i) = concMap(tokensOrder{i});
    end

    % For plotting on log scale, replace 0 with half of smallest >0
    minNonZero = min(concVals(concVals>0));
    concPlot   = concVals;
    concPlot(concPlot==0) = minNonZero/2;

    % Heatmap X labels: mg/ml, 4 digits, 0 → "0"
    heatLabels = cell(1,numTokens);
    for i = 1:numTokens
        if concVals(i) == 0
            heatLabels{i} = '0';
        else
            heatLabels{i} = sprintf('%.4f', concVals(i));
        end
    end

    % ---------- Analysis root ----------
    analysisRoot = fullfile(pwd, 'Analysis');

    % ---------- Protein meta & desired order ----------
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
    proteinInfo(8).sites       = 9;   % corrected

    proteinInfo(9).folderName  = 'GYPA';
    proteinInfo(9).displayName = 'GYPA';
    proteinInfo(9).sites       = 15;

    proteinInfo(10).folderName  = 'LAMP1';
    proteinInfo(10).displayName = 'LAMP1';
    proteinInfo(10).sites       = 21;

    % Order for 2x5 plots (same as pixel function)
    desiredOrderFolders = { ...
        'tdPP7-b', 'NXST-b.V1x1', 'NXST-m.V2x1', 'Fetuin', 'ACE2', ...
        'tdPP7-m', 'NXST-m.V1x1', 'NXST-m.V1x2', 'GYPA', 'LAMP1'};

    % Heatmap row order
    heatmapOrderFolders = { ...
        'tdPP7-b', 'NXST-b.V1x1', 'tdPP7-m', 'Fetuin', ...
        'NXST-m.V1x1', 'NXST-m.V2x1', 'ACE2', 'NXST-m.V1x2', ...
        'GYPA', 'LAMP1'};

    folderToIdx = containers.Map('KeyType','char','ValueType','double');
    for p = 1:numProteins
        folderToIdx(dataTree(p).name) = p;
    end

    x_sites = nan(numProteins,1);
    for p = 1:numProteins
        x_sites(p) = getSitesForProtein(dataTree(p).name, proteinInfo);
    end

    % Reference protein index for ddG: tdPCPb (tdPP7-b)
    idxRef = find(strcmp({dataTree.name}, 'tdPP7-b'), 1, 'first');

    % ---------- Aggregation: event counts (protein x token) ----------
    N_events = zeros(numProteins, numTokens);
    N_no     = zeros(numProteins, numTokens);
    N_G      = zeros(numProteins, numTokens);
    N_B      = zeros(numProteins, numTokens);
    N_All    = zeros(numProteins, numTokens);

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
                    if isempty(lectTok), lectTok = '-'; end
                    if ~isKey(tokenToIdx, lectTok), continue; end
                    tokIdx = tokenToIdx(lectTok);

                    fovFileName = [sanitizeName(fov.folderName) '_events.xlsx'];
                    eventsFile  = fullfile(analysisRoot, proteinName, condName, dateName, fovFileName);
                    if ~isfile(eventsFile)
                        altFile = fullfile(analysisRoot, proteinName, condName, dateName, ...
                                           [sanitizeName(fov.folderName) '.xlsx']);
                        if isfile(altFile)
                            eventsFile = altFile;
                        else
                            continue;
                        end
                    end

                    try
                        T = readtable(eventsFile);
                    catch
                        warning('Failed to read %s', eventsFile);
                        continue;
                    end

                    cols = detectColumnsFromTable(T);
                    if isempty(cols)
                        warning('Could not detect R/RG/RB/RGB columns in %s', eventsFile);
                        continue;
                    end

                    R   = double(T.(cols.colR)(:));
                    RG  = double(T.(cols.colRG)(:));
                    RB  = double(T.(cols.colRB)(:));
                    RGB = double(T.(cols.colRGB)(:));

                    N_ev = R + RG + RB + RGB;
                    valid = N_ev > 0;

                    R   = R(valid);
                    RG  = RG(valid);
                    RB  = RB(valid);
                    RGB = RGB(valid);
                    N_ev = N_ev(valid);

                    if isempty(N_ev)
                        continue;
                    end

                    % per-event fractions
                    fB = (RB + RGB) ./ N_ev;
                    fG = (RG + RGB) ./ N_ev;

                    isBlue  = fB > 0.15;
                    isGreen = fG > 0.75;

                    isAll   = isBlue & isGreen;
                    isBonly = isBlue & ~isGreen;
                    isGonly = ~isBlue & isGreen;
                    isNone  = ~isBlue & ~isGreen;

                    N_evEvents = numel(N_ev);

                    N_events(p, tokIdx) = N_events(p, tokIdx) + N_evEvents;
                    N_no(p, tokIdx)     = N_no(p, tokIdx)     + sum(isNone);
                    N_G(p, tokIdx)      = N_G(p, tokIdx)      + sum(isGonly);
                    N_B(p, tokIdx)      = N_B(p, tokIdx)      + sum(isBonly);
                    N_All(p, tokIdx)    = N_All(p, tokIdx)    + sum(isAll);
                end
            end
        end

        fprintf('Aggregated event colocalization for protein %d: %s\n', p, proteinName);
    end

    % ---------- Fractions and error bars ----------
    fracNo  = N_no  ./ N_events;
    fracG   = N_G   ./ N_events;
    fracB   = N_B   ./ N_events;
    fracAll = N_All ./ N_events;

    percNo  = fracNo  * 100;
    percG   = fracG   * 100;
    percB   = fracB   * 100;
    percAll = fracAll * 100;

    errNo   = compErr(N_events, fracNo)  * 100;
    errG    = compErr(N_events, fracG)   * 100;
    errB    = compErr(N_events, fracB)   * 100;
    errAll  = compErr(N_events, fracAll) * 100;

    % ---------- Colors ----------
    colNo   = [0.8 0.2 0.2];   % red = no coloc
    colG    = [0.2 0.7 0.2];
    colB    = [0.2 0.2 0.8];
    colAll  = [0.6 0.2 0.7];

    colG_light   = min(colG   + 0.4, 1);
    colB_light   = min(colB   + 0.4, 1);
    colAll_light = min(colAll + 0.4, 1);

    %% ---------- (1) 2×5 trendlines (event fractions vs conc) ----------
    fig1 = figure('Name','Event colocalization vs SNA conc','Color','w');
    set(fig1, 'Units','normalized', 'OuterPosition',[0 0 1 1]);

    for k = 1:min(10, numel(desiredOrderFolders))
        subplot(2,5,k); hold on;

        if ~isKey(folderToIdx, desiredOrderFolders{k})
            title(desiredOrderFolders{k});
            formatAxesPercent();
            continue;
        end
        pIdx = folderToIdx(desiredOrderFolders{k});

        x    = concPlot;
        mask = N_events(pIdx,:) > 0;

        errorbar(x(mask), percNo(pIdx,mask),  errNo(pIdx,mask),  '-o', ...
            'Color',colNo,  'MarkerFaceColor',colNo);
        errorbar(x(mask), percG(pIdx,mask),   errG(pIdx,mask),   '-o', ...
            'Color',colG,   'MarkerFaceColor',colG);
        errorbar(x(mask), percB(pIdx,mask),   errB(pIdx,mask),   '-o', ...
            'Color',colB,   'MarkerFaceColor',colB);
        errorbar(x(mask), percAll(pIdx,mask), errAll(pIdx,mask), '-o', ...
            'Color',colAll, 'MarkerFaceColor',colAll);

        set(gca,'XScale','log');
        xlim([minNonZero/2, max(concPlot)*1.1]);
        applyConcTicks(concPlot, minNonZero/2, 4);

        title(getProteinLabel(dataTree, proteinInfo, pIdx));
        xlabel('SNA Conc. [mg/ml]');
        ylabel('Event fraction (%)');
        ylim([0 100]);
        box on;
    end
    legend({'No coloc','Green','Blue','All'},'Position',[0.88 0.45 0.1 0.1]);

    %% ---------- (2) 2×5 Hill fits (Green, Blue, All) + Kd lines + R² ----------
    KdG   = nan(numProteins,1);
    KdB   = nan(numProteins,1);
    KdAll = nan(numProteins,1);

    R2G   = nan(numProteins,1);
    R2B   = nan(numProteins,1);
    R2All = nan(numProteins,1);

    fig2 = figure('Name','Hill fits of event fractions','Color','w');
    set(fig2, 'Units','normalized', 'OuterPosition',[0 0 1 1]);

    for k = 1:min(10, numel(desiredOrderFolders))
        subplot(2,5,k); hold on;

        if ~isKey(folderToIdx, desiredOrderFolders{k})
            title(desiredOrderFolders{k});
            formatAxesPercent();
            continue;
        end
        pIdx = folderToIdx(desiredOrderFolders{k});

        xAll = concVals;
        maskNonZero = xAll > 0 & N_events(pIdx,:) > 0;
        xFit = xAll(maskNonZero);

        if numel(xFit) < 3
            title(getProteinLabel(dataTree, proteinInfo, pIdx));
            formatAxesPercent();
            continue;
        end

        yG  = fracG(pIdx,   maskNonZero);
        yB  = fracB(pIdx,   maskNonZero);
        yA  = fracAll(pIdx, maskNonZero);

        scatter(xFit, yB*100, 12, colB, 'filled');
        scatter(xFit, yG*100, 12, colG, 'filled');
        scatter(xFit, yA*100, 12, colAll,'filled');

        [KdB(pIdx),   xFine, yB_fit,  R2B(pIdx)]   = fitHillDown(xFit, yB, forceHillN1);
        [KdG(pIdx),   ~,     yG_fit,  R2G(pIdx)]   = fitHillUp(  xFit, yG, forceHillN1);
        [KdAll(pIdx), ~,     yA_fit,  R2All(pIdx)] = fitHillUp(  xFit, yA, forceHillN1);

        if ~isempty(xFine)
            plot(xFine, yB_fit*100, '-', 'Color',colB,   'LineWidth',1.5);
            plot(xFine, yG_fit*100, '-', 'Color',colG,   'LineWidth',1.5);
            plot(xFine, yA_fit*100, '-', 'Color',colAll, 'LineWidth',1.5);
        end

        % Vertical dashed Kd lines
        if ~isnan(KdB(pIdx)) && KdB(pIdx) > 0
            xline(KdB(pIdx), '--', 'Color',colB_light, 'LineWidth',1);
        end
        if ~isnan(KdG(pIdx)) && KdG(pIdx) > 0
            xline(KdG(pIdx), '--', 'Color',colG_light, 'LineWidth',1);
        end
        if ~isnan(KdAll(pIdx)) && KdAll(pIdx) > 0
            xline(KdAll(pIdx), '--', 'Color',colAll_light, 'LineWidth',1);
        end

        set(gca,'XScale','log');
        xlim([minNonZero/2, max(concVals)*1.1]);
        applyConcTicks(concPlot, minNonZero/2, 4);

        ylim([0 100]);
        title(getProteinLabel(dataTree, proteinInfo, pIdx));
        xlabel('SNA Conc. [mg/ml]');
        ylabel('Event fraction (%)');
        box on;

        % R² text
        txtB = formatR2(R2B(pIdx));
        txtG = formatR2(R2G(pIdx));
        txtA = formatR2(R2All(pIdx));
        text(0.5, 0.9, sprintf('B: %s  G: %s  A: %s', txtB, txtG, txtA), ...
            'Units','normalized', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle');
    end

    %% ---------- (3) 1×2: -ΔΔG vs sites (ref = tdPCPb) ----------
    ddGGreenAll = [];
    ddGBlueAll  = [];

    if ~isempty(idxRef)
        if ~isnan(KdG(idxRef)) && KdG(idxRef) > 0
            Kd_refG = KdG(idxRef);
            maskG = ~isnan(KdG) & KdG>0 & ~isnan(x_sites);
            ddGGreenAll = log(Kd_refG ./ KdG(maskG));
        end
        if ~isnan(KdB(idxRef)) && KdB(idxRef) > 0
            Kd_refB = KdB(idxRef);
            maskB = ~isnan(KdB) & KdB>0 & ~isnan(x_sites);
            ddGBlueAll = log(Kd_refB ./ KdB(maskB));
        end
    end

    ddGall = [ddGGreenAll(:); ddGBlueAll(:)];
    if isempty(ddGall)
        yMin_ddG = -1;
        yMax_ddG = 1;
    else
        yMin_ddG = min(ddGall);
        yMax_ddG = max(ddGall);
        if yMin_ddG == yMax_ddG
            yMin_ddG = yMin_ddG - 5; % -0.5;
            yMax_ddG = yMax_ddG + 5; % +0.5;
        end
    end

    maxSites = max(x_sites(~isnan(x_sites)));
    if isempty(maxSites) || maxSites <= 0
        maxSites = 1;
    end

    fig3 = figure('Name','Event -ΔΔG vs putative sites','Color','w');
    set(fig3, 'Units','normalized', 'OuterPosition',[0.2 0.2 0.6 0.5]);

    % ----- Green -----
    subplot(1,2,1); hold on;
    if ~isempty(idxRef) && ~isnan(KdG(idxRef)) && KdG(idxRef) > 0
        Kd_ref = KdG(idxRef);

        mask = ~isnan(KdG) & KdG>0 & ~isnan(x_sites);
        idxList = find(mask);
        xg   = x_sites(mask);
        ddGg = log(Kd_ref ./ KdG(mask));

        scatter(xg, ddGg, 40, colG, 'filled');

        % labels
        for j = 1:numel(idxList)
            lbl = getProteinLabel(dataTree, proteinInfo, idxList(j));
            text(xg(j)+0.2, ddGg(j), lbl, 'FontSize',8, ...
                'HorizontalAlignment','left', 'VerticalAlignment','middle');
        end

        if numel(xg) >= 2
            xFit = xg;
            xFit(xFit==0) = 1e-12;

            coeffG = polyfit(log(xFit), ddGg, 1);
            xFine  = linspace(0, maxSites, 200);
            xFineFit = xFine;
            xFineFit(xFineFit==0) = 1e-12;
            yFit   = polyval(coeffG, log(xFineFit));
            plot(xFine, yFit, 'Color',[0 0 0], 'LineWidth',1.5);

            yPred = polyval(coeffG, log(xFit));
            R2G_dd = computeR2(ddGg, yPred);

            txtFit = sprintf('-\\Delta\\Delta G = %.3f·ln(sites) + %.3f', ...
                             coeffG(1), coeffG(2));
            text(0.05*maxSites, yMax_ddG, txtFit, 'VerticalAlignment','top');

            text(0.05, 0.1, sprintf('R^2 = %.2f', R2G_dd), ...
                'Units','normalized', ...
                'HorizontalAlignment','left', ...
                'VerticalAlignment','middle');
        end

        xlabel('Putative sialylated sites');
        ylabel('-\Delta\Delta G (arb. units, green)');
        title('Event Green: ref = tdPCPb');
        xlim([0, maxSites]);
        ylim([yMin_ddG, yMax_ddG]);
        box on;
    else
        title('Event Green: tdPCPb K_d missing or invalid');
        xlim([0, maxSites]);
        ylim([yMin_ddG, yMax_ddG]);
        box on;
    end

    % ----- Blue -----
    subplot(1,2,2); hold on;
    if ~isempty(idxRef) && ~isnan(KdB(idxRef)) && KdB(idxRef) > 0
        Kd_ref = KdB(idxRef);

        mask = ~isnan(KdB) & KdB>0 & ~isnan(x_sites);
        idxList = find(mask);
        xb   = x_sites(mask);
        ddGb = log(Kd_ref ./ KdB(mask));

        scatter(xb, ddGb, 40, colB, 'filled');

        for j = 1:numel(idxList)
            lbl = getProteinLabel(dataTree, proteinInfo, idxList(j));
            text(xb(j)+0.2, ddGb(j), lbl, 'FontSize',8, ...
                'HorizontalAlignment','left', 'VerticalAlignment','middle');
        end

        if numel(xb) >= 2
            xFit = xb;
            xFit(xFit==0) = 1e-12;

            coeffB = polyfit(log(xFit), ddGb, 1);
            xFine  = linspace(0, maxSites, 200);
            xFineFit = xFine;
            xFineFit(xFineFit==0) = 1e-12;
            yFit   = polyval(coeffB, log(xFineFit));
            plot(xFine, yFit, 'Color',[0 0 0], 'LineWidth',1.5);

            yPred = polyval(coeffB, log(xFit));
            R2B_dd = computeR2(ddGb, yPred);

            txtFit = sprintf('-\\Delta\\Delta G = %.3f·ln(sites) + %.3f', ...
                             coeffB(1), coeffB(2));
            text(0.05*maxSites, yMax_ddG, txtFit, 'VerticalAlignment','top');

            text(0.05, 0.1, sprintf('R^2 = %.2f', R2B_dd), ...
                'Units','normalized', ...
                'HorizontalAlignment','left', ...
                'VerticalAlignment','middle');
        end

        xlabel('Putative sialylated sites');
        ylabel('-\Delta\Delta G (arb. units, blue)');
        title('Event Blue: ref = tdPCPb');
        xlim([0, maxSites]);
        ylim([yMin_ddG, yMax_ddG]);
        box on;
    else
        title('Event Blue: tdPCPb K_d missing or invalid');
        xlim([0, maxSites]);
        ylim([yMin_ddG, yMax_ddG]);
        box on;
    end

    %% ---------- (4) 1×2 heatmaps (normalised Green / Blue event fractions) ----------
    normG = normalizeByRowMax(percG);
    normB = normalizeByRowMax(percB);

    fig4 = figure('Name','Event Green/Blue normalised heatmaps','Color','w');
    set(fig4, 'Units','normalized', 'OuterPosition',[0.1 0.1 0.8 0.5]);

    [rowIdx, rowLabels] = getRowOrder(dataTree, proteinInfo, heatmapOrderFolders);

    % Green heatmap
    subplot(1,2,1);
    imagesc(normG(rowIdx,:), [0 1]);
    set(gca,'XTick',1:numTokens, 'XTickLabel',heatLabels, ...
            'YTick',1:numel(rowIdx), 'YTickLabel',rowLabels);
    title('Normalised event Green fraction');
    xlabel('SNA conc [mg/ml]');
    ylabel('Protein');

    colormap(gca, makeStretchedGreenMap());
    colorbar;

    % Blue heatmap
    subplot(1,2,2);
    imagesc(normB(rowIdx,:), [0 1]);
    set(gca,'XTick',1:numTokens, 'XTickLabel',heatLabels, ...
            'YTick',1:numel(rowIdx), 'YTickLabel',rowLabels);
    title('Normalised event Blue fraction');
    xlabel('SNA conc [mg/ml]');
    ylabel('Protein');

    colormap(gca, makeStretchedBlueMap());
    colorbar;
end

%% ---------- helpers ----------

function s = sanitizeName(nameIn)
    s = regexprep(nameIn, '[\/\\\:\*\?\"\<\>\|]', '_');
    s = regexprep(s, '\s+', '_');
end

function cols = detectColumnsFromTable(T)
    cols = struct('colR','','colRG','','colRB','','colRGB','');
    vnames = T.Properties.VariableNames;
    findCol = @(pat) vnames{find(contains(vnames, pat,'IgnoreCase',true),1,'first')};
    try
        cols.colR   = findCol('RedOnly');
        cols.colRG  = findCol('RedGreen');
        cols.colRB  = findCol('RedBlue');
        cols.colRGB = findCol('RedGreenBlue');
    catch
        cols = [];
    end
end

function err = compErr(N, frac)
    err = nan(size(frac));
    mask = N>0 & frac>0;
    err(mask) = 0.7655 ./ sqrt(N(mask).*frac(mask));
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

function sites = getSitesForProtein(folderName, proteinInfo)
    sites = NaN;
    for i = 1:numel(proteinInfo)
        if strcmp(proteinInfo(i).folderName, folderName)
            sites = proteinInfo(i).sites;
            return;
        end
    end
end

function A = normalizeByRowMax(M)
    A = zeros(size(M));
    for i = 1:size(M,1)
        row = M(i,:);
        m = max(row(~isnan(row)));
        if isempty(m) || m==0
            A(i,:) = NaN;
        else
            A(i,:) = row / m;
        end
    end
end

function [idx, labels] = getRowOrder(dataTree, proteinInfo, orderFolders)
    idx    = [];
    labels = {};
    for k = 1:numel(orderFolders)
        name = orderFolders{k};
        pIdx = find(strcmp({dataTree.name}, name),1,'first');
        if ~isempty(pIdx)
            idx(end+1)    = pIdx; %#ok<AGROW>
            labels{end+1} = getProteinLabel(dataTree, proteinInfo, pIdx); %#ok<AGROW>
        end
    end
end

function formatAxesPercent()
    ylim([0 100]);
    ylabel('Event fraction (%)');
    box on;
end

function applyConcTicks(concPlot, zeroVal, nDigits)
    tickVals   = concPlot(:)';
    tickLabels = cell(1, numel(tickVals));
    for i = 1:numel(tickVals)
        if abs(tickVals(i) - zeroVal) < max(1e-12, zeroVal*1e-6)
            tickLabels{i} = '0';
        else
            tickLabels{i} = sprintf(['%.',num2str(nDigits),'f'], tickVals(i));
        end
    end
    set(gca, 'XTick', tickVals, 'XTickLabel', tickLabels);
end

function s = formatR2(R2)
    if isnan(R2) || R2 < 0
        s = 'n/a';
    else
        s = sprintf('%.0f%%', R2*100);
    end
end

function R2 = computeR2(y, yPred)
    y = y(:); yPred = yPred(:);
    mask = ~isnan(y) & ~isnan(yPred);
    y = y(mask); yPred = yPred(mask);
    if numel(y) < 2
        R2 = NaN;
        return;
    end
    SSres = sum((y - yPred).^2);
    SStot = sum((y - mean(y)).^2);
    if SStot == 0
        R2 = NaN;
    else
        R2 = 1 - SSres/SStot;
    end
end

%% ---- Hill fitting helpers ----
function [Kd, xFine, yFit, R2] = fitHillUp(x, y, forceN1)
    if nargin < 3
        forceN1 = false;
    end

    x = x(:); y = y(:);
    mask = ~isnan(x) & ~isnan(y);
    x = x(mask); y = y(mask);
    if numel(x) < 3
        Kd = NaN; xFine = []; yFit = []; R2 = NaN;
        return;
    end

    y0   = min(y);
    ymax = max(y);
    Kd0  = median(x);

    if forceN1
        theta0 = [y0, ymax, Kd0];
        cost = @(theta) sum( (y - hillUp_n1(x,theta)).^2 );
        opts = optimset('Display','off');
        theta = fminsearch(cost, theta0, opts);
        y0   = theta(1);
        ymax = theta(2);
        Kd   = abs(theta(3));

        xFine = logspace(log10(min(x)), log10(max(x)), 100);
        yFit  = hillUp_n1(xFine, [y0,ymax,Kd]);

        yPred = hillUp_n1(x, [y0,ymax,Kd]);
    else
        n0     = 1;
        theta0 = [y0, ymax, Kd0, n0];
        cost = @(theta) sum( (y - hillUp(x,theta)).^2 );
        opts = optimset('Display','off');
        theta = fminsearch(cost, theta0, opts);
        y0   = theta(1);
        ymax = theta(2);
        Kd   = abs(theta(3));
        n    = theta(4);

        xFine = logspace(log10(min(x)), log10(max(x)), 100);
        yFit  = hillUp(xFine, [y0,ymax,Kd,n]);

        yPred = hillUp(x, [y0,ymax,Kd,n]);
    end

    R2 = computeR2(y, yPred);
end

function y = hillUp(x, theta)
    y0   = theta(1);
    ymax = theta(2);
    Kd   = abs(theta(3));
    n    = max(theta(4), 0.1);
    y = y0 + (ymax-y0) .* (x.^n ./ (Kd^n + x.^n));
end

function y = hillUp_n1(x, theta)
    y0   = theta(1);
    ymax = theta(2);
    Kd   = abs(theta(3));
    y = y0 + (ymax-y0) .* (x ./ (Kd + x));
end

function [Kd, xFine, yFit, R2] = fitHillDown(x, y, forceN1)
    if nargin < 3
        forceN1 = false;
    end

    x = x(:); y = y(:);
    mask = ~isnan(x) & ~isnan(y);
    x = x(mask); y = y(mask);
    if numel(x) < 3
        Kd = NaN; xFine = []; yFit = []; R2 = NaN;
        return;
    end

    y0   = min(y);
    ymax = max(y);
    Kd0  = median(x);

    if forceN1
        theta0 = [y0, ymax, Kd0];
        cost = @(theta) sum( (y - hillDown_n1(x,theta)).^2 );
        opts = optimset('Display','off');
        theta = fminsearch(cost, theta0, opts);
        y0   = theta(1);
        ymax = theta(2);
        Kd   = abs(theta(3));

        xFine = logspace(log10(min(x)), log10(max(x)), 100);
        yFit  = hillDown_n1(xFine, [y0,ymax,Kd]);

        yPred = hillDown_n1(x, [y0,ymax,Kd]);
    else
        n0     = 1;
        theta0 = [y0, ymax, Kd0, n0];
        cost = @(theta) sum( (y - hillDown(x,theta)).^2 );
        opts = optimset('Display','off');
        theta = fminsearch(cost, theta0, opts);
        y0   = theta(1);
        ymax = theta(2);
        Kd   = abs(theta(3));
        n    = theta(4);

        xFine = logspace(log10(min(x)), log10(max(x)), 100);
        yFit  = hillDown(xFine, [y0,ymax,Kd,n]);

        yPred = hillDown(x, [y0,ymax,Kd,n]);
    end

    R2 = computeR2(y, yPred);
end

function y = hillDown(x, theta)
    y0   = theta(1);
    ymax = theta(2);
    Kd   = abs(theta(3));
    n    = max(theta(4), 0.1);
    y = y0 + (ymax-y0) .* (Kd^n ./ (Kd^n + x.^n));
end

function y = hillDown_n1(x, theta)
    y0   = theta(1);
    ymax = theta(2);
    Kd   = abs(theta(3));
    y = y0 + (ymax-y0) .* (Kd ./ (Kd + x));
end

%% ---- Colormap helpers ----
function cmap = makeStretchedGreenMap()
    % Green heatmap:
    %   0–0.015  -> dark red
    %   0.015–0.05 -> brownish / olive
    %   0.05–0.85  -> green ramp
    %   0.85–1     -> darker green shades

    N  = 256;
    tR = 0.015;
    tY = 0.05;
    tG = 0.85;

    % Define colours at the segment boundaries
    c0 = [0.5 0.0 0.0];   % very dark red       (0)
    c1 = [0.5 0.0 0.0];   % same dark red       (tR)
    c2 = [0.6 0.5 0.0];   % muted yellow/olive  (tY)
    c3 = [0.0 0.8 0.0];   % bright green        (tG)
    c4 = [0.0 0.2 0.0];   % dark green          (1)

    cmap = zeros(N,3);

    for i = 1:N
        v = (i-1)/(N-1);   % 0..1

        if v <= tR
            % constant dark red
            cmap(i,:) = c0;

        elseif v <= tY
            % c1 -> c2
            p = (v - tR) / (tY - tR);
            cmap(i,:) = (1-p)*c1 + p*c2;

        elseif v <= tG
            % c2 -> c3
            p = (v - tY) / (tG - tY);
            cmap(i,:) = (1-p)*c2 + p*c3;

        else
            % c3 -> c4 (smooth, no jump at 0.85)
            p = (v - tG) / (1 - tG);
            cmap(i,:) = (1-p)*c3 + p*c4;
        end
    end
end


function cmap = makeStretchedBlueMap()
    % Blue heatmap:
    %   0–0.2   -> dark red -> dark purple
    %   0.2–0.3 -> stay around purple
    %   0.3–0.8 -> purple -> bright blue
    %   0.8–1   -> bright blue -> dark blue

    N  = 256;
    t1 = 0.2;
    t2 = 0.3;
    t3 = 0.8;

    % Boundary colours
    c0 = [0.5 0.0 0.0];   % dark red       (0)
    c1 = [0.5 0.0 0.5];   % dark purple    (t1)
    c2 = [0.4 0.0 0.7];   % slightly bluer purple (t2)
    c3 = [0.0 0.0 1.0];   % bright blue    (t3)
    c4 = [0.0 0.0 0.2];   % dark blue      (1)

    cmap = zeros(N,3);

    for i = 1:N
        v = (i-1)/(N-1);   % 0..1

        if v <= t1
            % c0 -> c1 (dark red → dark purple)
            p = (v) / t1;
            cmap(i,:) = (1-p)*c0 + p*c1;

        elseif v <= t2
            % c1 -> c2 (hover near purple, slightly more blue)
            p = (v - t1) / (t2 - t1);
            cmap(i,:) = (1-p)*c1 + p*c2;

        elseif v <= t3
            % c2 -> c3 (purple → bright blue)
            p = (v - t2) / (t3 - t2);
            cmap(i,:) = (1-p)*c2 + p*c3;

        else
            % c3 -> c4 (bright blue → dark blue)
            p = (v - t3) / (1 - t3);
            cmap(i,:) = (1-p)*c3 + p*c4;
        end
    end
end
