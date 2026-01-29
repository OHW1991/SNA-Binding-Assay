function plotEventColocFromEvents2(dataTree)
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
%   Fractions per event (classification stage):
%     fB = RB   / N_ev     (blue-only, RGB excluded)
%     fG = (RG + RGB)/N_ev (green incl. purple)
%
%   Event classification (unchanged logic):
%     coloc-blue only:    fB > 0.15 & fG <= 0.75
%     coloc-green only:   fG > 0.75 & fB <= 0.15
%     coloc-all:          fB > 0.15 & fG > 0.75
%     no coloc:           otherwise
%
%   For plotting / fitting:
%     - "No coloc" stays as-is.
%     - "Green" = green-only + all/purple  (merged)
%     - "Blue"  = blue-only (does NOT include purple).
%
%   For -ΔΔG:
%       ref protein = tdPCPb (folder 'tdPP7-b')
%       -ΔΔG_i = ln(Kd_ref / Kd_i)
%       Here, Kd_G is fit to the MERGED green fraction (green + purple).
%
%   Heatmaps (THIS VERSION):
%       - Based on **fitted** Green / Blue fractions (not raw percents)
%       - Only non-zero SNA concentrations (tokens '9'..'0')
%       - Each protein row normalised by its own max fitted value
%       - Green colormap: values < 0.004 → dark red; >=0.004 → full gradient.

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

    % For heatmaps: only non-zero concentrations
    nonZeroMask   = concVals > 0;
    concNonZero   = concVals(nonZeroMask);
    heatLabelsNZ  = heatLabels(nonZeroMask);
    numNZTokens   = numel(concNonZero);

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

    % Order for 2x5 plots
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
    N_All    = zeros(numProteins, numTokens);  % still stored, merged into green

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

                    % per-event fractions for classification
                    fB = (RB) ./ N_ev;          % blue-only (no RGB)
                    fG = (RG + RGB) ./ N_ev;    % green incl. purple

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
    fracNo   = N_no  ./ N_events;
    fracGraw = N_G   ./ N_events;
    fracB    = N_B   ./ N_events;
    fracAll  = N_All ./ N_events;

    % "Green" = green-only + all (purple); "Blue" = blue-only
    fracG = (N_G + N_All) ./ N_events;  % merged green (includes purple)

    percNo = fracNo * 100;
    percG  = fracG  * 100;
    percB  = fracB  * 100;

    errNo  = compErr(N_events, fracNo) * 100;
    errG   = compErr(N_events, fracG)  * 100;
    errB   = compErr(N_events, fracB)  * 100;

    % ---------- Colors ----------
    colNo = [0.8 0.2 0.2];   % red = no coloc
    colG  = [0.2 0.7 0.2];
    colB  = [0.2 0.2 0.8];

    colG_light = min(colG + 0.4, 1);
    colB_light = min(colB + 0.4, 1);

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

        errorbar(x(mask), percNo(pIdx,mask), errNo(pIdx,mask), '-o', ...
            'Color',colNo, 'MarkerFaceColor',colNo);
        errorbar(x(mask), percG(pIdx,mask),  errG(pIdx,mask),  '-o', ...
            'Color',colG,  'MarkerFaceColor',colG);
        errorbar(x(mask), percB(pIdx,mask),  errB(pIdx,mask),  '-o', ...
            'Color',colB,  'MarkerFaceColor',colB);

        set(gca,'XScale','log');
        xlim([minNonZero/2, max(concPlot)*1.1]);
        applyConcTicks(concPlot, minNonZero/2, 4);

        title(getProteinLabel(dataTree, proteinInfo, pIdx));
        xlabel('SNA Conc. [mg/ml]');
        ylabel('Event fraction (%)');
        ylim([0 100]);
        box on;
    end
    legend({'No coloc','Green (incl. All)','Blue-only'}, ...
        'Position',[0.88 0.45 0.1 0.1]);

    %% ---------- (2) 2×5 Hill fits (Green, Blue) + Kd lines + R² ----------
    KdG = nan(numProteins,1);
    KdB = nan(numProteins,1);

    R2G = nan(numProteins,1);
    R2B = nan(numProteins,1);

    % For heatmaps: fitted values at non-zero concs
    fitG = nan(numProteins, numNZTokens);   % fractions 0–1
    fitB = nan(numProteins, numNZTokens);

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

        xAll        = concVals;
        maskNonZero = xAll > 0 & N_events(pIdx,:) > 0;
        xFit        = xAll(maskNonZero);

        if numel(xFit) < 3
            title(getProteinLabel(dataTree, proteinInfo, pIdx));
            formatAxesPercent();
            continue;
        end

        yG = fracG(pIdx, maskNonZero);   % merged green (G + All)
        yB = fracB(pIdx, maskNonZero);   % blue-only

        % Scatter data
        scatter(xFit, yB*100, 12, colB, 'filled');
        scatter(xFit, yG*100, 12, colG, 'filled');

        % Hill fits (n=1 if forceHillN1), also get theta parameters
        [KdB(pIdx), xFine, yB_fit, R2B(pIdx), thetaB] = fitHillDown(xFit, yB, forceHillN1);
        [KdG(pIdx), ~,     yG_fit, R2G(pIdx), thetaG] = fitHillUp(  xFit, yG, forceHillN1);

        if ~isempty(xFine)
            plot(xFine, yB_fit*100, '--', 'Color',colB, 'LineWidth',1.5);
            plot(xFine, yG_fit*100, '--', 'Color',colG, 'LineWidth',1.5);
        end

        % Store fitted values at non-zero concs for heatmaps
        if ~isempty(thetaB)
            if forceHillN1
                fitB(pIdx,:) = hillDown_n1(concNonZero, thetaB);
            else
                fitB(pIdx,:) = hillDown(concNonZero, thetaB);
            end
        end
        if ~isempty(thetaG)
            if forceHillN1
                fitG(pIdx,:) = hillUp_n1(concNonZero, thetaG);
            else
                fitG(pIdx,:) = hillUp(concNonZero, thetaG);
            end
        end

        % Clip fitted fractions to [0,1]
        fitB(pIdx,:) = max(0, min(1, fitB(pIdx,:)));
        fitG(pIdx,:) = max(0, min(1, fitG(pIdx,:)));

        % Vertical dashed Kd lines
        if ~isnan(KdB(pIdx)) && KdB(pIdx) > 0
            xline(KdB(pIdx), '--', 'Color',colB_light, 'LineWidth',1);
        end
        if ~isnan(KdG(pIdx)) && KdG(pIdx) > 0
            xline(KdG(pIdx), '--', 'Color',colG_light, 'LineWidth',1);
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
        text(0.5, 0.9, sprintf('B: %s  G: %s', txtB, txtG), ...
            'Units','normalized', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle');
    end

    %% ---------- (3) 1×2: -ΔΔG vs sites (ref = tdPCPb), using merged Green ----------
    ddGGreenAll = [];
    ddGBlueAll  = [];

    if ~isempty(idxRef)
        if ~isnan(KdG(idxRef)) && KdG(idxRef) > 0
            Kd_refG = KdG(idxRef);
            maskG   = ~isnan(KdG) & KdG>0 & ~isnan(x_sites);
            ddGGreenAll = log(Kd_refG ./ KdG(maskG));
        end
        if ~isnan(KdB(idxRef)) && KdB(idxRef) > 0
            Kd_refB = KdB(idxRef);
            maskB   = ~isnan(KdB) & KdB>0 & ~isnan(x_sites);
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
            yMin_ddG = yMin_ddG - 5;
            yMax_ddG = yMax_ddG + 5;
        end
    end

    maxSites = max(x_sites(~isnan(x_sites)));
    if isempty(maxSites) || maxSites <= 0
        maxSites = 1;
    end

    fig3 = figure('Name','Event -ΔΔG vs putative sites','Color','w');
    set(fig3, 'Units','normalized', 'OuterPosition',[0.2 0.2 0.6 0.5]);

    % ----- Green (merged G+All) -----
    subplot(1,2,1); hold on;
    if ~isempty(idxRef) && ~isnan(KdG(idxRef)) && KdG(idxRef) > 0
        Kd_ref = KdG(idxRef);

        mask   = ~isnan(KdG) & KdG>0 & ~isnan(x_sites);
        idxList = find(mask);
        xg     = x_sites(mask);
        ddGg   = log(Kd_ref ./ KdG(mask));

        scatter(xg, ddGg, 80, colG, 'filled', 'MarkerEdgeColor', 'k');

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
            plot(xFine, yFit, '--', 'Color',[0 0 0], 'LineWidth',1.5);

            yPred   = polyval(coeffG, log(xFit));
            R2G_dd  = computeR2(ddGg, yPred);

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
        title('Event Green (incl. All): ref = tdPCPb');
        xlim([0, maxSites+4]);
        ylim([yMin_ddG-1, yMax_ddG+1]);
        box on;
    else
        title('Event Green: tdPCPb K_d missing or invalid');
        xlim([0, maxSites+4]);
        ylim([yMin_ddG-1, yMax_ddG+1]);
        box on;
    end

    % ----- Blue -----
    subplot(1,2,2); hold on;
    if ~isempty(idxRef) && ~isnan(KdB(idxRef)) && KdB(idxRef) > 0
        Kd_ref = KdB(idxRef);

        mask   = ~isnan(KdB) & KdB>0 & ~isnan(x_sites);
        idxList = find(mask);
        xb     = x_sites(mask);
        ddGb   = log(Kd_ref ./ KdB(mask));

        scatter(xb, ddGb, 80, colB, 'filled', 'MarkerEdgeColor', 'k');

        for j = 1:numel(idxList)
            lbl = getProteinLabel(dataTree, proteinInfo, idxList(j));
            text(xb(j)+0.2, ddGb(j), lbl, 'FontSize',8, ...
                'HorizontalAlignment','left', ...
                'VerticalAlignment','middle');
        end

        if numel(xb) >= 2
            xFit = xb;
            xFit(xFit==0) = 1e-12;

            coeffB = polyfit(log(xFit), ddGb, 1);
            xFine  = linspace(0, maxSites, 200);
            xFineFit = xFine;
            xFineFit(xFineFit==0) = 1e-12;
            yFit   = polyval(coeffB, log(xFineFit));
            plot(xFine, yFit, '--', 'Color',[0 0 0], 'LineWidth',1.5);

            yPred   = polyval(coeffB, log(xFit));
            R2B_dd  = computeR2(ddGb, yPred);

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
        title('Event Blue-only: ref = tdPCPb');
        xlim([0, maxSites+4]);
        ylim([yMin_ddG-1, yMax_ddG+1]);
        box on;
    else
        title('Event Blue: tdPCPb K_d missing or invalid');
        xlim([0, maxSites+4]);
        ylim([yMin_ddG-1, yMax_ddG+1]);
        box on;
    end

    %% ---------- (4) 1×2 heatmaps (normalised fitted Green / Blue fractions) ----------
    % Use fitted fractions at non-zero concs, normalised per protein row

    normG = normalizeByRowMax(fitG);   % merged green (G + All) – fitted
    normB = normalizeByRowMax(fitB);   % blue-only – fitted

    fig4 = figure('Name','Event Green/Blue normalised fitted heatmaps','Color','w');
    set(fig4, 'Units','normalized', 'OuterPosition',[0.1 0.1 0.8 0.5]);

    [rowIdx, rowLabels] = getRowOrder(dataTree, proteinInfo, heatmapOrderFolders);

    % Green heatmap (no 0-conc column)
    subplot(1,2,1);
    imagesc(normG(rowIdx,:), [0 1]);
    set(gca,'XTick',1:numNZTokens, 'XTickLabel',heatLabelsNZ, ...
            'YTick',1:numel(rowIdx), 'YTickLabel',rowLabels);
    title('Normalised fitted Green (incl. All) fraction');
    xlabel('SNA conc [mg/ml]');
    ylabel('Protein');

    colormap(gca, makeStretchedGreenMap());
    colorbar;

    % Blue heatmap
    subplot(1,2,2);
    imagesc(normB(rowIdx,:), [0 1]);
    set(gca,'XTick',1:numNZTokens, 'XTickLabel',heatLabelsNZ, ...
            'YTick',1:numel(rowIdx), 'YTickLabel',rowLabels);
    title('Normalised fitted Blue-only fraction');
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
    A = nan(size(M));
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
function [Kd, xFine, yFit, R2, theta] = fitHillUp(x, y, forceN1)
    if nargin < 3
        forceN1 = false;
    end

    x = x(:); y = y(:);
    mask = ~isnan(x) & ~isnan(y);
    x = x(mask); y = y(mask);
    if numel(x) < 3
        Kd = NaN; xFine = []; yFit = []; R2 = NaN; theta = [];
        return;
    end

    y0   = min(y);
    ymax = max(y);
    Kd0  = median(x);

    if forceN1
        theta0 = [y0, ymax, Kd0];
        cost = @(theta_) sum( (y - hillUp_n1(x,theta_)).^2 );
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
        cost = @(theta_) sum( (y - hillUp(x,theta_)).^2 );
        opts = optimset('Display','off');
        theta = fminsearch(cost, theta0, opts);
        y0   = theta(1);
        ymax = theta(2);
        Kd   = abs(theta(3));

        xFine = logspace(log10(min(x)), log10(max(x)), 100);
        yFit  = hillUp(xFine, [y0,ymax,Kd,theta(4)]);

        yPred = hillUp(x, [y0,ymax,Kd,theta(4)]);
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

function [Kd, xFine, yFit, R2, theta] = fitHillDown(x, y, forceN1)
    if nargin < 3
        forceN1 = false;
    end

    x = x(:); y = y(:);
    mask = ~isnan(x) & ~isnan(y);
    x = x(mask); y = y(mask);
    if numel(x) < 3
        Kd = NaN; xFine = []; yFit = []; R2 = NaN; theta = [];
        return;
    end

    y0   = min(y);
    ymax = max(y);
    Kd0  = median(x);

    if forceN1
        theta0 = [y0, ymax, Kd0];
        cost = @(theta_) sum( (y - hillDown_n1(x,theta_)).^2 );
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
        cost = @(theta_) sum( (y - hillDown(x,theta_)).^2 );
        opts = optimset('Display','off');
        theta = fminsearch(cost, theta0, opts);
        y0   = theta(1);
        ymax = theta(2);
        Kd   = abs(theta(3));

        xFine = logspace(log10(min(x)), log10(max(x)), 100);
        yFit  = hillDown(xFine, [y0,ymax,Kd,theta(4)]);

        yPred = hillDown(x, [y0,ymax,Kd,theta(4)]);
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
    % 0–0.004 = dark red
    % 0.004–1 stretched into yellow→green→dark green

    N = 256;
    cmap = zeros(N,3);

    % Key colours
    c_red   = [0.45 0.00 0.00];   % deep red for low
    c_yel   = [0.90 0.75 0.00];   % yellowish
    c_lgrn  = [0.20 0.80 0.20];   % bright green
    c_dgrn  = [0.00 0.30 0.00];   % darker green

    cutoff = 0.004;   % in VALUE space (normalised fit 0–1)

    for i = 1:N
        v = (i-1)/(N-1);   % 0..1

        if v <= cutoff
            % everything from 0 to 0.004 is dark red
            cmap(i,:) = c_red;
        else
            % remap v ∈ [cutoff,1] → w ∈ [0,1]
            w = (v - cutoff) / (1 - cutoff);

            if w < 0.33
                % red → yellow
                p = w / 0.33;
                cmap(i,:) = (1-p)*c_red + p*c_yel;

            elseif w < 0.66
                % yellow → light green
                p = (w - 0.33)/0.33;
                cmap(i,:) = (1-p)*c_yel + p*c_lgrn;

            else
                % light green → dark green
                p = (w - 0.66)/0.34;
                cmap(i,:) = (1-p)*c_lgrn + p*c_dgrn;
            end
        end
    end
end

function cmap = makeStretchedBlueMap()
    % White → medium/dark blue gradient
    % v = 0 → white
    % v = 1 → 85% intensity dark blue  [0 0 0.85]

    N = 256;
    cmap = zeros(N,3);

    for i = 1:N
        v = (i-1)/(N-1);   % 0..1
        % Linear interpolation:
        % white → [0,0,0.85]
        cmap(i,:) = [1 - v, 1 - v, 1 - 0.15*v];
    end
end
