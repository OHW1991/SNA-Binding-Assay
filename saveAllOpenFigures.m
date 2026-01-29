function saveAllOpenFigures(outputFolder)
%SAVEALLOPENFIGURES  Save all open MATLAB figures to PDF and JPG.
%
%   saveAllOpenFigures() saves figures into ./AggregatedResults/
%   saveAllOpenFigures('myFolder') saves into ./myFolder/
%

    % ------------------------------------------------------------
    % Folder handling
    % ------------------------------------------------------------
    if nargin < 1 || isempty(outputFolder)
        outputFolder = 'AggregatedResults';
    end

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    % ------------------------------------------------------------
    % Get all open figures
    % ------------------------------------------------------------
    figHandles = findall(0, 'Type', 'figure');

    if isempty(figHandles)
        warning('No open figures to save.');
        return;
    end

    % ------------------------------------------------------------
    % Iterate through each figure
    % ------------------------------------------------------------
    for k = 1:numel(figHandles)
        fig = figHandles(k);

        % Try to use figure name; if empty use numeric ID
        figName = get(fig, 'Name');
        if isempty(figName)
            figName = sprintf('Figure_%d', fig.Number);
        else
            % sanitize filename: remove invalid characters
            figName = regexprep(figName, '[^a-zA-Z0-9_\-]', '_');
        end

        pdfFile = fullfile(outputFolder, [figName '.pdf']);
        jpgFile = fullfile(outputFolder, [figName '.jpg']);

        % If file exists, append index
        counter = 1;
        baseName = figName;
        while exist(pdfFile, 'file') || exist(jpgFile, 'file')
            figName = sprintf('%s_%02d', baseName, counter);
            pdfFile = fullfile(outputFolder, [figName '.pdf']);
            jpgFile = fullfile(outputFolder, [figName '.jpg']);
            counter = counter + 1;
        end

        % ------------------------------------------------------------
        % Save PDF (vector graphics)
        % ------------------------------------------------------------
        try
            set(fig, 'PaperPositionMode', 'auto');
            print(fig, pdfFile, '-dpdf', '-bestfit');
        catch ME
            warning('Failed to save PDF for %s: %s', figName, ME.message);
        end

        % ------------------------------------------------------------
        % Save JPG (bitmap)
        % ------------------------------------------------------------
        try
            print(fig, jpgFile, '-djpeg', '-r300');
        catch ME
            warning('Failed to save JPG for %s: %s', figName, ME.message);
        end

        fprintf('Saved: %s.{pdf,jpg}\n', figName);
    end

    fprintf('\nAll figures saved to folder: %s\n', outputFolder);
end
