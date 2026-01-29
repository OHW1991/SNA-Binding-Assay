function cfg = getEventThresholds()
%GETEVENTTHRESHOLDS  Central config for intensity & size thresholds.
%
%   cfg.green        – scalar, green intensity threshold
%   cfg.blue         – scalar, blue intensity threshold
%   cfg.minEventSize – scalar, minimum event size in pixels
%   cfg.proteinOrder – cellstr, order of proteins for the red matrix
%   cfg.redMatrix    – [numProteins x 2], red thresholds
%                      (:,1) = without SNA ('-')
%                      (:,2) = with SNA   (any digit token)

    cfg.green        = 5000; %5000 %5500
    cfg.blue         = 1500; %2000
    cfg.minEventSize = 8;

    % Must match dataTree(p).name
    cfg.proteinOrder = { ...
        'tdPP7-b', ...       % 1
        'NXST-b.V1x1', ...   % 2
        'tdPP7-m', ...       % 3
        'Fetuin', ...        % 4
        'NXST-m.V1x1', ...   % 5
        'NXST-m.V2x1', ...   % 6
        'NXST-m.V1x2', ...   % 7
        'ACE2', ...          % 8
        'GYPA', ...          % 9
        'LAMP1'};            % 10

    % Red thresholds [no SNA, with SNA]
    % You can change these numbers and both analysis functions will pick it up.
    % cfg.redMatrix = [ ...
    %     4000 8000;   % tdPP7-b
    %     4000 8000;   % NXST-b.V1x1
    %     4000 8000;   % tdPP7-m
    %     4000 8000;   % Fetuin
    %     4000 8000;   % NXST-m.V1x1
    %     4000 8000;   % NXST-m.V2x1
    %     4000 8000;   % NXST-m.V1x2
    %     4000 8000;   % ACE2
    %     4000 8000;   % GYPA
    %     4000 8000];  % LAMP1
    cfg.redMatrix = [ ...
        3000 6000;   % tdPP7-b %3000 6000
        3500 5000;   % NXST-b.V1x1
        3000 6000;   % tdPP7-m %3000 6000
        3000 4000;   % Fetuin
        3500 5000;   % NXST-m.V1x1
        3500 5000;   % NXST-m.V2x1
        3000 4000;   % NXST-m.V1x2
        3000 5000;   % ACE2
        3000 4000;   % GYPA
        3000 4000];  % LAMP1
end
