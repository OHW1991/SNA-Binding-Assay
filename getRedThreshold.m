function thr = getRedThreshold(proteinName, hasSNA)
%GETREDTHRESHOLD  Return red threshold for given protein and SNA state.
%
%   thr = getRedThreshold(proteinName, hasSNA)
%
%   hasSNA = false  -> use column 1 (no SNA, '-')
%   hasSNA = true   -> use column 2 (with SNA, any digit)

    cfg = getEventThresholds();

    idx = find(strcmp(cfg.proteinOrder, proteinName), 1, 'first');
    if isempty(idx)
        error('getRedThreshold:UnknownProtein', ...
              'Protein "%s" not found in cfg.proteinOrder.', proteinName);
    end

    if hasSNA
        thr = cfg.redMatrix(idx, 2);
    else
        thr = cfg.redMatrix(idx, 1);
    end
end
