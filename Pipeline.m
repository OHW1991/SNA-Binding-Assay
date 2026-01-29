close all
clear all
clc

rootDir = 'ImageData';
dataTree = mapImageData(rootDir);

%makeFoVDebugFigures(dataTree);

analyzeFoVEvents(dataTree);
analyzeFoVDistances(dataTree);

plotCoGDistanceSummaries(dataTree);return
plotEventColocFromEvents2(dataTree);
saveAllOpenFigures();
