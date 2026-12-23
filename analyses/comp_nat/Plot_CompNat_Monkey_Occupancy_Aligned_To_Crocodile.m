function OUT = Plot_CompNat_Monkey_Occupancy_Aligned_To_Crocodile(varargin)
% Plot monkey occupancy across unique comp_nat configurations in crocodile coordinates.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();

parser = inputParser;
addParameter(parser, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
parse(parser, varargin{:});
outputRoot = char(parser.Results.OutputRoot);
figuresDir = fullfile(outputRoot, 'figures');
metadataDir = fullfile(outputRoot, 'metadata');

geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', 'temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp_nat', ...
    'ObjAtt_Shapes_comp_nat_MUA_trials.mat');
stimulusDir = fullfile(cfg.extrasRoot, 'monkeyN', 'comp_nat');
assert(exist(geometryFile, 'file') == 2, 'Missing %s.', geometryFile);
assert(exist(sessionFile, 'file') == 2, 'Missing %s.', sessionFile);
assert(exist(trialFile, 'file') == 2, 'Missing %s.', trialFile);
assert(exist(stimulusDir, 'dir') == 7, 'Missing %s.', stimulusDir);

G = load(geometryFile, 'temp_figures');
S = load(sessionFile, 'ALLMAT', 'ALLCOORDS');
T = load(trialFile, 'ALLMAT');
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
crocodile = objects{1};
monkey = objects{2};
assert(size(S.ALLMAT, 1) == 160, 'Expected 160 comp_nat stimuli.');

for stimulus = 1:160
    trialRows = double(T.ALLMAT(T.ALLMAT(:,1) == stimulus, 1:8));
    assert(~isempty(trialRows), 'Stimulus %d is absent from trial ALLMAT.', stimulus);
    assert(all(max(abs(trialRows - S.ALLMAT(stimulus,:)), [], 2) < 1e-9), ...
        'Stimulus %d differs between neural trials and session log.', stimulus);
end

selectedStimuli = (1:2:160).';
nConfigurations = numel(selectedStimuli);
alignedMonkeys = cell(nConfigurations, 1);
secondaryReflection = false(nConfigurations, 1);
reconstructionIoU = nan(nConfigurations, 1);
crocodileCueIndex = nan(nConfigurations, 1);

for configuration = 1:nConfigurations
    stimulus = selectedStimuli(configuration);
    row = S.ALLMAT(stimulus,:);
    pairedRow = S.ALLMAT(stimulus + 1,:);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d', stimulus));
    pairedCoordinates = S.ALLCOORDS.(sprintf('stim_%d', stimulus + 1));
    assert(row(4) == 1 && pairedRow(4) == 2 && ...
        all(abs(row([2 3 5 6 7 8]) - pairedRow([2 3 5 6 7 8])) < 1e-9), ...
        'Stimuli %d and %d do not form a foreground pair.', ...
        stimulus, stimulus + 1);
    assert(norm(double(coordinates.s - pairedCoordinates.s)) < 1e-5 && ...
        norm(double(coordinates.t_fig - pairedCoordinates.t_back)) < 1e-5 && ...
        norm(double(coordinates.t_back - pairedCoordinates.t_fig)) < 1e-5, ...
        'Cue/target coordinates do not swap in pair %d.', configuration);

    primaryClass = row(5);
    secondaryClass = 3 - primaryClass;
    primaryCue = row(7);
    if primaryClass == 1
        crocodileCueIndex(configuration) = primaryCue;
    else
        crocodileCueIndex(configuration) = 1;
    end

    primarySource = double(objects{primaryClass}.cues( ...
        [primaryCue, 3-primaryCue],:));
    primaryTargets = double([coordinates.s; coordinates.t_back]);
    primaryTransform = twoPointSimilarity(primarySource, primaryTargets, false);
    secondarySource = double(objects{secondaryClass}.cues([1 2],:));
    secondaryTargets = double([coordinates.s; coordinates.t_fig]);

    stimulusImage = imread(fullfile(stimulusDir, ...
        sprintf('%03d.bmp', stimulus)));
    observedMask = any(stimulusImage ~= 128, 3);
    primaryPolygon = applySimilarity( ...
        double([objects{primaryClass}.X(:), objects{primaryClass}.Y(:)]), ...
        primaryTransform);
    primaryMask = rasterizeDisplayPolygon(primaryPolygon, size(observedMask));
    scores = nan(1, 2);
    secondaryTransforms = cell(1, 2);
    for reflection = 1:2
        secondaryTransforms{reflection} = twoPointSimilarity( ...
            secondarySource, secondaryTargets, reflection == 2);
        secondaryPolygon = applySimilarity( ...
            double([objects{secondaryClass}.X(:), ...
            objects{secondaryClass}.Y(:)]), ...
            secondaryTransforms{reflection});
        predictedMask = primaryMask | ...
            rasterizeDisplayPolygon(secondaryPolygon, size(observedMask));
        scores(reflection) = nnz(predictedMask & observedMask) / ...
            nnz(predictedMask | observedMask);
    end
    [reconstructionIoU(configuration), best] = max(scores);
    assert(reconstructionIoU(configuration) > 0.95, ...
        'Stimulus %d silhouette reconstruction is poor (IoU %.3f).', ...
        stimulus, reconstructionIoU(configuration));
    secondaryReflection(configuration) = best == 2;

    transforms = cell(1, 2);
    transforms{primaryClass} = primaryTransform;
    transforms{secondaryClass} = secondaryTransforms{best};
    monkeyDisplay = applySimilarity( ...
        double([monkey.X(:), monkey.Y(:)]), transforms{2});
    alignedMonkeys{configuration} = invertSimilarity( ...
        monkeyDisplay, transforms{1});
end

assert(nnz(crocodileCueIndex == 1) == 56 && ...
    nnz(crocodileCueIndex == 2) == 24, ...
    'Unexpected crocodile cue distribution in comp_nat.');

allX = double(crocodile.X(:));
allY = double(crocodile.Y(:));
for configuration = 1:nConfigurations
    allX = [allX; alignedMonkeys{configuration}(:,1)]; %#ok<AGROW>
    allY = [allY; alignedMonkeys{configuration}(:,2)]; %#ok<AGROW>
end
margin = 20;
pixelSize = 2;
xValues = (floor(min(allX))-margin):pixelSize:(ceil(max(allX))+margin);
yValues = (floor(min(allY))-margin):pixelSize:(ceil(max(allY))+margin);
nRows = numel(yValues);
nColumns = numel(xValues);
occupancyCount = zeros(nRows, nColumns);
for configuration = 1:nConfigurations
    xy = alignedMonkeys{configuration};
    occupancyCount = occupancyCount + poly2mask( ...
        (xy(:,1)-xValues(1))/pixelSize+1, ...
        (xy(:,2)-yValues(1))/pixelSize+1, nRows, nColumns);
end
crocodileMask = poly2mask( ...
    (double(crocodile.X(:))-xValues(1))/pixelSize+1, ...
    (double(crocodile.Y(:))-yValues(1))/pixelSize+1, nRows, nColumns);
occupancyPct = 100 * occupancyCount / nConfigurations;
occupancyPct(crocodileMask | occupancyCount == 0) = NaN;

h = figure('Color', 'w', 'Name', 'CompNat monkey occupancy', ...
    'NumberTitle', 'off', 'Position', [100 100 1100 800]);
ax = axes(h);
hold(ax, 'on');
mapHandle = imagesc(ax, xValues, yValues, occupancyPct);
set(ax, 'YDir', 'normal');
set(mapHandle, 'AlphaData', 0.92 * double(~isnan(occupancyPct)));
colormap(ax, occupancyColormap(256));
caxis(ax, [0 100]);
cb = colorbar(ax);
cb.Label.String = sprintf('Monkey occupancy (%% of %d configurations)', ...
    nConfigurations);
fill(ax, crocodile.X, crocodile.Y, [0.43 0.46 0.47], ...
    'EdgeColor', [0.16 0.18 0.18], 'LineWidth', 2.0);
cueColors = [0.10 0.45 0.82; 0.83 0.35 0.12];
for cue = 1:2
    scatter(ax, crocodile.cues(cue,1), crocodile.cues(cue,2), 180, ...
        cueColors(cue,:), 'filled', 'MarkerEdgeColor', 'w', ...
        'LineWidth', 1.5);
    text(ax, crocodile.cues(cue,1), crocodile.cues(cue,2), ...
        sprintf('  Cue %d', cue), 'Color', [0.10 0.12 0.12], ...
        'FontWeight', 'bold', 'VerticalAlignment', 'middle');
end
axis(ax, 'equal');
axis(ax, 'off');
title(ax, sprintf(['CompNat monkey occupancy aligned to the crocodile ' ...
    '(n = %d configurations)'], nConfigurations), 'FontWeight', 'bold');

if exist(figuresDir, 'dir') ~= 7
    mkdir(figuresDir);
end
if exist(metadataDir, 'dir') ~= 7
    mkdir(metadataDir);
end
fileStem = 'comp_nat_monkey_occupancy_aligned_to_crocodile_both_cues';
figureFile = fullfile(figuresDir, [fileStem '.fig']);
pngFile = fullfile(figuresDir, [fileStem '.png']);
metadataFile = fullfile(metadataDir, [fileStem '.mat']);
savefig(h, figureFile);
print(h, pngFile, '-dpng', '-r300');
save(metadataFile, 'selectedStimuli', 'crocodileCueIndex', ...
    'alignedMonkeys', 'secondaryReflection', 'reconstructionIoU', ...
    'xValues', 'yValues', 'occupancyCount', 'occupancyPct', ...
    'crocodileMask', 'nConfigurations', 'pixelSize', ...
    'sessionFile', 'trialFile', 'geometryFile', 'stimulusDir');

OUT = struct('figureFile', figureFile, 'pngFile', pngFile, ...
    'metadataFile', metadataFile, 'nConfigurations', nConfigurations, ...
    'crocodileCueCounts', [nnz(crocodileCueIndex == 1), ...
    nnz(crocodileCueIndex == 2)], ...
    'medianReconstructionIoU', median(reconstructionIoU), ...
    'maximumOccupancyPct', max(occupancyPct(:), [], 'omitnan'));
fprintf('CompNat occupancy: %d pairs; crocodile cues 1/2: %d/%d.\n', ...
    nConfigurations, OUT.crocodileCueCounts);
fprintf('Median silhouette IoU: %.3f; max occupancy: %.1f%%.\n', ...
    OUT.medianReconstructionIoU, OUT.maximumOccupancyPct);
fprintf('Saved %s\n', pngFile);
end


function mask = rasterizeDisplayPolygon(xy, imageSize)
mask = poly2mask(512 + xy(:,1), 384 - xy(:,2), ...
    imageSize(1), imageSize(2));
end


function transform = twoPointSimilarity(source, target, reflected)
sourceVector = source(2,:) - source(1,:);
targetVector = target(2,:) - target(1,:);
sourceUnit = sourceVector / norm(sourceVector);
targetUnit = targetVector / norm(targetVector);
sourceBasis = [sourceUnit; -sourceUnit(2), sourceUnit(1)];
targetNormal = [-targetUnit(2), targetUnit(1)];
if reflected
    targetNormal = -targetNormal;
end
targetBasis = [targetUnit; targetNormal];

transform.scale = norm(targetVector) / norm(sourceVector);
transform.rotation = sourceBasis.' * targetBasis;
transform.sourceOrigin = source(1,:);
transform.targetOrigin = target(1,:);
end


function xy = applySimilarity(xy, transform)
xy = transform.scale * (xy - transform.sourceOrigin) * ...
    transform.rotation + transform.targetOrigin;
end


function xy = invertSimilarity(xy, transform)
xy = ((xy - transform.targetOrigin) / transform.scale) / ...
    transform.rotation + transform.sourceOrigin;
end


function map = occupancyColormap(nColors)
anchors = [0.93 0.95 0.94; ...
           0.51 0.72 0.72; ...
           0.14 0.43 0.49; ...
           0.04 0.17 0.22];
map = interp1(linspace(0, 1, size(anchors, 1)), anchors, ...
    linspace(0, 1, nColors), 'linear');
end
