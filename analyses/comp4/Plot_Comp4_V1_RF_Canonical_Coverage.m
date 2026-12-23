function OUT = Plot_Comp4_V1_RF_Canonical_Coverage(varargin)
%PLOT_COMP4_V1_RF_CANONICAL_COVERAGE Show responsive V1 RF coverage.

p = inputParser;
p.addParameter('Area', "V1", ...
    @(x) any(strcmpi(string(x), ["V1" "V4" "IT"])));
p.addParameter('SNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinimumTrialsPerStimulus', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('BinWidth', 10, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
areaName = upper(string(opt.Area));

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
responseFile = fullfile(metadataDir, ...
    'comp4_responses_3window_raw_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'temp_figs.mat');
assert(isfile(rfFile), 'Missing %s.', rfFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);
assert(isfile(selectionFile), 'Missing %s.', selectionFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);

RFData = load(rfFile, 'OUT');
ResponseData = load(responseFile, 'OUT');
SelectionData = load(selectionFile, 'resultToSave');
GeometryData = load(geometryFile, 'temp_figures');
RF = RFData.OUT;
R = ResponseData.OUT;
siteTable = SelectionData.resultToSave.siteTable;
crocodile = GeometryData.temp_figures.class1_complexity4;
monkey = GeometryData.temp_figures.class2_complexity4;

selectArea = string(siteTable.area) == areaName & ...
    isfinite(siteTable.bestColorSeparated) & ...
    siteTable.bestColorSeparated > opt.SNRThreshold;
selectedSites = double(siteTable.site(selectArea));
assert(~isempty(selectedSites) && ...
    all(string(siteTable.area(selectedSites)) == areaName), ...
    'The responsive %s selection is empty or contains other areas.', ...
    areaName);

trialCounts = validateAndGetTrialCounts(R);
assert(numel(trialCounts) == numel(RF.Tall_Comp4) && ...
    mod(numel(trialCounts), 4) == 0, ...
    'Stimulus counts do not match the RF metadata.');
quartetTrialCounts = reshape(trialCounts, 4, []).';
eligibleQuartets = find(all( ...
    quartetTrialCounts >= opt.MinimumTrialsPerStimulus, 2));
excludedQuartets = find(~all( ...
    quartetTrialCounts >= opt.MinimumTrialsPerStimulus, 2));
representativeStimuli = 4 * (eligibleQuartets - 1) + 1;

monkeyPoints = collectCoveragePoints(RF.Tall_Comp4, ...
    representativeStimuli, selectedSites, 'monkey');
crocodilePoints = collectCoveragePoints(RF.Tall_Comp4, ...
    representativeStimuli, selectedSites, 'crocodile');
monkeyBackground = collectBackgroundPoints(RF.Tall_Comp4, ...
    representativeStimuli, selectedSites, 'monkey');
crocodileBackground = collectBackgroundPoints(RF.Tall_Comp4, ...
    representativeStimuli, selectedSites, 'crocodile');
validateCoveragePoints(monkeyPoints, monkey, 'monkey');
validateCoveragePoints(crocodilePoints, crocodile, 'crocodile');
validateBackgroundPoints(monkeyBackground, monkey, 'monkey');
validateBackgroundPoints(crocodileBackground, crocodile, 'crocodile');
assert(isequal(monkeyBackground{:, {'site', 'quartet'}}, ...
    crocodileBackground{:, {'site', 'quartet'}}), ...
    'Monkey and crocodile frames contain different background observations.');

monkeyDensity = calculateDensity( ...
    monkeyPoints, monkeyBackground, monkey, opt.BinWidth);
crocodileDensity = calculateDensity( ...
    crocodilePoints, crocodileBackground, crocodile, opt.BinWidth);
commonMaximum = max([monkeyDensity.counts(:); crocodileDensity.counts(:)]);
commonMaximum = max(commonMaximum, 1);

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', sprintf('Comp4 responsive %s RF coverage in canonical animals', ...
    areaName), ...
    'NumberTitle', 'off', 'Position', [60 40 1720 1050]);
layout = tiledlayout(h, 2, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');

axMonkeyScatter = nexttile(layout, 1);
plotCoverageScatter(axMonkeyScatter, monkeyPoints, monkeyBackground, ...
    monkey, 'Monkey');
axCrocodileScatter = nexttile(layout, 2);
plotCoverageScatter(axCrocodileScatter, crocodilePoints, ...
    crocodileBackground, crocodile, 'Crocodile');

axMonkeyDensity = nexttile(layout, 3);
plotCoverageDensity(axMonkeyDensity, monkeyDensity, monkey, ...
    'Monkey', commonMaximum);
axCrocodileDensity = nexttile(layout, 4);
plotCoverageDensity(axCrocodileDensity, crocodileDensity, ...
    crocodile, 'Crocodile', commonMaximum);

title(layout, {['Comp4 coverage by visually responsive ' char(areaName) ...
    ' RF centers ' ...
    sprintf('(SNR > %.1f)', opt.SNRThreshold)], ...
    sprintf(['%d sites; %d/%d quartets with at least %d correct trials ' ...
    'per stimulus; each site-quartet counted once'], ...
    numel(selectedSites), numel(eligibleQuartets), ...
    size(quartetTrialCounts, 1), opt.MinimumTrialsPerStimulus)}, ...
    'FontWeight', 'bold');
xlabel(layout, ['Canonical object coordinates. Overlap RFs enter both ' ...
    'animals; colors identify cue 1 versus cue 2. Grey dots are true ' ...
    'background observations; distant background points are clipped. ' ...
    'Grey density bins contain no observations.']);
coverageMap = parula(256);
coverageMap(1,:) = [0.78 0.78 0.78];
colormap(h, coverageMap);

summary = table( ...
    ["monkey"; "crocodile"], ...
    [height(monkeyPoints); height(crocodilePoints)], ...
    [numel(unique(monkeyPoints.site)); ...
     numel(unique(crocodilePoints.site))], ...
    [nnz(monkeyPoints.overlap); nnz(crocodilePoints.overlap)], ...
    [height(monkeyBackground); height(crocodileBackground)], ...
    [monkeyDensity.coverageFraction; crocodileDensity.coverageFraction], ...
    'VariableNames', {'object', 'nSiteQuartetObservations', ...
    'nUniqueSites', 'nOverlapObservations', ...
    'nBackgroundObservations', 'coveredBinFraction'});

OUT = struct();
OUT.description = ['Canonical monkey and crocodile coverage by RF centers ' ...
    'of visually responsive ' char(areaName) ' sites. One geometry entry is used per ' ...
    'eligible quartet; overlap observations enter both objects. Density ' ...
    'maps combine the focal-object and true-background observations.'];
OUT.area = areaName;
OUT.selectedSites = selectedSites;
OUT.snrThreshold = opt.SNRThreshold;
OUT.minimumTrialsPerStimulus = opt.MinimumTrialsPerStimulus;
OUT.trialCountsByStimulus = trialCounts;
OUT.quartetTrialCounts = quartetTrialCounts;
OUT.eligibleQuartets = eligibleQuartets;
OUT.excludedQuartets = excludedQuartets;
OUT.monkeyPoints = monkeyPoints;
OUT.crocodilePoints = crocodilePoints;
OUT.monkeyBackground = monkeyBackground;
OUT.crocodileBackground = crocodileBackground;
OUT.monkeyDensity = monkeyDensity;
OUT.crocodileDensity = crocodileDensity;
OUT.summary = summary;
OUT.sourceRFFile = rfFile;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = selectionFile;
OUT.figure = h;

fprintf('Comp4 %s canonical RF coverage\n', areaName);
fprintf('  Responsive %s sites: %d\n', areaName, numel(selectedSites));
fprintf('  Eligible quartets: %d/%d; excluded:', ...
    numel(eligibleQuartets), size(quartetTrialCounts, 1));
fprintf(' %d', excludedQuartets);
fprintf('\n');
disp(summary);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = sprintf(['comp4_%s_RF_canonical_coverage_SNR%0.1f_' ...
        'min%dtrials'], areaName, opt.SNRThreshold, ...
        opt.MinimumTrialsPerStimulus);
    stem = strrep(stem, '.', 'p');
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultFile = fullfile(metadataDir, [stem '.mat']);
    print(h, pngFile, '-dpng', '-r220');
    print(h, pdfFile, '-dpdf', '-bestfit');
    savefig(h, figFile);
    resultToSave = rmfield(OUT, 'figure');
    save(resultFile, 'resultToSave', '-v7.3');
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.resultFile = resultFile;
    fprintf('Saved %s\n', pngFile);
    fprintf('Saved %s\n', pdfFile);
end
end


function points = collectBackgroundPoints(Tall, stimuli, sites, objectName)
nMaximum = numel(stimuli) * numel(sites);
site = nan(nMaximum, 1);
quartet = nan(nMaximum, 1);
stimulus = nan(nMaximum, 1);
x = nan(nMaximum, 1);
y = nan(nMaximum, 1);
next = 0;

for stimulusIndex = 1:numel(stimuli)
    stimulusNumber = stimuli(stimulusIndex);
    geometry = Tall(stimulusNumber);
    T = geometry.T;
    isBackground = string(T.region(sites)) == "background";
    if strcmp(objectName, 'monkey')
        objectX = double(T.monkeyCanonicalX(sites));
        objectY = double(T.monkeyCanonicalY(sites));
    else
        objectX = double(T.crocodileCanonicalX(sites));
        objectY = double(T.crocodileCanonicalY(sites));
    end
    selectedRows = find(isBackground);
    nAdd = numel(selectedRows);
    rows = next + (1:nAdd);
    site(rows) = sites(selectedRows);
    quartet(rows) = double(geometry.quartet);
    stimulus(rows) = stimulusNumber;
    x(rows) = objectX(selectedRows);
    y(rows) = objectY(selectedRows);
    next = next + nAdd;
end

keep = (1:next).';
points = table(site(keep), quartet(keep), stimulus(keep), ...
    x(keep), y(keep), 'VariableNames', ...
    {'site', 'quartet', 'stimulus', 'x', 'y'});
end


function trialCounts = validateAndGetTrialCounts(R)
nObservations = double(R.nObservations);
trialCounts = reshape(nObservations(1,:,1), [], 1);
expected = repmat(reshape(trialCounts, 1, [], 1), ...
    size(nObservations, 1), 1, size(nObservations, 3));
assert(isequal(nObservations, expected), ...
    'Correct-trial counts differ across sites or response windows.');
end


function points = collectCoveragePoints(Tall, stimuli, sites, objectName)
nMaximum = numel(stimuli) * numel(sites);
site = nan(nMaximum, 1);
quartet = nan(nMaximum, 1);
stimulus = nan(nMaximum, 1);
cueIndex = nan(nMaximum, 1);
overlap = false(nMaximum, 1);
x = nan(nMaximum, 1);
y = nan(nMaximum, 1);
next = 0;

for stimulusIndex = 1:numel(stimuli)
    stimulusNumber = stimuli(stimulusIndex);
    geometry = Tall(stimulusNumber);
    T = geometry.T;
    assert(isequal(double(T.site(:)), (1:height(T)).'), ...
        'RF table rows do not match global site indices.');
    if strcmp(objectName, 'monkey')
        onObject = logical(T.onMonkey(sites));
        objectX = double(T.monkeyCanonicalX(sites));
        objectY = double(T.monkeyCanonicalY(sites));
        activeCue = double(geometry.monkeyCueIndex);
    else
        onObject = logical(T.onCrocodile(sites));
        objectX = double(T.crocodileCanonicalX(sites));
        objectY = double(T.crocodileCanonicalY(sites));
        activeCue = double(geometry.crocodileCueIndex);
    end
    selectedRows = find(onObject);
    nAdd = numel(selectedRows);
    rows = next + (1:nAdd);
    site(rows) = sites(selectedRows);
    quartet(rows) = double(geometry.quartet);
    stimulus(rows) = stimulusNumber;
    cueIndex(rows) = activeCue;
    overlap(rows) = logical(T.overlap(sites(selectedRows)));
    x(rows) = objectX(selectedRows);
    y(rows) = objectY(selectedRows);
    next = next + nAdd;
end

keep = (1:next).';
points = table(site(keep), quartet(keep), stimulus(keep), ...
    cueIndex(keep), overlap(keep), x(keep), y(keep), ...
    'VariableNames', {'site', 'quartet', 'stimulus', 'cueIndex', ...
    'overlap', 'x', 'y'});
end


function validateCoveragePoints(points, object, objectName)
assert(~isempty(points), 'No %s coverage observations were found.', objectName);
assert(all(isfinite(points.x) & isfinite(points.y)), ...
    '%s coverage contains invalid canonical coordinates.', objectName);
assert(all(ismember(points.cueIndex, [1 2])), ...
    '%s coverage contains an invalid cue index.', objectName);
assert(size(unique([points.site points.quartet], 'rows'), 1) == ...
    height(points), 'Duplicate site-quartet observations found for %s.', ...
    objectName);
inside = inpolygon(points.x, points.y, ...
    double(object.X(:)), double(object.Y(:)));
assert(all(inside), ...
    '%s membership disagrees with canonical-object coordinates.', objectName);
end


function validateBackgroundPoints(points, object, objectName)
assert(~isempty(points), 'No %s background observations were found.', ...
    objectName);
assert(all(isfinite(points.x) & isfinite(points.y)), ...
    '%s background contains invalid canonical coordinates.', objectName);
assert(size(unique([points.site points.quartet], 'rows'), 1) == ...
    height(points), ['Duplicate background site-quartet observations ' ...
    'found for %s.'], objectName);
inside = inpolygon(points.x, points.y, ...
    double(object.X(:)), double(object.Y(:)));
assert(~any(inside), ...
    '%s background points landed inside the canonical object.', objectName);
end


function density = calculateDensity(points, background, object, binWidth)
margin = 6 * binWidth;
xEdges = makeEdges([double(object.X(:)); ...
    min(object.X) - margin; max(object.X) + margin], binWidth);
yEdges = makeEdges([double(object.Y(:)); ...
    min(object.Y) - margin; max(object.Y) + margin], binWidth);
objectCounts = histcounts2(points.x, points.y, xEdges, yEdges);
backgroundCounts = histcounts2( ...
    background.x, background.y, xEdges, yEdges);
counts = objectCounts + backgroundCounts;
xCenters = xEdges(1:end-1) + diff(xEdges) / 2;
yCenters = yEdges(1:end-1) + diff(yEdges) / 2;
[centerX, centerY] = ndgrid(xCenters, yCenters);
insideObject = inpolygon(centerX, centerY, ...
    double(object.X(:)), double(object.Y(:)));
assert(sum(objectCounts(:)) == height(points), ...
    'Density bins do not contain all on-object RF observations.');
density = struct();
density.counts = counts;
density.objectCounts = objectCounts;
density.backgroundCounts = backgroundCounts;
density.xEdges = xEdges;
density.yEdges = yEdges;
density.xCenters = xCenters;
density.yCenters = yCenters;
density.insideObject = insideObject;
density.coverageFraction = nnz(insideObject & objectCounts > 0) / ...
    nnz(insideObject);
density.nBackgroundInView = sum(backgroundCounts(:));
end


function edges = makeEdges(values, binWidth)
lower = floor(min(values) / binWidth) * binWidth;
upper = ceil(max(values) / binWidth) * binWidth;
edges = lower:binWidth:upper;
if edges(end) < max(values)
    edges(end + 1) = edges(end) + binWidth;
end
end


function plotCoverageScatter(ax, points, background, object, objectLabel)
fill(ax, object.X, object.Y, [0.93 0.93 0.93], ...
    'EdgeColor', [0.18 0.18 0.18], 'LineWidth', 1.4);
hold(ax, 'on');
backgroundHandle = scatter(ax, background.x, background.y, 7, ...
    [0.42 0.42 0.42], 'o', 'filled', ...
    'MarkerFaceAlpha', 0.13, 'MarkerEdgeAlpha', 0.10);
cueColors = [0.08 0.45 0.76; 0.92 0.48 0.08];
handles = gobjects(4, 1);
labels = {'Background', 'Cue 1, object only', 'Cue 2, object only', ...
    'Cue 1, overlap', 'Cue 2, overlap'};
handleIndex = 0;
for isOverlap = [false true]
    marker = 'o';
    markerSize = 13;
    if isOverlap
        marker = 'd';
        markerSize = 18;
    end
    for cue = 1:2
        select = points.cueIndex == cue & points.overlap == isOverlap;
        handleIndex = handleIndex + 1;
        handles(handleIndex) = scatter(ax, points.x(select), points.y(select), ...
            markerSize, cueColors(cue,:), marker, 'filled', ...
            'MarkerFaceAlpha', 0.28, 'MarkerEdgeAlpha', 0.35);
    end
end
plotCues(ax, object);
setObjectAxes(ax, object);
xlabel(ax, 'Canonical x');
ylabel(ax, 'Canonical y');
    title(ax, sprintf(['%s RF-center samples: N=%d\n' ...
    '%d unique responsive sites'], objectLabel, height(points), ...
    numel(unique(points.site))), 'FontWeight', 'bold');
legend(ax, [backgroundHandle; handles], labels, ...
    'Location', 'southoutside', 'NumColumns', 3);
end


function plotCoverageDensity(ax, density, object, objectLabel, maximum)
imagesc(ax, density.xCenters, density.yCenters, ...
    density.counts.');
set(ax, 'YDir', 'normal');
hold(ax, 'on');
plot(ax, object.X, object.Y, '-', 'Color', [0.10 0.10 0.10], ...
    'LineWidth', 1.5);
plotCues(ax, object);
setDensityAxes(ax, density);
caxis(ax, [0 maximum]);
colorbarHandle = colorbar(ax);
ylabel(colorbarHandle, 'Site-quartet observations');
xlabel(ax, 'Canonical x');
ylabel(ax, 'Canonical y');
title(ax, sprintf(['%s and background density: %.1f%% of object bins sampled\n' ...
    '%d background observations in view; grey = zero'], ...
    objectLabel, 100 * density.coverageFraction, ...
    density.nBackgroundInView), ...
    'FontWeight', 'bold');
end


function setDensityAxes(ax, density)
xlim(ax, [density.xEdges(1) density.xEdges(end)]);
ylim(ax, [density.yEdges(1) density.yEdges(end)]);
axis(ax, 'equal');
grid(ax, 'on');
box(ax, 'off');
end


function plotCues(ax, object)
for cue = 1:size(object.cues, 1)
    plot(ax, object.cues(cue,1), object.cues(cue,2), 'p', ...
        'MarkerSize', 12, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
    text(ax, object.cues(cue,1), object.cues(cue,2), ...
        sprintf('  %d', cue), 'Color', 'k', 'FontWeight', 'bold', ...
        'VerticalAlignment', 'middle');
end
end


function setObjectAxes(ax, object)
x = double(object.X(:));
y = double(object.Y(:));
padding = 0.05 * max([max(x) - min(x), max(y) - min(y)]);
xlim(ax, [min(x) - padding, max(x) + padding]);
ylim(ax, [min(y) - padding, max(y) + padding]);
axis(ax, 'equal');
grid(ax, 'on');
box(ax, 'off');
end
