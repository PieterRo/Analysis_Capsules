function OUT = Analyze_Comp4_Visual_Responsiveness(varargin)
%ANALYZE_COMP4_VISUAL_RESPONSIVENESS Compare color/window response metrics.

p = inputParser;
p.addParameter('ReferenceThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
responseFile = fullfile(metadataDir, ...
    'comp4_responses_3window_raw_N.mat');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
assert(isfile(responseFile), ...
    'Missing %s. Run Build_Comp4_Response_Cache first.', responseFile);
assert(isfile(rfFile), ...
    'Missing %s. Run Build_Comp4_RF_Metadata first.', rfFile);

S = load(responseFile, 'OUT');
G = load(rfFile, 'OUT');
R = S.OUT;
RF = G.OUT;
assert(strcmp(R.signalSource, 'raw ALLMUA'), ...
    'Expected a raw-ALLMUA response cache.');
assert(isequal(double(R.timeWindows), [-200 0; 40 240; 300 500]), ...
    'Unexpected response windows.');

[nSites, nStimuli, nWindows] = size(R.meanAct);
assert(nSites == 1024 && nWindows == 3 && ...
    numel(RF.Tall_Comp4) == nStimuli, ...
    'Response and RF metadata dimensions disagree.');

isPurple = false(nSites, nStimuli);
isYellow = false(nSites, nStimuli);
for stimulus = 1:nStimuli
    T = RF.Tall_Comp4(stimulus).T;
    assert(height(T) == nSites && all(double(T.site) == (1:nSites).'), ...
        'RF table site order is invalid for stimulus %d.', stimulus);
    visibleColor = string(T.visibleColorAtRF);
    isPurple(:,stimulus) = visibleColor == "purple";
    isYellow(:,stimulus) = visibleColor == "yellow";
end
isObject = isPurple | isYellow;

muSpont = nan(nSites, 1);
sdSpont = nan(nSites, 1);
nSpontObservations = zeros(nSites, 1);
for site = 1:nSites
    weights = double(squeeze(R.nObservations(site,:,1))).';
    means = double(squeeze(R.meanAct(site,:,1))).';
    meanSquares = double(squeeze(R.meanSqAct(site,:,1))).';
    valid = weights > 0 & isfinite(means) & isfinite(meanSquares);
    nSpontObservations(site) = sum(weights(valid));
    if nSpontObservations(site) <= 1
        continue;
    end
    muSpont(site) = sum(weights(valid) .* means(valid)) / ...
        nSpontObservations(site);
    secondMoment = sum(weights(valid) .* meanSquares(valid)) / ...
        nSpontObservations(site);
    populationVariance = max(0, secondMoment - muSpont(site)^2);
    sdSpont(site) = sqrt(populationVariance * ...
        nSpontObservations(site) / (nSpontObservations(site) - 1));
end

groups = struct();
groups.all = true(nSites, nStimuli);
groups.object = isObject;
groups.purple = isPurple;
groups.yellow = isYellow;
groupNames = fieldnames(groups);
windowNames = {'early', 'late'};
windowIndices = [2 3];
metrics = struct();
for groupIndex = 1:numel(groupNames)
    groupName = groupNames{groupIndex};
    for windowIndex = 1:numel(windowNames)
        windowName = windowNames{windowIndex};
        [mu, nTrials, nStimuliUsed] = weightedGroupMean( ...
            R, groups.(groupName), windowIndices(windowIndex));
        metrics.(groupName).(['mu' upperFirst(windowName)]) = mu;
        metrics.(groupName).(['nTrials' upperFirst(windowName)]) = nTrials;
        metrics.(groupName).(['nStimuli' upperFirst(windowName)]) = ...
            nStimuliUsed;
        metrics.(groupName).(windowName) = ...
            (mu - muSpont) ./ sdSpont;
    end
end

yellowEarly = metrics.yellow.early;
yellowLate = metrics.yellow.late;
purpleEarly = metrics.purple.early;
purpleLate = metrics.purple.late;
bestColorEarly = rowMaximum([yellowEarly purpleEarly]);
bestColorLate = rowMaximum([yellowLate purpleLate]);
bestColorSeparated = rowMaximum( ...
    [yellowEarly yellowLate purpleEarly purpleLate]);
bestColorCollapsed = rowMaximum( ...
    [metrics.object.early metrics.object.late]);
bestAllStimuli = rowMaximum([metrics.all.early metrics.all.late]);

site = (1:nSites).';
area = repmat("unknown", nSites, 1);
area(1:512) = "V1";
area(513:768) = "V4";
area(769:1024) = "IT";
hasInBoundsRF = RF.Tall_Comp4(1).T.inBounds;
siteTable = table(site, area, hasInBoundsRF, muSpont, sdSpont, ...
    nSpontObservations, yellowEarly, yellowLate, purpleEarly, purpleLate, ...
    metrics.object.early, metrics.object.late, metrics.all.early, ...
    metrics.all.late, bestColorEarly, bestColorLate, ...
    bestColorSeparated, bestColorCollapsed, bestAllStimuli, ...
    'VariableNames', {'site', 'area', 'hasInBoundsRF', 'muSpont', ...
    'sdSpont', 'nSpontObservations', 'yellowEarly', 'yellowLate', ...
    'purpleEarly', 'purpleLate', 'colorCollapsedEarly', ...
    'colorCollapsedLate', 'allStimuliEarly', 'allStimuliLate', ...
    'bestColorEarly', 'bestColorLate', 'bestColorSeparated', ...
    'bestColorCollapsed', 'bestAllStimuli'});

areaNames = ["V1"; "V4"; "IT"];
nAreaSites = zeros(3,1);
nValidNoise = zeros(3,1);
nValidColor = zeros(3,1);
nAboveAll = zeros(3,1);
nAboveCollapsed = zeros(3,1);
nAboveSeparated = zeros(3,1);
medianColorGain = nan(3,1);
for areaIndex = 1:numel(areaNames)
    select = area == areaNames(areaIndex);
    nAreaSites(areaIndex) = nnz(select);
    nValidNoise(areaIndex) = nnz(select & isfinite(sdSpont) & sdSpont > 0);
    nValidColor(areaIndex) = nnz(select & isfinite(bestColorSeparated));
    nAboveAll(areaIndex) = nnz(select & ...
        bestAllStimuli > opt.ReferenceThreshold);
    nAboveCollapsed(areaIndex) = nnz(select & ...
        bestColorCollapsed > opt.ReferenceThreshold);
    nAboveSeparated(areaIndex) = nnz(select & ...
        bestColorSeparated > opt.ReferenceThreshold);
    difference = bestColorSeparated(select) - bestColorCollapsed(select);
    medianColorGain(areaIndex) = median(difference, 'omitnan');
end
summary = table(areaNames, nAreaSites, nValidNoise, nValidColor, ...
    nAboveAll, nAboveCollapsed, nAboveSeparated, medianColorGain);

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 visual responsiveness by color and window', ...
    'NumberTitle', 'off', 'Position', [50 50 1800 1050]);
layout = tiledlayout(h, 2, 3, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
areaColors = [0.05 0.50 0.48; 0.82 0.25 0.18; 0.82 0.61 0.08];
earlyLateLimits = robustLimits([bestColorEarly; bestColorLate]);
comparisonLimits = robustLimits([bestColorCollapsed; bestColorSeparated]);
for areaIndex = 1:numel(areaNames)
    selectArea = area == areaNames(areaIndex);
    ax = nexttile(layout, areaIndex);
    valid = selectArea & isfinite(bestColorEarly) & isfinite(bestColorLate);
    scatter(ax, bestColorEarly(valid), bestColorLate(valid), 24, ...
        areaColors(areaIndex,:), 'filled', 'MarkerFaceAlpha', 0.55);
    hold(ax, 'on');
    plot(ax, earlyLateLimits, earlyLateLimits, ':', ...
        'Color', [0.35 0.35 0.35], 'LineWidth', 1.1);
    xline(ax, opt.ReferenceThreshold, '--', 'Color', [0.55 0.55 0.55]);
    yline(ax, opt.ReferenceThreshold, '--', 'Color', [0.55 0.55 0.55]);
    xlim(ax, earlyLateLimits); ylim(ax, earlyLateLimits);
    axis(ax, 'square'); grid(ax, 'on'); box(ax, 'off');
    xlabel(ax, 'Best color response, early (spontaneous SD)');
    ylabel(ax, 'Best color response, late (spontaneous SD)');
    title(ax, sprintf('%s: early versus late (N=%d)', ...
        areaNames(areaIndex), nnz(valid)));

    ax = nexttile(layout, areaIndex + 3);
    valid = selectArea & isfinite(bestColorCollapsed) & ...
        isfinite(bestColorSeparated);
    scatter(ax, bestColorCollapsed(valid), bestColorSeparated(valid), 24, ...
        areaColors(areaIndex,:), 'filled', 'MarkerFaceAlpha', 0.55);
    hold(ax, 'on');
    plot(ax, comparisonLimits, comparisonLimits, ':', ...
        'Color', [0.35 0.35 0.35], 'LineWidth', 1.1);
    xlim(ax, comparisonLimits); ylim(ax, comparisonLimits);
    axis(ax, 'square'); grid(ax, 'on'); box(ax, 'off');
    xlabel(ax, 'Color-collapsed best response (spontaneous SD)');
    ylabel(ax, 'Color-separated best response (spontaneous SD)');
    title(ax, sprintf('%s: effect of separating color (N=%d)', ...
        areaNames(areaIndex), nnz(valid)));
end
title(layout, {['Comp4 visual responsiveness from raw ALLMUA, ' ...
    'correct trials only'], ['Color at RF center; dashed lines show ' ...
    sprintf('the fixed inclusion threshold %.1f', ...
    opt.ReferenceThreshold)]}, 'FontWeight', 'bold');

OUT = struct();
OUT.description = ['Comp4 response relative to pooled spontaneous mean and ' ...
    'SD. Color groups use visibleColorAtRF; gray/invalid RFs are excluded ' ...
    'only from object/color-specific metrics.'];
OUT.siteTable = siteTable;
OUT.summary = summary;
OUT.metrics = metrics;
OUT.referenceThreshold = opt.ReferenceThreshold;
OUT.thresholdIsInclusionRule = true;
OUT.timeWindows = R.timeWindows;
OUT.sampledTimeWindows = R.sampledTimeWindows;
OUT.sourceResponseFile = responseFile;
OUT.sourceRFFile = rfFile;
OUT.figure = h;

fprintf('Comp4 visual responsiveness summary\n');
disp(summary);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_visual_responsiveness_color_windows';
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


function [mu, nTrials, nStimuli] = weightedGroupMean(R, group, window)
nSites = size(R.meanAct, 1);
mu = nan(nSites, 1);
nTrials = zeros(nSites, 1);
nStimuli = zeros(nSites, 1);
for site = 1:nSites
    response = double(squeeze(R.meanAct(site,:,window))).';
    weights = double(squeeze(R.nObservations(site,:,window))).';
    valid = group(site,:).' & weights > 0 & isfinite(response);
    nTrials(site) = sum(weights(valid));
    nStimuli(site) = nnz(valid);
    if nTrials(site) > 0
        mu(site) = sum(weights(valid) .* response(valid)) / nTrials(site);
    end
end
end


function value = rowMaximum(values)
value = max(values, [], 2, 'omitnan');
value(all(~isfinite(values), 2)) = NaN;
end


function value = upperFirst(value)
value = [upper(value(1)) value(2:end)];
end


function limits = robustLimits(values)
values = sort(values(isfinite(values)));
assert(~isempty(values), 'No finite values available for plotting.');
n = numel(values);
low = values(max(1, round(0.01 * n)));
high = values(min(n, round(0.99 * n)));
if low == high
    low = min(values);
    high = max(values);
end
padding = max(0.05 * (high - low), 0.1);
limits = [low - padding, high + padding];
end
