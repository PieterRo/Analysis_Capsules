function OUT = Plot_Comp4_Visual_Response_Maps(varargin)
%PLOT_COMP4_VISUAL_RESPONSE_MAPS Map late responses onto canonical objects.

% Object samples require the RF center to fall on the focal object only.
% Background samples require a true-background RF center farther than the
% requested distance from the other object. The four conditions in each
% quartet are averaged equally before projection.

p = inputParser;
p.addParameter('SNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinimumTrialsPerStimulus', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('OtherObjectDistanceDeg', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('WindowMs', [300 500], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < x(2));
p.addParameter('SmoothSigma', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('FramePadding', 90, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('SupportFraction', 0.01, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('ClipRange', [-1 2], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < 0 && x(2) > 0);
p.addParameter('FullSampleFrame', false, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('OutputRoot', '', ...
    @(x) ischar(x) || (isstring(x) && isscalar(x)));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
outputRoot = char(opt.OutputRoot);
if isempty(outputRoot)
    outputRoot = fullfile(cfg.resultsRoot, 'Comp4');
end
figuresDir = fullfile(outputRoot, 'figures');
outputMetadataDir = fullfile(outputRoot, 'metadata');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
responseFile = fullfile(metadataDir, 'comp4_responses_3window_raw_N.mat');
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
objects = struct();
objects.monkey = GeometryData.temp_figures.class2_complexity4;
objects.crocodile = GeometryData.temp_figures.class1_complexity4;

assert(height(siteTable) == 1024 && ...
    isequal(double(siteTable.site), (1:1024).'), ...
    'Visual-response site table is not in global site order.');
assert(numel(RF.Tall_Comp4) == size(R.meanAct, 2), ...
    'RF metadata and response cache have different stimulus counts.');
windowIndex = find(all(double(R.timeWindows) == opt.WindowMs(:).', 2), 1);
assert(~isempty(windowIndex), 'Response cache lacks the requested window.');

trialCounts = validateAndGetTrialCounts(R);
quartetTrialCounts = reshape(trialCounts, 4, []).';
eligibleQuartets = find(all( ...
    quartetTrialCounts >= opt.MinimumTrialsPerStimulus, 2));
excludedQuartets = find(~all( ...
    quartetTrialCounts >= opt.MinimumTrialsPerStimulus, 2));

areaNames = ["V1"; "V4"; "IT"];
objectNames = ["monkey"; "crocodile"];
areaResults = repmat(struct(), numel(areaNames), 1);
summaryRows = cell(numel(areaNames) * numel(objectNames), 1);
summaryIndex = 0;
for areaIndex = 1:numel(areaNames)
    areaName = areaNames(areaIndex);
    selected = string(siteTable.area) == areaName & ...
        isfinite(siteTable.bestColorSeparated) & ...
        siteTable.bestColorSeparated > opt.SNRThreshold;
    sites = double(siteTable.site(selected));
    assert(~isempty(sites), 'No visually responsive %s sites.', areaName);

    areaResults(areaIndex).area = areaName;
    areaResults(areaIndex).selectedSites = sites;
    for objectIndex = 1:numel(objectNames)
        objectName = objectNames(objectIndex);
        samples = collectSamples(RF.Tall_Comp4, R, siteTable, ...
            sites, eligibleQuartets, windowIndex, objectName, ...
            opt.OtherObjectDistanceDeg);
        map = smoothSamples(samples, objects.(char(objectName)), opt);
        areaResults(areaIndex).(char(objectName)).samples = samples;
        areaResults(areaIndex).(char(objectName)).map = map;

        summaryIndex = summaryIndex + 1;
        objectRows = samples.isObject;
        backgroundRows = samples.isBackground;
        summaryRows{summaryIndex} = table(areaName, objectName, ...
            numel(sites), nnz(objectRows), nnz(backgroundRows), ...
            map.nObjectSamplesInFrame, map.nBackgroundSamplesInFrame, ...
            numel(unique(samples.site(objectRows))), ...
            numel(unique(samples.site(backgroundRows))), ...
            mean(samples.responseZ(objectRows), 'omitnan'), ...
            mean(samples.responseZ(backgroundRows), 'omitnan'), ...
            mean(samples.normalizedResponse(objectRows), 'omitnan'), ...
            mean(samples.normalizedResponse(backgroundRows), 'omitnan'), ...
            'VariableNames', {'area', 'object', 'nSelectedSites', ...
            'nObjectSamples', 'nBackgroundSamples', ...
            'nObjectSamplesInFrame', 'nBackgroundSamplesInFrame', ...
            'nObjectSites', 'nBackgroundSites', 'meanObjectZ', ...
            'meanBackgroundZ', ...
            'meanObjectNormalized', 'meanBackgroundNormalized'});
    end
end
summary = vertcat(summaryRows{:});

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 canonical visual-response maps', ...
    'NumberTitle', 'off', 'Position', [40 35 1760 1420]);
if opt.FullSampleFrame
    h.Position = [40 35 1880 1770];
end
layout = tiledlayout(h, 3, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
responseMap = responseColormap(512, opt.ClipRange);
colormap(h, responseMap);
for areaIndex = 1:numel(areaNames)
    for objectIndex = 1:numel(objectNames)
        objectName = objectNames(objectIndex);
        object = objects.(char(objectName));
        result = areaResults(areaIndex).(char(objectName));
        ax = nexttile(layout, (areaIndex - 1) * 2 + objectIndex);
        plotResponseMap(ax, result.map, object, opt, responseMap);
        title(ax, sprintf(['%s | %s | N=%d sites\n' ...
            '%d object-only + %d strict-background samples'], ...
            areaNames(areaIndex), capitalize(objectName), ...
            numel(areaResults(areaIndex).selectedSites), ...
            result.map.nObjectSamplesInFrame, ...
            result.map.nBackgroundSamplesInFrame), 'FontWeight', 'bold');
    end
end
fieldLabel = '';
if opt.FullSampleFrame
    fieldLabel = ' (wide field)';
end
title(layout, {sprintf(['Comp4 visual-response maps%s, %.0f-%.0f ms | ' ...
    'visually responsive sites (response > %.1f)'], ...
    fieldLabel, opt.WindowMs(1), opt.WindowMs(2), opt.SNRThreshold), ...
    sprintf(['Object-only RF observations plus true background farther ' ...
    'than %.1f deg from the other object'], ...
    opt.OtherObjectDistanceDeg)}, 'FontWeight', 'bold');
if ~opt.FullSampleFrame
    xlabel(layout, ['Responses average all four quartet conditions equally ' ...
        'and are normalized within site as in the capsule spread map. ' ...
        'Grey indicates sampled locations with response near zero.']);
end

OUT = struct();
OUT.description = ['Comp4 late visual-response maps in canonical monkey ' ...
    'and crocodile coordinates. Object samples use object-only RF centers. ' ...
    'Background samples use region=background and exceed the stated ' ...
    'distance from the other object in final display degrees.'];
OUT.area = areaResults;
OUT.summary = summary;
OUT.options = opt;
OUT.eligibleQuartets = eligibleQuartets;
OUT.excludedQuartets = excludedQuartets;
OUT.quartetTrialCounts = quartetTrialCounts;
OUT.normalization = ['First subtract the pooled spontaneous mean and ' ...
    'divide by its SD, then divide by the site''s best color-separated ' ...
    'early/late response. This matches the per-site scaling used by the ' ...
    'capsule visual-response spread analysis.'];
OUT.sourceRFFile = rfFile;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceGeometryFile = geometryFile;
OUT.figure = h;

fprintf('Comp4 canonical visual-response maps\n');
fprintf('  Eligible quartets: %d/%d; excluded:', ...
    numel(eligibleQuartets), size(quartetTrialCounts, 1));
fprintf(' %d', excludedQuartets);
fprintf('\n');
disp(summary);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = sprintf(['comp4_visual_response_maps_monkey_crocodile_' ...
        '%g_%gms_background_gt%gdeg'], opt.WindowMs(1), ...
        opt.WindowMs(2), opt.OtherObjectDistanceDeg);
    stem = strrep(stem, '.', 'p');
    if opt.FullSampleFrame
        stem = [stem '_wide_field'];
    end
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    if exist(outputMetadataDir, 'dir') ~= 7
        mkdir(outputMetadataDir);
    end
    resultFile = fullfile(outputMetadataDir, [stem '.mat']);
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


function samples = collectSamples(Tall, R, siteTable, sites, quartets, ...
        windowIndex, objectName, otherDistanceDeg)
nMaximum = numel(sites) * numel(quartets);
site = nan(nMaximum, 1);
quartet = nan(nMaximum, 1);
x = nan(nMaximum, 1);
y = nan(nMaximum, 1);
responseZ = nan(nMaximum, 1);
normalizedResponse = nan(nMaximum, 1);
isObject = false(nMaximum, 1);
isBackground = false(nMaximum, 1);
next = 0;

muSpont = double(siteTable.muSpont(sites));
sdSpont = double(siteTable.sdSpont(sites));
responseScale = double(siteTable.bestColorSeparated(sites));
assert(all(isfinite(muSpont) & isfinite(sdSpont) & sdSpont > 0 & ...
    isfinite(responseScale) & responseScale > 0), ...
    'Selected sites lack valid response normalization.');

for quartetIndex = 1:numel(quartets)
    quartetNumber = quartets(quartetIndex);
    stimuli = 4 * (quartetNumber - 1) + (1:4);
    geometry = Tall(stimuli(1));
    T = geometry.T;
    assert(all([Tall(stimuli).quartet] == quartetNumber), ...
        'Stimulus quartet metadata is inconsistent.');

    response = mean(double(R.meanAct(sites, stimuli, windowIndex)), ...
        2, 'omitnan');
    response = reshape(response, [], 1);
    z = (response - muSpont) ./ sdSpont;
    normalized = z ./ responseScale;
    region = string(T.region(sites));
    if objectName == "monkey"
        onFocalObjectOnly = region == "monkey";
        strictBackground = region == "background" & ...
            double(T.distanceToCrocodileDeg(sites)) > otherDistanceDeg;
        canonicalX = double(T.monkeyCanonicalX(sites));
        canonicalY = double(T.monkeyCanonicalY(sites));
    else
        onFocalObjectOnly = region == "crocodile";
        strictBackground = region == "background" & ...
            double(T.distanceToMonkeyDeg(sites)) > otherDistanceDeg;
        canonicalX = double(T.crocodileCanonicalX(sites));
        canonicalY = double(T.crocodileCanonicalY(sites));
    end
    keep = (onFocalObjectOnly | strictBackground) & ...
        isfinite(canonicalX) & isfinite(canonicalY) & ...
        isfinite(z) & isfinite(normalized);
    selectedRows = find(keep);
    nAdd = numel(selectedRows);
    rows = next + (1:nAdd);
    site(rows) = sites(selectedRows);
    quartet(rows) = quartetNumber;
    x(rows) = canonicalX(selectedRows);
    y(rows) = canonicalY(selectedRows);
    responseZ(rows) = z(selectedRows);
    normalizedResponse(rows) = normalized(selectedRows);
    isObject(rows) = onFocalObjectOnly(selectedRows);
    isBackground(rows) = strictBackground(selectedRows);
    next = next + nAdd;
end

keepRows = (1:next).';
samples = table(site(keepRows), quartet(keepRows), x(keepRows), ...
    y(keepRows), responseZ(keepRows), normalizedResponse(keepRows), ...
    isObject(keepRows), isBackground(keepRows), ...
    'VariableNames', {'site', 'quartet', 'x', 'y', 'responseZ', ...
    'normalizedResponse', 'isObject', 'isBackground'});
assert(all(xor(samples.isObject, samples.isBackground)), ...
    'Object and background sample definitions overlap.');
assert(size(unique(samples{:, {'site', 'quartet'}}, 'rows'), 1) == ...
    height(samples), 'Duplicate site-quartet samples were collected.');
end


function map = smoothSamples(samples, object, opt)
if opt.FullSampleFrame
    xValues = [double(object.X(:)); samples.x];
    yValues = [double(object.Y(:)); samples.y];
else
    xValues = double(object.X(:));
    yValues = double(object.Y(:));
end
xMinimum = floor(min(xValues) - opt.FramePadding);
xMaximum = ceil(max(xValues) + opt.FramePadding);
yMinimum = floor(min(yValues) - opt.FramePadding);
yMaximum = ceil(max(yValues) + opt.FramePadding);
width = xMaximum - xMinimum + 1;
height = yMaximum - yMinimum + 1;

xi = round(samples.x) - xMinimum + 1;
yi = round(samples.y) - yMinimum + 1;
value = samples.normalizedResponse;
valid = isfinite(xi) & isfinite(yi) & isfinite(value) & ...
    xi >= 1 & xi <= width & yi >= 1 & yi <= height;
assert(any(valid), 'No response samples fall inside the display frame.');
if opt.FullSampleFrame
    assert(all(valid), 'A selected RF sample fell outside the wide frame.');
end
linearIndex = sub2ind([height width], yi(valid), xi(valid));
sumMap = reshape(accumarray(linearIndex, value(valid), ...
    [height * width 1], @sum, 0), [height width]);
countMap = reshape(accumarray(linearIndex, 1, ...
    [height * width 1], @sum, 0), [height width]);

radius = max(1, ceil(3 * opt.SmoothSigma));
coordinate = -radius:radius;
kernel = exp(-0.5 * (coordinate ./ opt.SmoothSigma).^2);
kernel = kernel / sum(kernel);
sumBlur = conv2(conv2(sumMap, kernel, 'same'), kernel', 'same');
weight = conv2(conv2(countMap, kernel, 'same'), kernel', 'same');
field = sumBlur ./ max(weight, eps);
field = min(max(field, opt.ClipRange(1)), opt.ClipRange(2));

minimumWeight = opt.SupportFraction * max(weight(:));
support = weight >= minimumWeight;
field(~support) = NaN;
supportAlpha = (weight - minimumWeight) ./ max(4 * minimumWeight, eps);
supportAlpha = min(max(supportAlpha, 0), 1);

coverageAlpha = 0.55 * supportAlpha;
coverageAlpha(~support) = 0;
magnitude = abs(field);
alphaThreshold = 0.05;
valueAlpha = (magnitude - alphaThreshold) ./ ...
    max(max(abs(opt.ClipRange)) - alphaThreshold, eps);
valueAlpha = min(max(valueAlpha, 0), 1);
valueAlpha = 0.08 + (0.95 - 0.08) .* valueAlpha;
valueAlpha(magnitude <= alphaThreshold | ~isfinite(field)) = 0;
activityAlpha = min(3 .* valueAlpha .* supportAlpha, 1);

map = struct();
map.field = field;
map.weight = weight;
map.support = support;
map.coverageAlpha = coverageAlpha;
map.activityAlpha = activityAlpha;
map.xLimits = [xMinimum xMaximum];
map.yLimits = [yMinimum yMaximum];
map.nSamplesInFrame = nnz(valid);
map.nObjectSamplesInFrame = nnz(valid & samples.isObject);
map.nBackgroundSamplesInFrame = nnz(valid & samples.isBackground);
end


function plotResponseMap(ax, map, object, opt, responseMap)
gray = repmat(reshape([0.55 0.55 0.55], 1, 1, 3), ...
    [size(map.field, 1), size(map.field, 2), 1]);
coverageImage = image(ax, map.xLimits, map.yLimits, gray);
set(coverageImage, 'AlphaData', map.coverageAlpha);
hold(ax, 'on');
responseImage = imagesc(ax, map.xLimits, map.yLimits, map.field);
set(responseImage, 'AlphaData', map.activityAlpha);
plot(ax, object.X, object.Y, '-', 'Color', [0.08 0.08 0.08], ...
    'LineWidth', 1.8);
for cue = 1:size(object.cues, 1)
    plot(ax, object.cues(cue,1), object.cues(cue,2), 'p', ...
        'MarkerSize', 9, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.0);
end
set(ax, 'YDir', 'normal');
if opt.FullSampleFrame
    axis(ax, 'image');
    xlim(ax, map.xLimits);
    ylim(ax, map.yLimits);
else
    xlim(ax, map.xLimits);
    ylim(ax, map.yLimits);
    axis(ax, 'image');
end
axis(ax, 'off');
colormap(ax, responseMap);
caxis(ax, opt.ClipRange);
cb = colorbar(ax);
cb.Ticks = opt.ClipRange(1):1:opt.ClipRange(2);
cb.Label.String = 'Normalized response';
end


function map = responseColormap(nColors, clipRange)
zeroPosition = (0 - clipRange(1)) / diff(clipRange);
redPosition = (0.8 - clipRange(1)) / diff(clipRange);
anchorPositions = [0 zeroPosition redPosition 1];
anchorColors = [0.00 0.68 0.95; ...
                1.00 1.00 1.00; ...
                0.95 0.03 0.03; ...
                1.00 0.93 0.10];
map = interp1(anchorPositions, anchorColors, ...
    linspace(0, 1, nColors), 'linear');
map = min(max(map, 0), 1);
end


function trialCounts = validateAndGetTrialCounts(R)
nObservations = double(R.nObservations);
trialCounts = reshape(nObservations(1,:,1), [], 1);
expected = repmat(reshape(trialCounts, 1, [], 1), ...
    size(nObservations, 1), 1, size(nObservations, 3));
assert(isequal(nObservations, expected), ...
    'Correct-trial counts differ across sites or response windows.');
end


function value = capitalize(value)
value = char(value);
value(1) = upper(value(1));
end
