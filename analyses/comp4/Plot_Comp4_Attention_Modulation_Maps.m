function OUT = Plot_Comp4_Attention_Modulation_Maps(varargin)
%PLOT_COMP4_ATTENTION_MODULATION_MAPS Map object-specific attention d-prime.

% For each focal animal, positive values mean focal animal attended minus
% focal animal unattended. Purple and yellow are paired separately before
% pooling. All in-bounds RF observations are retained except overlap RFs:
% focal-object only, other-object only, and true background.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('WindowMs', [300 500], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < x(2));
p.addParameter('SmoothSigma', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('FramePadding', 100, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('SupportFraction', 0.01, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('ClipRange', [-0.5 0.5], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < 0 && x(2) > 0);
p.addParameter('OutsideMode', "all", ...
    @(x) any(strcmpi(string(x), ["all" "other" "background"])));
p.addParameter('ExpandITByAttention', false, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
outsideMode = lower(string(opt.OutsideMode));

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
attentionFile = fullfile(metadataDir, ...
    'comp4_attention_index_histograms_V1_V4_IT_300_500ms.mat');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
responseFile = fullfile(metadataDir, 'comp4_responses_3window_raw_N.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'temp_figs.mat');
assert(isfile(attentionFile), 'Missing %s.', attentionFile);
assert(isfile(rfFile), 'Missing %s.', rfFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);

AttentionData = load(attentionFile, 'resultToSave');
RFData = load(rfFile, 'OUT');
ResponseData = load(responseFile, 'OUT');
SelectionData = load(AttentionData.resultToSave.sourceSelectionFile, ...
    'resultToSave');
GeometryData = load(geometryFile, 'temp_figures');
attention = AttentionData.resultToSave;
if opt.ExpandITByAttention
    expanded = Analyze_Comp4_Attention_Index_Histograms( ...
        'ITSiteSelection', 'rf', 'SaveOutputs', false, ...
        'Visible', false);
    close(expanded.figure);
    assert(isequal(attention.eligibleQuartets, ...
        expanded.eligibleQuartets), ...
        'Expanded IT attention test changed eligible quartets.');
    attention.area(3) = expanded.area(3);
end
RF = RFData.OUT;
R = ResponseData.OUT;
selectionTable = SelectionData.resultToSave.siteTable;
objects = struct();
objects.monkey = GeometryData.temp_figures.class2_complexity4;
objects.crocodile = GeometryData.temp_figures.class1_complexity4;

assert(height(selectionTable) == 1024 && ...
    isequal(double(selectionTable.site), (1:1024).'), ...
    'Visual-response site table is not in global site order.');
assert(numel(RF.Tall_Comp4) == size(R.meanAct, 2), ...
    'RF metadata and response cache have different stimulus counts.');
windowIndex = find(all(double(R.timeWindows) == opt.WindowMs(:).', 2), 1);
assert(~isempty(windowIndex), 'Response cache lacks the requested window.');
trialCounts = validateAndGetTrialCounts(R);
quartetTrialCounts = reshape(trialCounts, 4, []).';
eligibleQuartets = attention.eligibleQuartets(:);
assert(all(all(quartetTrialCounts(eligibleQuartets,:) >= ...
    attention.options.MinimumTrialsPerStimulus)), ...
    'Saved eligible quartets violate the minimum trial criterion.');

areaNames = ["V1"; "V4"; "IT"];
objectNames = ["monkey"; "crocodile"];
areaResults = repmat(struct(), numel(areaNames), 1);
summaryRows = cell(numel(areaNames) * numel(objectNames), 1);
summaryIndex = 0;
for areaIndex = 1:numel(areaNames)
    source = attention.area(areaIndex);
    assert(source.area == areaNames(areaIndex), ...
        'Attention-result area order is invalid.');
    significant = source.siteTable.validSite & ...
        source.siteTable.pValue < opt.Alpha;
    sites = double(source.siteTable.site(significant));
    assert(~isempty(sites), 'No significant %s sites.', areaNames(areaIndex));
    areaResults(areaIndex).area = areaNames(areaIndex);
    areaResults(areaIndex).selectedSites = sites;
    minimumVisualScale = 0;
    if areaNames(areaIndex) == "IT" && opt.ExpandITByAttention
        minimumVisualScale = attention.options.SNRThreshold;
    end

    for objectIndex = 1:numel(objectNames)
        objectName = objectNames(objectIndex);
        allSamples = collectMatchedSamples(RF.Tall_Comp4, R, ...
            selectionTable, sites, eligibleQuartets, windowIndex, ...
            objectName, minimumVisualScale);
        samples = selectOutsideMode(allSamples, outsideMode);
        map = rasterizeDprime(samples, objects.(char(objectName)), opt);
        areaResults(areaIndex).(char(objectName)).samples = samples;
        areaResults(areaIndex).(char(objectName)).map = map;

        sampleDprime = calculateSampleDprime(samples);
        summaryIndex = summaryIndex + 1;
        summaryRows{summaryIndex} = table(areaNames(areaIndex), objectName, ...
            numel(sites), height(samples), ...
            nnz(samples.region == "focal"), ...
            nnz(samples.region == "other"), ...
            nnz(samples.region == "background"), ...
            map.nSamplesInFrame, map.nFocalSamplesInFrame, ...
            map.nOtherSamplesInFrame, map.nBackgroundSamplesInFrame, ...
            median(sampleDprime(samples.region == "focal"), 'omitnan'), ...
            median(sampleDprime(samples.region == "other"), 'omitnan'), ...
            median(sampleDprime(samples.region == "background"), 'omitnan'), ...
            map.fieldRange(1), map.fieldRange(2), map.fractionClipped, ...
            'VariableNames', {'area', 'focalObject', 'nSignificantSites', ...
            'nSamples', 'nFocalSamples', 'nOtherSamples', ...
            'nBackgroundSamples', 'nSamplesInFrame', ...
            'nFocalSamplesInFrame', 'nOtherSamplesInFrame', ...
            'nBackgroundSamplesInFrame', 'medianFocalDprime', ...
            'medianOtherDprime', 'medianBackgroundDprime', ...
            'fieldMinimum', 'fieldMaximum', ...
            'fractionClipped'});
    end
end
summary = vertcat(summaryRows{:});

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 object-specific attentional-modulation maps', ...
    'NumberTitle', 'off', 'Position', [40 35 1760 1420]);
layout = tiledlayout(h, 3, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
attentionMap = attentionColormap(512);
for areaIndex = 1:numel(areaNames)
    for objectIndex = 1:numel(objectNames)
        objectName = objectNames(objectIndex);
        object = objects.(char(objectName));
        result = areaResults(areaIndex).(char(objectName));
        ax = nexttile(layout, (areaIndex - 1) * 2 + objectIndex);
        plotAttentionMap(ax, result.map, object, opt, attentionMap);
        title(ax, sprintf(['%s | %s attended - unattended | N=%d sites\n' ...
            '%d focal + %d other + %d background samples'], ...
            areaNames(areaIndex), capitalize(objectName), ...
            numel(areaResults(areaIndex).selectedSites), ...
            result.map.nFocalSamplesInFrame, ...
            result.map.nOtherSamplesInFrame, ...
            result.map.nBackgroundSamplesInFrame), ...
            'FontWeight', 'bold');
    end
end
selectionLabel = outsideModeDescription(outsideMode);
if opt.ExpandITByAttention
    selectionLabel = [selectionLabel ...
        '; IT includes RF-estimated attention sites (0.7 scale floor)'];
end
title(layout, {sprintf(['Comp4 object-specific attentional modulation ' ...
    'd'', %.0f-%.0f ms'], opt.WindowMs(1), opt.WindowMs(2)), ...
    sprintf(['Sites significant in the paired-quartet attention test ' ...
    '(p<%.2f uncorrected); overlap excluded; %s'], ...
    opt.Alpha, selectionLabel)}, ...
    'FontWeight', 'bold');
xlabel(layout, ['Purple and yellow are matched separately. ' ...
    outsideModeFootnote(outsideMode) ...
    ' Late spatial separation is conditional on site selection.']);

OUT = struct();
OUT.description = ['Comp4 focal-object attended-minus-unattended d-prime ' ...
    'maps for attention-significant V1, V4, and IT sites. Color is matched ' ...
    'within quartet. All in-bounds focal-only, other-only, and background ' ...
    'RF observations are retained; overlap observations are excluded.'];
OUT.area = areaResults;
OUT.summary = summary;
OUT.options = opt;
OUT.outsideMode = outsideMode;
OUT.eligibleQuartets = eligibleQuartets;
OUT.quartetTrialCounts = quartetTrialCounts;
OUT.normalization = ['Responses are baseline-subtracted and divided by ' ...
    'the site''s best color-separated visual response before local first ' ...
    'and second moments are pooled. D-prime uses the pooled T and D ' ...
    'variance, matching the capsule attention-spread analysis.'];
if opt.ExpandITByAttention
    OUT.normalization = [OUT.normalization ' For IT sites below the ' ...
        'visual-response threshold, the normalization denominator is ' ...
        'floored at 0.7 spontaneous SD; previously included sites and ' ...
        'V1/V4 keep their original scale.'];
end
OUT.sourceAttentionFile = attentionFile;
OUT.sourceRFFile = rfFile;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = attention.sourceSelectionFile;
OUT.sourceGeometryFile = geometryFile;
OUT.figure = h;

fprintf('Comp4 object-specific attentional-modulation maps\n');
disp(summary);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = sprintf(['comp4_attention_modulation_maps_monkey_crocodile_' ...
        '%g_%gms_significant_no_overlap'], ...
        opt.WindowMs(1), opt.WindowMs(2));
    if outsideMode ~= "all"
        stem = sprintf(['comp4_attention_modulation_maps_monkey_crocodile_' ...
            '%g_%gms_significant_outside_%s_no_overlap'], ...
            opt.WindowMs(1), opt.WindowMs(2), outsideMode);
    end
    if opt.ExpandITByAttention
        stem = sprintf('comp4_attn_maps_%g_%gms_%s_IT_RFexpanded', ...
            opt.WindowMs(1), opt.WindowMs(2), outsideMode);
    end
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultFile = fullfile(metadataDir, [stem '.mat']);
    print(h, pngFile, '-dpng', '-r220');
    if opt.ExpandITByAttention
        set(h, 'PaperUnits', 'inches', 'PaperSize', [17.6 14.2], ...
            'PaperPosition', [0 0 17.6 14.2]);
        print(h, pdfFile, '-dpdf', '-painters');
    else
        print(h, pdfFile, '-dpdf', '-bestfit');
    end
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


function samples = selectOutsideMode(samples, outsideMode)
switch outsideMode
    case "all"
        keep = true(height(samples), 1);
    case "other"
        keep = samples.region == "focal" | samples.region == "other";
    case "background"
        keep = samples.region == "focal" | samples.region == "background";
    otherwise
        error('Unknown outside mode %s.', outsideMode);
end
samples = samples(keep,:);
assert(any(samples.region == "focal"), ...
    'Outside-mode selection removed all focal-object samples.');
if outsideMode ~= "all"
    assert(any(samples.region == outsideMode), ...
        'Outside-mode selection has no %s samples.', outsideMode);
end
end


function samples = collectMatchedSamples(Tall, R, selectionTable, sites, ...
        quartets, windowIndex, focalObject, minimumVisualScale)
nMaximum = 2 * numel(sites) * numel(quartets);
site = nan(nMaximum, 1);
quartet = nan(nMaximum, 1);
color = strings(nMaximum, 1);
x = nan(nMaximum, 1);
y = nan(nMaximum, 1);
muT = nan(nMaximum, 1);
m2T = nan(nMaximum, 1);
muD = nan(nMaximum, 1);
m2D = nan(nMaximum, 1);
weight = nan(nMaximum, 1);
region = strings(nMaximum, 1);
next = 0;

baseline = double(selectionTable.muSpont(sites));
sdSpont = double(selectionTable.sdSpont(sites));
bestResponseZ = double(selectionTable.bestColorSeparated(sites));
if minimumVisualScale > 0
    scale = sdSpont .* max(bestResponseZ, minimumVisualScale);
else
    scale = sdSpont .* bestResponseZ;
end
assert(all(isfinite(baseline) & isfinite(scale) & scale > 0), ...
    'Selected sites lack valid response normalization.');
colorNames = ["purple" "yellow"];

for quartetIndex = 1:numel(quartets)
    quartetNumber = quartets(quartetIndex);
    stimuli = 4 * (quartetNumber - 1) + (1:4);
    geometry = Tall(stimuli(1));
    T = geometry.T;
    assert(all([Tall(stimuli).quartet] == quartetNumber), ...
        'Stimulus quartet metadata is inconsistent.');
    attendedObject = string({Tall(stimuli).attendedObject});
    if focalObject == "monkey"
        focalColor = string({Tall(stimuli).monkeyColor});
        canonicalX = double(T.monkeyCanonicalX(sites));
        canonicalY = double(T.monkeyCanonicalY(sites));
        focalRegion = "monkey";
        otherRegion = "crocodile";
    else
        focalColor = string({Tall(stimuli).crocodileColor});
        canonicalX = double(T.crocodileCanonicalX(sites));
        canonicalY = double(T.crocodileCanonicalY(sites));
        focalRegion = "crocodile";
        otherRegion = "monkey";
    end
    regionRaw = string(T.region(sites));
    validGeometry = logical(T.inBounds(sites)) & ~logical(T.overlap(sites)) & ...
        isfinite(canonicalX) & isfinite(canonicalY);

    regionLabel = strings(numel(sites), 1);
    regionLabel(regionRaw == focalRegion) = "focal";
    regionLabel(regionRaw == otherRegion) = "other";
    regionLabel(regionRaw == "background") = "background";
    assert(all(regionLabel(validGeometry) ~= ""), ...
        'A non-overlap RF observation has an unknown region.');

    for colorIndex = 1:numel(colorNames)
        colorName = colorNames(colorIndex);
        targetMask = attendedObject == focalObject & ...
            focalColor == colorName;
        distractorMask = attendedObject ~= focalObject & ...
            focalColor == colorName;
        assert(nnz(targetMask) == 1 && nnz(distractorMask) == 1, ...
            ['Quartet %d does not contain one color-matched focal-attended ' ...
            'and focal-unattended condition.'], quartetNumber);
        stimulusT = stimuli(targetMask);
        stimulusD = stimuli(distractorMask);
        [thisMuT, thisM2T] = normalizedMoments( ...
            R, sites, stimulusT, windowIndex, baseline, scale);
        [thisMuD, thisM2D] = normalizedMoments( ...
            R, sites, stimulusD, windowIndex, baseline, scale);
        thisWeight = min( ...
            reshape(double(R.nObservations(sites, stimulusT, windowIndex)), ...
                [], 1), ...
            reshape(double(R.nObservations(sites, stimulusD, windowIndex)), ...
                [], 1));
        keep = validGeometry & isfinite(thisMuT) & isfinite(thisM2T) & ...
            isfinite(thisMuD) & isfinite(thisM2D) & ...
            isfinite(thisWeight) & thisWeight > 0;
        selectedRows = find(keep);
        nAdd = numel(selectedRows);
        rows = next + (1:nAdd);
        site(rows) = sites(selectedRows);
        quartet(rows) = quartetNumber;
        color(rows) = colorName;
        x(rows) = canonicalX(selectedRows);
        y(rows) = canonicalY(selectedRows);
        muT(rows) = thisMuT(selectedRows);
        m2T(rows) = thisM2T(selectedRows);
        muD(rows) = thisMuD(selectedRows);
        m2D(rows) = thisM2D(selectedRows);
        weight(rows) = thisWeight(selectedRows);
        region(rows) = regionLabel(selectedRows);
        next = next + nAdd;
    end
end

keepRows = (1:next).';
samples = table(site(keepRows), quartet(keepRows), color(keepRows), ...
    x(keepRows), y(keepRows), muT(keepRows), m2T(keepRows), ...
    muD(keepRows), m2D(keepRows), weight(keepRows), region(keepRows), ...
    'VariableNames', {'site', 'quartet', 'color', 'x', 'y', ...
    'muTarget', 'meanSquareTarget', 'muDistractor', ...
    'meanSquareDistractor', 'weight', 'region'});
assert(~any(samples.region == "overlap" | samples.region == ""), ...
    'Overlap or unlabeled RF observations entered the sample table.');
assert(size(unique(samples{:, {'site', 'quartet'}}, 'rows'), 1) * 2 == ...
    height(samples), 'Expected exactly two color-matched samples per pair.');
end


function dprime = calculateSampleDprime(samples)
varianceTarget = max(0, ...
    samples.meanSquareTarget - samples.muTarget .^ 2);
varianceDistractor = max(0, ...
    samples.meanSquareDistractor - samples.muDistractor .^ 2);
denominator = sqrt(0.5 * (varianceTarget + varianceDistractor));
dprime = (samples.muTarget - samples.muDistractor) ./ denominator;
dprime(~isfinite(dprime) | denominator <= 1e-6) = NaN;
end


function [mu, secondMoment] = normalizedMoments( ...
        R, sites, stimulus, windowIndex, baseline, scale)
rawMean = reshape(double(R.meanAct(sites, stimulus, windowIndex)), [], 1);
rawSecondMoment = reshape( ...
    double(R.meanSqAct(sites, stimulus, windowIndex)), [], 1);
mu = (rawMean - baseline) ./ scale;
secondMoment = (rawSecondMoment - 2 .* baseline .* rawMean + ...
    baseline .^ 2) ./ (scale .^ 2);
end


function map = rasterizeDprime(samples, object, opt)
xMinimum = floor(min(double(object.X(:))) - opt.FramePadding);
xMaximum = ceil(max(double(object.X(:))) + opt.FramePadding);
yMinimum = floor(min(double(object.Y(:))) - opt.FramePadding);
yMaximum = ceil(max(double(object.Y(:))) + opt.FramePadding);
width = xMaximum - xMinimum + 1;
height = yMaximum - yMinimum + 1;

xi = round(samples.x) - xMinimum + 1;
yi = round(samples.y) - yMinimum + 1;
w = samples.weight;
valid = isfinite(xi) & isfinite(yi) & isfinite(w) & w > 0 & ...
    isfinite(samples.muTarget) & isfinite(samples.meanSquareTarget) & ...
    isfinite(samples.muDistractor) & ...
    isfinite(samples.meanSquareDistractor) & ...
    xi >= 1 & xi <= width & yi >= 1 & yi <= height;
assert(any(valid), 'No attention samples fall inside the display frame.');
linearIndex = sub2ind([height width], yi(valid), xi(valid));
weightMap = mapSum(linearIndex, w(valid), height, width);
sumTMap = mapSum(linearIndex, ...
    w(valid) .* samples.muTarget(valid), height, width);
sumT2Map = mapSum(linearIndex, ...
    w(valid) .* samples.meanSquareTarget(valid), height, width);
sumDMap = mapSum(linearIndex, ...
    w(valid) .* samples.muDistractor(valid), height, width);
sumD2Map = mapSum(linearIndex, ...
    w(valid) .* samples.meanSquareDistractor(valid), height, width);
coverageMap = mapSum(linearIndex, ones(nnz(valid), 1), height, width);

radius = max(1, ceil(3 * opt.SmoothSigma));
coordinate = -radius:radius;
kernel = exp(-0.5 * (coordinate ./ opt.SmoothSigma).^2);
kernel = kernel / sum(kernel);
blur = @(value) conv2(conv2(value, kernel, 'same'), kernel', 'same');
weightField = blur(weightMap);
sumT = blur(sumTMap);
sumT2 = blur(sumT2Map);
sumD = blur(sumDMap);
sumD2 = blur(sumD2Map);
coverageWeight = blur(coverageMap);

meanT = sumT ./ max(weightField, eps);
meanD = sumD ./ max(weightField, eps);
varianceT = max(0, sumT2 ./ max(weightField, eps) - meanT .^ 2);
varianceD = max(0, sumD2 ./ max(weightField, eps) - meanD .^ 2);
denominator = sqrt(0.5 * (varianceT + varianceD));
field = (meanT - meanD) ./ denominator;
minimumWeight = opt.SupportFraction * max(weightField(:));
support = weightField >= minimumWeight & isfinite(field) & ...
    denominator > 1e-6;
field(~support) = NaN;

supportAlpha = (weightField - minimumWeight) ./ ...
    max(4 * minimumWeight, eps);
supportAlpha = min(max(supportAlpha, 0), 1);
coverageAlpha = 0.55 * supportAlpha;
coverageAlpha(~support) = 0;
magnitude = abs(field);
alphaThreshold = 0.02;
valueAlpha = (magnitude - alphaThreshold) ./ ...
    max(max(abs(opt.ClipRange)) - alphaThreshold, eps);
valueAlpha = min(max(valueAlpha, 0), 1);
activityAlpha = min(2.5 * 0.95 .* valueAlpha .* supportAlpha, 1);
activityAlpha(magnitude <= alphaThreshold | ~support) = 0;

finiteField = field(isfinite(field));
map = struct();
map.field = field;
map.weight = weightField;
map.coverageWeight = coverageWeight;
map.support = support;
map.coverageAlpha = coverageAlpha;
map.activityAlpha = activityAlpha;
map.xLimits = [xMinimum xMaximum];
map.yLimits = [yMinimum yMaximum];
map.nSamplesInFrame = nnz(valid);
map.nFocalSamplesInFrame = nnz(valid & samples.region == "focal");
map.nOtherSamplesInFrame = nnz(valid & samples.region == "other");
map.nBackgroundSamplesInFrame = ...
    nnz(valid & samples.region == "background");
map.fieldRange = [min(finiteField) max(finiteField)];
map.fractionClipped = mean(finiteField < opt.ClipRange(1) | ...
    finiteField > opt.ClipRange(2));
end


function value = mapSum(linearIndex, sampleValue, height, width)
value = reshape(accumarray(linearIndex, sampleValue, ...
    [height * width 1], @sum, 0), [height width]);
end


function plotAttentionMap(ax, map, object, opt, attentionMap)
gray = repmat(reshape([0.55 0.55 0.55], 1, 1, 3), ...
    [size(map.field, 1), size(map.field, 2), 1]);
coverageImage = image(ax, map.xLimits, map.yLimits, gray);
set(coverageImage, 'AlphaData', map.coverageAlpha);
hold(ax, 'on');
attentionImage = imagesc(ax, map.xLimits, map.yLimits, map.field);
set(attentionImage, 'AlphaData', map.activityAlpha);
plot(ax, object.X, object.Y, '-', 'Color', [0.08 0.08 0.08], ...
    'LineWidth', 1.8);
for cue = 1:size(object.cues, 1)
    plot(ax, object.cues(cue,1), object.cues(cue,2), 'p', ...
        'MarkerSize', 9, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.0);
end
set(ax, 'YDir', 'normal');
xlim(ax, map.xLimits);
ylim(ax, map.yLimits);
axis(ax, 'image');
axis(ax, 'off');
colormap(ax, attentionMap);
caxis(ax, opt.ClipRange);
cb = colorbar(ax);
cb.Ticks = opt.ClipRange(1):0.25:opt.ClipRange(2);
cb.Label.String = 'Attention d'' (focal attended - unattended)';
end


function map = attentionColormap(nColors)
anchorPositions = [0 0.5 1];
anchorColors = [0.03 0.22 0.72; ...
                1.00 1.00 1.00; ...
                0.82 0.00 0.02];
map = interp1(anchorPositions, anchorColors, ...
    linspace(0, 1, nColors), 'linear');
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


function value = outsideModeDescription(outsideMode)
switch outsideMode
    case "all"
        value = 'focal, other-animal, and background RFs included';
    case "other"
        value = 'focal and other-animal RFs only';
    case "background"
        value = 'focal and true-background RFs only';
end
end


function value = outsideModeFootnote(outsideMode)
switch outsideMode
    case "all"
        value = ['Every valid non-overlap RF position is included: focal ' ...
            'animal, other animal, and background.'];
    case "other"
        value = ['Focal-animal and other-animal RF positions are included; ' ...
            'true background is excluded.'];
    case "background"
        value = ['Focal-animal and true-background RF positions are ' ...
            'included; the other animal is excluded.'];
end
end
