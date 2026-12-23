function OUT = Plot_CompNat_Visual_Response_Maps(varargin)
% Map late visual responses into canonical monkey/crocodile coordinates.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'comp4'));
cfg = config();

p = inputParser;
addParameter(p, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
addParameter(p, 'SNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
addParameter(p, 'MinimumTrialsPerStimulus', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'OtherObjectDistanceDeg', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
addParameter(p, 'WindowMs', [300 500], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < x(2));
addParameter(p, 'SmoothSigma', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'FramePadding', 30, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
addParameter(p, 'SupportFraction', 0.01, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
addParameter(p, 'ClipRange', [-1 2], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < 0 && x(2) > 0);
parse(p, varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot, 'metadata');
figuresDir = fullfile(outputRoot, 'figures');
responseFile = fullfile(metadataDir, 'comp_nat_responses_3window_raw_N.mat');
visibilityFile = fullfile(metadataDir, 'comp_nat_rf_visible_object_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp_nat_visual_responsiveness_object_windows_N.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', 'temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
calibrationFile = fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat');
assert(isfile(responseFile) && isfile(visibilityFile) && ...
    isfile(selectionFile) && isfile(geometryFile) && ...
    isfile(sessionFile) && isfile(calibrationFile), ...
    'A required CompNat input file is missing.');

A = load(responseFile, 'OUT');
B = load(visibilityFile, 'OUT');
C = load(selectionFile, 'OUT');
G = load(geometryFile, 'temp_figures');
S = load(sessionFile, 'ALLMAT', 'ALLCOORDS');
Cal = load(calibrationFile, 'pixperdeg');
R = A.OUT;
RF = B.OUT;
siteTable = C.OUT.siteTable;
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
pixelsPerDegree = double(Cal.pixperdeg);
assert(isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'Invalid Nilson display calibration.');
assert(isequal(double(siteTable.site), (1:1024).'), ...
    'The selection table is not in global site order.');
windowIndex = find(all(double(R.timeWindows) == opt.WindowMs(:).',2),1);
assert(~isempty(windowIndex), 'Response cache lacks this window.');
trialCounts = double(reshape(R.nObservations(1,:,1), [], 1));
expected = repmat(reshape(trialCounts, 1, [], 1), ...
    size(R.nObservations,1), 1, size(R.nObservations,3));
assert(numel(trialCounts) == 160 && ...
    isequal(double(R.nObservations), expected), ...
    'Correct-trial counts differ across sites or windows.');
pairCounts = reshape(trialCounts, 2, []).';
eligiblePairs = find(all(pairCounts >= opt.MinimumTrialsPerStimulus,2));
assert(~isempty(eligiblePairs), 'No pairs meet the trial rule.');

areas = ["V1"; "V4"; "IT"];
objectNames = ["monkey"; "crocodile"];
areaResult = repmat(struct(), 3, 1);
summaryRows = cell(6,1);
rowIndex = 0;
for a = 1:3
    if areas(a) == "IT"
        scale = siteTable.itPairMax;
    else
        scale = siteTable.maxFour;
    end
    sites = double(siteTable.site(siteTable.area == areas(a) & ...
        RF.inBounds & isfinite(scale) & scale > opt.SNRThreshold));
    assert(~isempty(sites) && all(RF.xRF(sites) >= -512 & ...
        RF.xRF(sites) <= 512 & RF.yRF(sites) >= -384 & ...
        RF.yRF(sites) <= 384), ...
        'Selected %s RFs must be within the screen.', areas(a));
    assert(all(isfinite(siteTable.muSpont(sites)) & ...
        isfinite(siteTable.sdSpont(sites)) & ...
        siteTable.sdSpont(sites) > 0), ...
        'Selected sites lack spontaneous-response normalization.');
    areaResult(a).area = areas(a);
    areaResult(a).selectedSites = sites;
    for obj = 1:2
        samples = collectSamples(S, objects, R, RF, siteTable, ...
            sites, eligiblePairs, windowIndex, obj, ...
            pixelsPerDegree * opt.OtherObjectDistanceDeg, scale);
        map = smoothSamples(samples, objects{3-obj}, opt);
        name = char(objectNames(obj));
        areaResult(a).(name).samples = samples;
        areaResult(a).(name).map = map;
        rowIndex = rowIndex + 1;
        objectRows = samples.isObject;
        backgroundRows = samples.isBackground;
        summaryRows{rowIndex} = table(areas(a), objectNames(obj), ...
            numel(sites), nnz(objectRows), nnz(backgroundRows), ...
            map.nObjectSamplesInFrame, map.nBackgroundSamplesInFrame, ...
            numel(unique(samples.site(objectRows))), ...
            numel(unique(samples.site(backgroundRows))), ...
            mean(samples.responseZ(objectRows), 'omitnan'), ...
            mean(samples.responseZ(backgroundRows), 'omitnan'), ...
            mean(samples.normalizedResponse(objectRows), 'omitnan'), ...
            mean(samples.normalizedResponse(backgroundRows), 'omitnan'), ...
            'VariableNames', {'area','object','nSelectedSites', ...
            'nObjectSamples','nBackgroundSamples', ...
            'nObjectSamplesInFrame','nBackgroundSamplesInFrame', ...
            'nObjectSites','nBackgroundSites','meanObjectZ', ...
            'meanBackgroundZ','meanObjectNormalized', ...
            'meanBackgroundNormalized'});
    end
end
summary = vertcat(summaryRows{:});

h = figure('Color', 'w', 'Visible', 'off', ...
    'Name', 'CompNat canonical visual-response maps', ...
    'NumberTitle', 'off', 'Position', [40 35 1880 1770]);
layout = tiledlayout(h, 3, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
responseMap = responseColormap(512, opt.ClipRange);
for a = 1:3
    for obj = 1:2
        name = char(objectNames(obj));
        result = areaResult(a).(name);
        ax = nexttile(layout, (a-1)*2 + obj);
        plotResponseMap(ax, result.map, objects{3-obj}, ...
            opt, responseMap);
        title(ax, sprintf(['%s | %s | %d sites\n' ...
            '%d object-only + %d strict-background samples'], ...
            areas(a), capitalize(name), ...
            numel(areaResult(a).selectedSites), ...
            result.map.nObjectSamplesInFrame, ...
            result.map.nBackgroundSamplesInFrame), ...
            'FontWeight', 'bold');
    end
end
title(layout, {sprintf(['CompNat visual-response maps, %.0f-%.0f ms | ' ...
    'visually responsive sites (score > %.1f)'], ...
    opt.WindowMs(1), opt.WindowMs(2), opt.SNRThreshold), ...
    sprintf(['Object-only RFs and true background > %.1f deg ' ...
    'from the other object; equal average of both images per pair'], ...
    opt.OtherObjectDistanceDeg)}, 'FontWeight', 'bold');

OUT = struct();
OUT.description = ['CompNat visual-response maps in canonical monkey ' ...
    'and crocodile coordinates. IT uses pair-based maximum > threshold; ' ...
    'V1/V4 use four-window RF maximum > threshold. Object-only samples ' ...
    'exclude overlap; background samples are true background farther ' ...
    'than the specified distance from the other object in final-display ' ...
    'degrees. All selected RF centers are on-screen.'];
OUT.area = areaResult;
OUT.summary = summary;
OUT.options = opt;
OUT.eligiblePairs = eligiblePairs;
OUT.pairCounts = pairCounts;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.displayBounds = [-512 512; -384 384];
OUT.normalization = ['Subtract pooled spontaneous mean, divide by its ' ...
    'sample SD, then divide by the site''s four-window RF maximum for ' ...
    'V1/V4 or pair-based maximum for IT.'];
OUT.rfProvenanceNote = RF.rfProvenanceNote;
OUT.sourceResponseFile = responseFile;
OUT.sourceVisibilityFile = visibilityFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceSessionFile = sessionFile;
OUT.sourceCalibrationFile = calibrationFile;

if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
stem = sprintf('comp_nat_visual_response_maps_monkey_crocodile_%g_%gms', ...
    opt.WindowMs(1), opt.WindowMs(2));
OUT.pngFile = fullfile(figuresDir, [stem '.png']);
OUT.pdfFile = fullfile(figuresDir, [stem '.pdf']);
OUT.figFile = fullfile(figuresDir, [stem '.fig']);
OUT.resultFile = fullfile(metadataDir, [stem '.mat']);
print(h, OUT.pngFile, '-dpng', '-r220');
print(h, OUT.pdfFile, '-dpdf', '-bestfit');
savefig(h, OUT.figFile);
save(OUT.resultFile, 'OUT', '-v7.3');
fprintf('CompNat visual-response maps:\n');
disp(summary);
fprintf('Saved %s\n', OUT.pngFile);
close(h);
end


function samples = collectSamples(S, objects, R, RF, siteTable, ...
        sites, pairs, windowIndex, focalObject, minimumOtherDistancePx, scale)
nMaximum = numel(sites) * numel(pairs);
site = nan(nMaximum,1);
pairIndex = nan(nMaximum,1);
x = nan(nMaximum,1);
y = nan(nMaximum,1);
responseZ = nan(nMaximum,1);
normalizedResponse = nan(nMaximum,1);
isObject = false(nMaximum,1);
isBackground = false(nMaximum,1);
next = 0;
muSpont = double(siteTable.muSpont(sites));
sdSpont = double(siteTable.sdSpont(sites));
responseScale = double(scale(sites));

for pair = pairs(:).'
    stimuli = [2*pair-1, 2*pair];
    row = S.ALLMAT(stimuli(1),:);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d', stimuli(1)));
    [transforms, info] = recover_comp4_object_transforms( ...
        objects, row, coordinates);
    assert(info.secondaryReflected == RF.secondaryReflection(pair), ...
        'Pair %d stimulus reconstruction disagrees.', pair);
    focalClass = 3 - focalObject;
    otherClass = focalObject;
    otherOn = RF.onCrocodile(sites,pair);
    focalOn = RF.onMonkey(sites,pair);
    if focalClass == 1
        otherOn = RF.onMonkey(sites,pair);
        focalOn = RF.onCrocodile(sites,pair);
    end
    objectOnly = focalOn & ~otherOn;
    trueBackground = ~focalOn & ~otherOn;
    displayXY = [RF.xRF(sites), RF.yRF(sites)];
    otherPolygon = apply_comp4_similarity( ...
        double([objects{otherClass}.X(:), ...
        objects{otherClass}.Y(:)]), transforms{otherClass});
    distancePx = distanceToPolygon(displayXY(trueBackground,:), ...
        otherPolygon);
    backgroundRows = find(trueBackground);
    strictBackground = false(numel(sites),1);
    strictBackground(backgroundRows(distancePx > minimumOtherDistancePx)) ...
        = true;
    transform = transforms{focalClass};
    xy = ((displayXY - transform.targetOrigin) / ...
        transform.scale) / transform.rotation + transform.sourceOrigin;
    inside = inpolygon(xy(:,1), xy(:,2), ...
        double(objects{focalClass}.X(:)), ...
        double(objects{focalClass}.Y(:)));
    assert(isequal(inside, focalOn), ...
        'Pair %d canonical object membership disagrees.', pair);

    response = mean(double(R.meanAct(sites,stimuli,windowIndex)), ...
        2, 'omitnan');
    response = reshape(response, [], 1);
    z = (response - muSpont) ./ sdSpont;
    normalized = z ./ responseScale;
    keep = (objectOnly | strictBackground) & ...
        isfinite(z) & isfinite(normalized);
    ids = find(keep);
    rows = next + (1:numel(ids));
    site(rows) = sites(ids);
    pairIndex(rows) = pair;
    x(rows) = xy(ids,1);
    y(rows) = xy(ids,2);
    responseZ(rows) = z(ids);
    normalizedResponse(rows) = normalized(ids);
    isObject(rows) = objectOnly(ids);
    isBackground(rows) = strictBackground(ids);
    next = next + numel(ids);
end
rows = (1:next).';
samples = table(site(rows), pairIndex(rows), x(rows), y(rows), ...
    responseZ(rows), normalizedResponse(rows), ...
    isObject(rows), isBackground(rows), ...
    'VariableNames', {'site','pair','x','y','responseZ', ...
    'normalizedResponse','isObject','isBackground'});
assert(all(xor(samples.isObject,samples.isBackground)), ...
    'Object and background classifications overlap.');
assert(size(unique(samples{:, {'site','pair'}}, 'rows'),1) == ...
    height(samples), 'Duplicate site-pair samples.');
end


function distance = distanceToPolygon(points, polygon)
polygon = [double(polygon); double(polygon(1,:))];
distanceSquared = inf(size(points,1),1);
for segment = 1:size(polygon,1)-1
    a = polygon(segment,:);
    vector = polygon(segment+1,:) - a;
    denominator = sum(vector.^2);
    if denominator == 0
        continue;
    end
    fraction = ((points-a) * vector.') / denominator;
    fraction = max(0,min(1,fraction));
    closest = a + fraction .* vector;
    distanceSquared = min(distanceSquared, ...
        sum((points-closest).^2,2));
end
distance = sqrt(distanceSquared);
end


function map = smoothSamples(samples, object, opt)
assert(~isempty(samples), 'No response samples to map.');
xMinimum = floor(min([double(object.X(:)); samples.x]) - ...
    opt.FramePadding);
xMaximum = ceil(max([double(object.X(:)); samples.x]) + ...
    opt.FramePadding);
yMinimum = floor(min([double(object.Y(:)); samples.y]) - ...
    opt.FramePadding);
yMaximum = ceil(max([double(object.Y(:)); samples.y]) + ...
    opt.FramePadding);
width = xMaximum-xMinimum+1;
height = yMaximum-yMinimum+1;
xi = round(samples.x)-xMinimum+1;
yi = round(samples.y)-yMinimum+1;
valid = isfinite(xi) & isfinite(yi) & ...
    isfinite(samples.normalizedResponse) & ...
    xi>=1 & xi<=width & yi>=1 & yi<=height;
assert(all(valid), 'An included RF sample fell outside the map frame.');
linear = sub2ind([height width],yi,xi);
sumMap = reshape(accumarray(linear,samples.normalizedResponse, ...
    [height*width 1],@sum,0),[height width]);
countMap = reshape(accumarray(linear,1,[height*width 1],@sum,0), ...
    [height width]);
radius = max(1,ceil(3*opt.SmoothSigma));
coordinate = -radius:radius;
kernel = exp(-0.5*(coordinate/opt.SmoothSigma).^2);
kernel = kernel/sum(kernel);
sumBlur = conv2(conv2(sumMap,kernel,'same'),kernel','same');
weight = conv2(conv2(countMap,kernel,'same'),kernel','same');
field = sumBlur ./ max(weight,eps);
field = min(max(field,opt.ClipRange(1)),opt.ClipRange(2));
minimumWeight = opt.SupportFraction*max(weight(:));
support = weight >= minimumWeight;
field(~support) = NaN;
supportAlpha = (weight-minimumWeight)/max(4*minimumWeight,eps);
supportAlpha = min(max(supportAlpha,0),1);
coverageAlpha = 0.55*supportAlpha;
coverageAlpha(~support) = 0;
magnitude = abs(field);
alphaThreshold = 0.05;
valueAlpha = (magnitude-alphaThreshold) / ...
    max(max(abs(opt.ClipRange))-alphaThreshold,eps);
valueAlpha = min(max(valueAlpha,0),1);
valueAlpha = 0.08+(0.95-0.08).*valueAlpha;
valueAlpha(magnitude<=alphaThreshold | ~isfinite(field)) = 0;
activityAlpha = min(3*valueAlpha.*supportAlpha,1);
map = struct('field',field,'weight',weight,'support',support, ...
    'coverageAlpha',coverageAlpha,'activityAlpha',activityAlpha, ...
    'xLimits',[xMinimum xMaximum], ...
    'yLimits',[yMinimum yMaximum], ...
    'nObjectSamplesInFrame',nnz(valid & samples.isObject), ...
    'nBackgroundSamplesInFrame',nnz(valid & samples.isBackground));
end


function plotResponseMap(ax, map, object, opt, responseMap)
gray = repmat(reshape([0.55 0.55 0.55],1,1,3), ...
    [size(map.field,1),size(map.field,2),1]);
coverageImage = image(ax,map.xLimits,map.yLimits,gray);
set(coverageImage,'AlphaData',map.coverageAlpha);
hold(ax,'on');
responseImage = imagesc(ax,map.xLimits,map.yLimits,map.field);
set(responseImage,'AlphaData',map.activityAlpha);
plot(ax,object.X,object.Y,'-','Color',[0.08 0.08 0.08], ...
    'LineWidth',1.8);
for cue = 1:size(object.cues,1)
    plot(ax,object.cues(cue,1),object.cues(cue,2),'p', ...
        'MarkerSize',9,'MarkerFaceColor','w', ...
        'MarkerEdgeColor','k','LineWidth',1);
end
set(ax,'YDir','normal');
axis(ax,'image');
xlim(ax,map.xLimits);
ylim(ax,map.yLimits);
axis(ax,'off');
colormap(ax,responseMap);
caxis(ax,opt.ClipRange);
cb = colorbar(ax);
cb.Ticks = opt.ClipRange(1):1:opt.ClipRange(2);
cb.Label.String = 'Normalized response';
end


function map = responseColormap(nColors,clipRange)
zero = (0-clipRange(1))/diff(clipRange);
red = (0.8-clipRange(1))/diff(clipRange);
positions = [0 zero red 1];
colors = [0.00 0.68 0.95; 1 1 1; ...
    0.95 0.03 0.03; 1.00 0.93 0.10];
map = interp1(positions,colors,linspace(0,1,nColors),'linear');
map = min(max(map,0),1);
end


function value = capitalize(value)
value(1) = upper(value(1));
end
