function OUT = Compare_attention_proximity_measures_IT(varargin)
%COMPARE_ATTENTION_PROXIMITY_MEASURES_IT Compare two IT RF-distance measures.
%
% The existing attention decoder uses the signed difference between the RF
% center's distances to the distractor and target capsule midpoints. This
% analysis compares it with the corresponding signed difference to the
% nearest point on each complete capsule mask. Positive values always mean
% that the RF is nearer the target than the distractor.

p = inputParser;
p.addParameter('ResponseWindow', [300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && x(1) < x(2));
p.addParameter('ResponseSNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('ResponseTopKQuartets', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('NumFolds', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('RandomSeed', 140926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinQuartets', 80, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 8 && x == floor(x));
p.addParameter('VarianceFloorFraction', 1e-3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
geometryFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
responseFile = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);

G = load(geometryFile, 'Tall_IT', 'ALLCOORDS', 'RTAB384', 'RFrange');
S = load(responseFile, 'R');
validateInputs(G, S.R, opt.ResponseWindow);

globalSites = double(G.RFrange(:));
nAllSites = numel(globalSites);
nQuartets = 96;
snr = compute_snr_per_color_region(S.R, G.Tall_IT, globalSites);
baseline = double(snr.muSpont(:));
noiseSD = double(snr.sdSpont(:));
validNoise = isfinite(baseline) & isfinite(noiseSD) & noiseSD > 0;
[visualResponseScore, visuallyResponsive] = computeVisualResponseSelection( ...
    S.R, globalSites, baseline, noiseSD, opt.ResponseTopKQuartets, ...
    opt.ResponseSNRThreshold, nQuartets);

xPx = double(G.Tall_IT(1).T.x_px(:));
yPx = double(G.Tall_IT(1).T.y_px(:));
hasRFcenter = isfinite(xPx) & isfinite(yPx) & ...
    xPx >= 1 & xPx <= 1024 & yPx >= 1 & yPx <= 768;
eligible = validNoise & visuallyResponsive & hasRFcenter;
assert(any(eligible), 'No IT sites passed the response and RF-center criteria.');

[response, responseVariance] = buildAttentionResponses( ...
    S.R, globalSites, baseline, noiseSD, opt.ResponseWindow, nQuartets);
[midpoint, nearestCurve, direction, geometryQC] = buildGeometry( ...
    G.ALLCOORDS, G.RTAB384, xPx, yPx, nQuartets);

siteLocal = find(eligible);
siteGlobal = globalSites(eligible);
nSites = numel(siteLocal);
foldIndex = makeFoldIndex(nQuartets, opt);
modelNames = {'Midpoint','NearestCurve','Midpoint+NearestCurve','Direction', ...
    'Direction+Midpoint','Direction+NearestCurve', ...
    'Direction+Midpoint+NearestCurve'};
nModels = numel(modelNames);
cvByRepeat = nan(nSites, nModels, opt.NumRepeats);
predictorCorrelation = nan(nSites, 1);
nValidQuartets = zeros(nSites, 1);

fprintf('\nComparing IT attention proximity on %d sites with valid RF centers.\n', ...
    nSites);
for row = 1:nSites
    site = siteLocal(row);
    models = {midpoint(site, :)', nearestCurve(site, :)', ...
        [midpoint(site, :)', nearestCurve(site, :)'], direction, ...
        [direction, midpoint(site, :)'], ...
        [direction, nearestCurve(site, :)'], ...
        [direction, midpoint(site, :)', nearestCurve(site, :)']};
    [cv, valid] = crossValidatedModels(response(site, :)', ...
        responseVariance(site, :)', models, foldIndex, opt);
    cvByRepeat(row, :, :) = reshape(cv, [1 nModels opt.NumRepeats]);
    predictorCorrelation(row) = corr(midpoint(site, valid)', ...
        nearestCurve(site, valid)');
    nValidQuartets(row) = nnz(valid);
end

cvMean = mean(cvByRepeat, 3, 'omitnan');
idx = modelIndex(modelNames);
OUT = struct();
OUT.description = ['Repeated cross-validated comparison of RF proximity ' ...
    'to capsule midpoints and nearest capsule points for IT attention tuning.'];
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = opt.ResponseWindow;
OUT.midpointDefinition = ['d(RF,distractor midpoint) - ' ...
    'd(RF,target midpoint)'];
OUT.nearestCurveDefinition = ['d(RF,nearest point on distractor capsule) - ' ...
    'd(RF,nearest point on target capsule)'];
OUT.signConvention = 'Positive means target is nearer than distractor.';
OUT.quartetDefinition = ['Odd stimuli are attention class A and even stimuli ' ...
    'class B; each class is averaged equally across its two colors.'];
OUT.responseDefinition = ['Color-balanced attention-class-A-minus-B response ' ...
    'in spontaneous-SD units.'];
OUT.cvDefinition = ['Weighted repeated K-fold prediction across quartets; ' ...
    'predictor scaling is estimated from training quartets only.'];
OUT.options = opt;
OUT.sourceFiles = struct('geometry', geometryFile, 'response', responseFile);
OUT.siteIndexLocal = siteLocal;
OUT.siteIndexGlobal = siteGlobal;
OUT.visualResponseScore = visualResponseScore(eligible);
OUT.modelNames = modelNames;
OUT.foldIndex = foldIndex;
OUT.cvRSquaredByModelRepeat = cvByRepeat;
OUT.cvRSquaredByModel = cvMean;
OUT.midpointPredictor = midpoint(eligible, :);
OUT.nearestCurvePredictor = nearestCurve(eligible, :);
OUT.attentionDirection = direction;
OUT.attentionResponse = response(eligible, :);
OUT.attentionResponseVariance = responseVariance(eligible, :);
OUT.predictorCorrelation = predictorCorrelation;
OUT.nValidQuartets = nValidQuartets;
OUT.nearestMinusMidpointCVRSquared = ...
    cvMean(:, idx.nearest) - cvMean(:, idx.midpoint);
OUT.incrementMidpointBeyondDirection = ...
    cvMean(:, idx.directionMidpoint) - cvMean(:, idx.direction);
OUT.incrementNearestBeyondDirection = ...
    cvMean(:, idx.directionNearest) - cvMean(:, idx.direction);
OUT.uniqueMidpointBeyondDirectionNearest = ...
    cvMean(:, idx.full) - cvMean(:, idx.directionNearest);
OUT.uniqueNearestBeyondDirectionMidpoint = ...
    cvMean(:, idx.full) - cvMean(:, idx.directionMidpoint);
OUT.geometryQC = geometryQC;
OUT.siteSelection = struct('nAllITSites', nAllSites, ...
    'nValidNoise', nnz(validNoise), ...
    'nVisuallyResponsive', nnz(visuallyResponsive & validNoise), ...
    'nWithRFcenter', nnz(hasRFcenter), 'nIncluded', nSites);
OUT.summary = buildSummary(OUT, idx);
OUT.siteTable = buildSiteTable(OUT, idx);

windowTag = sprintf('%gto%gms', opt.ResponseWindow(1), opt.ResponseWindow(2));
stem = ['Attention_proximity_midpoint_vs_nearest_curve_IT_' windowTag '_N'];
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.siteFile = fullfile(cfg.resultsDir, [stem '_sites.csv']);

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, idx);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(OUT.summary, OUT.summaryFile);
    writetable(OUT.siteTable, OUT.siteFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r190');
    end
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s\n', OUT.summaryFile);
    fprintf('Saved %s\n', OUT.siteFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end
printSummary(OUT, idx);
end

function validateInputs(G, R, responseWindow)
assert(numel(G.Tall_IT) == 384 && size(G.RTAB384, 1) == 384, ...
    'Expected geometry for 384 stimuli.');
assert(all(size(R.meanAct) == size(R.meanSqAct)), ...
    'R.meanAct and R.meanSqAct dimensions differ.');
assert(size(R.meanAct, 2) == 384, 'Expected 384 stimulus responses.');
assert(any(all(abs(double(R.timeWindows) - responseWindow) < 1e-9, 2)), ...
    'Requested response window is absent from R.timeWindows.');
end

function [response, variance] = buildAttentionResponses( ...
        R, globalSites, baseline, noiseSD, responseWindow, nQuartets)
window = find(all(abs(double(R.timeWindows) - responseWindow) < 1e-9, 2), 1);
nSites = numel(globalSites);
response = nan(nSites, nQuartets);
variance = nan(nSites, nQuartets);
nTrials = double(R.nTrials);
for site = 1:nSites
    globalSite = globalSites(site);
    if isvector(nTrials)
        nTrialSite = double(nTrials(:));
    else
        nTrialSite = double(nTrials(globalSite, :))';
    end
    mu = squeeze(double(R.meanAct(globalSite, :, window)))';
    meanSq = squeeze(double(R.meanSqAct(globalSite, :, window)))';
    varMean = nan(size(mu));
    valid = nTrialSite > 1 & isfinite(mu) & isfinite(meanSq);
    varMean(valid) = max(0, meanSq(valid) - mu(valid).^2) ./ ...
        (nTrialSite(valid) - 1);
    mu = (mu - baseline(site)) / noiseSD(site);
    varMean = varMean / noiseSD(site)^2;
    for q = 1:nQuartets
        members = quartetMembers(q);
        pairA = members([1 3]);
        pairB = members([2 4]);
        response(site, q) = 0.5 * sum(mu(pairA)) - 0.5 * sum(mu(pairB));
        variance(site, q) = 0.25 * sum(varMean(pairA)) + ...
            0.25 * sum(varMean(pairB));
    end
end
end

function [midpoint, nearest, direction, QC] = buildGeometry( ...
        ALLCOORDS, RTAB384, xPx, yPx, nQuartets)
nSites = numel(xPx);
nStimuli = size(RTAB384, 1);
midpointByStimulus = nan(nSites, nStimuli);
nearestByStimulus = nan(nSites, nStimuli);
directionByStimulus = nan(nStimuli, 1);
xSample = round(xPx);
ySample = round(yPx);
inBounds = isfinite(xSample) & isfinite(ySample) & ...
    xSample >= 1 & xSample <= 1024 & ySample >= 1 & ySample <= 768;
sampleIndex = nan(nSites, 1);
sampleIndex(inBounds) = sub2ind([768 1024], ...
    ySample(inBounds), xSample(inBounds));

fprintf('Computing midpoint and nearest-capsule geometry for %d stimuli.\n', ...
    nStimuli);
for stim = 1:nStimuli
    field = sprintf('stim_%d', stim);
    cue = double(ALLCOORDS.(field).s(:))';
    targetEnd = double(ALLCOORDS.(field).t_fig(:))';
    distractorEnd = double(ALLCOORDS.(field).t_back(:))';
    targetCenter = 0.5 * (cue + targetEnd);
    distractorCenter = 0.5 * (cue + distractorEnd);
    targetCenterPx = [targetCenter(1) + 512, 384 - targetCenter(2)];
    distractorCenterPx = [distractorCenter(1) + 512, 384 - distractorCenter(2)];
    dTarget = hypot(xPx - targetCenterPx(1), yPx - targetCenterPx(2));
    dDistractor = hypot(xPx - distractorCenterPx(1), ...
        yPx - distractorCenterPx(2));
    midpointByStimulus(:, stim) = dDistractor - dTarget;

    [~, masks] = render_stim_with_masks2( ...
        ALLCOORDS, RTAB384, stim, 'DrawDots', false);
    targetMap = bwdist(masks.figArm);
    distractorMap = bwdist(masks.backArm);
    targetDistance = nan(nSites, 1);
    distractorDistance = nan(nSites, 1);
    targetDistance(inBounds) = targetMap(sampleIndex(inBounds));
    distractorDistance(inBounds) = distractorMap(sampleIndex(inBounds));
    nearestByStimulus(:, stim) = distractorDistance - targetDistance;

    directionByStimulus(stim) = mod(atan2d( ...
        targetEnd(2) - distractorEnd(2), ...
        targetEnd(1) - distractorEnd(1)), 360);
end

midpoint = nan(nSites, nQuartets);
nearest = nan(nSites, nQuartets);
theta = nan(nQuartets, 1);
maxWithinClassError = 0;
maxOppositeError = 0;
for q = 1:nQuartets
    members = quartetMembers(q);
    pairA = members([1 3]);
    pairB = members([2 4]);
    thetaA = directionByStimulus(pairA);
    thetaB = directionByStimulus(pairB);
    withinError = max(abs(angleDifference(thetaA, thetaA(1))));
    oppositeError = max(abs(abs(angleDifference(thetaB, thetaA(1))) - 180));
    maxWithinClassError = max(maxWithinClassError, withinError);
    maxOppositeError = max(maxOppositeError, oppositeError);
    assert(withinError < 1e-6 && oppositeError < 1e-6, ...
        'Attention geometry is inconsistent in quartet %d.', q);
    theta(q) = thetaA(1);
    midpoint(:, q) = 0.5 * (mean(midpointByStimulus(:, pairA), 2) - ...
        mean(midpointByStimulus(:, pairB), 2));
    nearest(:, q) = 0.5 * (mean(nearestByStimulus(:, pairA), 2) - ...
        mean(nearestByStimulus(:, pairB), 2));
end
direction = [cosd(theta), sind(theta)];
QC = struct('maxWithinClassDirectionErrorDeg', maxWithinClassError, ...
    'maxOppositeDirectionErrorDeg', maxOppositeError, ...
    'nRFcentersInBounds', nnz(inBounds), ...
    'capsuleMaskDefinition', ['Complete figArm/target and backArm/distractor ' ...
    'capsules, including their geometric overlap.']);
end

function foldIndex = makeFoldIndex(nQuartets, opt)
oldState = rng;
cleanup = onCleanup(@() rng(oldState)); %#ok<NASGU>
rng(opt.RandomSeed, 'twister');
foldIndex = zeros(nQuartets, opt.NumRepeats);
for repeat = 1:opt.NumRepeats
    permutation = randperm(nQuartets);
    labels = mod((0:nQuartets-1)', opt.NumFolds) + 1;
    foldIndex(permutation, repeat) = labels;
end
end

function [cvByModel, valid] = crossValidatedModels( ...
        response, variance, models, foldIndex, opt)
response = double(response(:));
variance = double(variance(:));
allPredictors = [];
for model = 1:numel(models)
    allPredictors = [allPredictors, double(models{model})]; %#ok<AGROW>
end
valid = isfinite(response) & isfinite(variance) & variance >= 0 & ...
    all(isfinite(allPredictors), 2);
assert(nnz(valid) >= opt.MinQuartets, 'Only %d complete quartets.', nnz(valid));
positiveVariance = variance(valid & variance > 0);
if isempty(positiveVariance)
    varianceFloor = 1e-6;
else
    varianceFloor = max(median(positiveVariance) * ...
        opt.VarianceFloorFraction, 1e-6);
end
weight = 1 ./ max(variance, varianceFloor);
nModels = numel(models);
nRepeats = size(foldIndex, 2);
cvByModel = nan(nModels, nRepeats);
for repeat = 1:nRepeats
    sseNull = 0;
    sse = zeros(nModels, 1);
    for fold = 1:opt.NumFolds
        test = valid & foldIndex(:, repeat) == fold;
        train = valid & foldIndex(:, repeat) ~= fold;
        nullMean = sum(weight(train) .* response(train)) / sum(weight(train));
        sseNull = sseNull + sum(weight(test) .* ...
            (response(test) - nullMean).^2);
        for model = 1:nModels
            [xTrain, xTest] = weightedStandardize( ...
                double(models{model}(train, :)), ...
                double(models{model}(test, :)), weight(train));
            designTrain = [ones(nnz(train), 1), xTrain];
            designTest = [ones(nnz(test), 1), xTest];
            sqrtWeight = sqrt(weight(train));
            coefficient = pinv(designTrain .* sqrtWeight) * ...
                (response(train) .* sqrtWeight);
            residual = response(test) - designTest * coefficient;
            sse(model) = sse(model) + sum(weight(test) .* residual.^2);
        end
    end
    assert(isfinite(sseNull) && sseNull > 0, ...
        'Cross-validation null error is invalid.');
    cvByModel(:, repeat) = 1 - sse / sseNull;
end
end

function [trainZ, testZ] = weightedStandardize(trainX, testX, weight)
mu = sum(trainX .* weight, 1) ./ sum(weight);
centered = trainX - mu;
scale = sqrt(sum(centered.^2 .* weight, 1) ./ sum(weight));
keep = isfinite(scale) & scale > 1e-10;
assert(any(keep), 'Training predictors have no variance.');
trainZ = centered(:, keep) ./ scale(keep);
testZ = (testX(:, keep) - mu(keep)) ./ scale(keep);
end

function idx = modelIndex(modelNames)
idx.midpoint = find(strcmp(modelNames, 'Midpoint'));
idx.nearest = find(strcmp(modelNames, 'NearestCurve'));
idx.both = find(strcmp(modelNames, 'Midpoint+NearestCurve'));
idx.direction = find(strcmp(modelNames, 'Direction'));
idx.directionMidpoint = find(strcmp(modelNames, 'Direction+Midpoint'));
idx.directionNearest = find(strcmp(modelNames, 'Direction+NearestCurve'));
idx.full = find(strcmp(modelNames, 'Direction+Midpoint+NearestCurve'));
end

function T = buildSummary(OUT, idx)
cv = OUT.cvRSquaredByModel;
measure = ["Capsule midpoint"; "Nearest capsule point"];
medianStandaloneR2Pct = 100 * [median(cv(:, idx.midpoint), 'omitnan'); ...
    median(cv(:, idx.nearest), 'omitnan')];
meanStandaloneR2Pct = 100 * [mean(cv(:, idx.midpoint), 'omitnan'); ...
    mean(cv(:, idx.nearest), 'omitnan')];
positiveStandaloneSites = [nnz(cv(:, idx.midpoint) > 0); ...
    nnz(cv(:, idx.nearest) > 0)];
medianPositiveStandaloneR2Pct = 100 * [ ...
    median(cv(cv(:, idx.midpoint) > 0, idx.midpoint), 'omitnan'); ...
    median(cv(cv(:, idx.nearest) > 0, idx.nearest), 'omitnan')];
medianIncrementBeyondDirectionPct = 100 * [ ...
    median(OUT.incrementMidpointBeyondDirection, 'omitnan'); ...
    median(OUT.incrementNearestBeyondDirection, 'omitnan')];
positiveIncrementSites = [nnz(OUT.incrementMidpointBeyondDirection > 0); ...
    nnz(OUT.incrementNearestBeyondDirection > 0)];
medianUniqueInFullPct = 100 * [ ...
    median(OUT.uniqueMidpointBeyondDirectionNearest, 'omitnan'); ...
    median(OUT.uniqueNearestBeyondDirectionMidpoint, 'omitnan')];
T = table(measure, medianStandaloneR2Pct, meanStandaloneR2Pct, ...
    positiveStandaloneSites, medianPositiveStandaloneR2Pct, ...
    medianIncrementBeyondDirectionPct, positiveIncrementSites, ...
    medianUniqueInFullPct);
end

function T = buildSiteTable(OUT, idx)
cv = OUT.cvRSquaredByModel;
T = table(OUT.siteIndexLocal, OUT.siteIndexGlobal, ...
    100 * cv(:, idx.midpoint), 100 * cv(:, idx.nearest), ...
    100 * cv(:, idx.both), 100 * cv(:, idx.direction), ...
    100 * OUT.incrementMidpointBeyondDirection, ...
    100 * OUT.incrementNearestBeyondDirection, ...
    100 * OUT.uniqueMidpointBeyondDirectionNearest, ...
    100 * OUT.uniqueNearestBeyondDirectionMidpoint, ...
    OUT.predictorCorrelation, OUT.nValidQuartets, ...
    'VariableNames', {'SiteLocal','SiteGlobal','MidpointR2Pct', ...
    'NearestCurveR2Pct','BothR2Pct','DirectionR2Pct', ...
    'MidpointIncrementPct','NearestCurveIncrementPct', ...
    'MidpointUniquePct','NearestCurveUniquePct', ...
    'PredictorCorrelation','NQuartets'});
end

function fig = makeFigure(OUT, idx)
cv = 100 * OUT.cvRSquaredByModel;
midpoint = cv(:, idx.midpoint);
nearest = cv(:, idx.nearest);
fig = figure('Color', 'w', 'Position', [70 70 1500 900]);

subplot(2, 2, 1);
scatter(midpoint, nearest, 30, [0.20 0.52 0.65], 'filled', ...
    'MarkerFaceAlpha', 0.55, 'MarkerEdgeAlpha', 0.2);
hold on;
limits = sharedLimits(midpoint, nearest);
plot(limits, limits, ':', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.4);
xline(0, ':', 'Color', [0.65 0.65 0.65]);
yline(0, ':', 'Color', [0.65 0.65 0.65]);
xlim(limits); ylim(limits); axis square;
xlabel('Midpoint distance CV R^2 (%)');
ylabel('Nearest-capsule distance CV R^2 (%)');
title(sprintf('Nearest better in %d/%d sites', ...
    nnz(nearest > midpoint), numel(midpoint)));
formatAxes(gca);

subplot(2, 2, 2);
plotPairedDistributions([midpoint nearest cv(:, idx.both)], ...
    {'Midpoint','Nearest','Both'}, ...
    [0.78 0.39 0.14; 0.18 0.55 0.58; 0.42 0.34 0.65]);
ylabel('Cross-validated R^2 (%)');
title('Standalone proximity models');
formatAxes(gca);

subplot(2, 2, 3);
increments = 100 * [OUT.incrementMidpointBeyondDirection, ...
    OUT.incrementNearestBeyondDirection];
plotPairedDistributions(increments, {'Midpoint','Nearest'}, ...
    [0.78 0.39 0.14; 0.18 0.55 0.58]);
yline(0, ':', 'Color', [0.5 0.5 0.5]);
ylabel('Incremental CV R^2 (%)');
title('Added beyond attention direction');
formatAxes(gca);

subplot(2, 2, 4);
histogram(OUT.predictorCorrelation, 18, ...
    'FaceColor', [0.38 0.45 0.58], 'EdgeColor', 'none');
xline(median(OUT.predictorCorrelation, 'omitnan'), '-', ...
    'Color', [0.80 0.15 0.12], 'LineWidth', 2);
xlabel('Within-site correlation: midpoint versus nearest');
ylabel('Sites'); xlim([-1 1]);
title(sprintf('Median predictor r = %.3f', ...
    median(OUT.predictorCorrelation, 'omitnan')));
formatAxes(gca);

sgtitle(sprintf(['IT attention proximity, %g-%g ms | %dx%d-fold CV | ' ...
    'N=%d sites'], OUT.responseWindow(1), OUT.responseWindow(2), ...
    OUT.options.NumRepeats, OUT.options.NumFolds, ...
    numel(OUT.siteIndexLocal)), 'FontWeight', 'bold');
end

function plotPairedDistributions(values, labels, colors)
nSites = size(values, 1);
nGroups = size(values, 2);
for site = 1:nSites
    plot(1:nGroups, values(site, :), '-', ...
        'Color', [0.80 0.80 0.80], 'LineWidth', 0.4);
    hold on;
end
for group = 1:nGroups
    jitter = linspace(-0.08, 0.08, nSites)';
    scatter(group + jitter, values(:, group), 14, colors(group, :), ...
        'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.1);
    medianValue = median(values(:, group), 'omitnan');
    plot(group + [-0.22 0.22], [medianValue medianValue], '-', ...
        'Color', colors(group, :), 'LineWidth', 3);
end
xlim([0.5 nGroups + 0.5]);
set(gca, 'XTick', 1:nGroups, 'XTickLabel', labels);
end

function limits = sharedLimits(x, y)
values = [x(:); y(:)];
values = values(isfinite(values));
limits = [min(values), max(values)];
padding = max(0.5, 0.05 * diff(limits));
limits = limits + [-padding padding];
end

function printSummary(OUT, idx)
cv = OUT.cvRSquaredByModel;
fprintf('\nIT attention-proximity comparison, %g-%g ms\n', ...
    OUT.responseWindow(1), OUT.responseWindow(2));
fprintf('  Sites: %d; quartets per site: %d-%d.\n', ...
    numel(OUT.siteIndexLocal), min(OUT.nValidQuartets), ...
    max(OUT.nValidQuartets));
fprintf(['  Midpoint: median CV R2 %.2f%%, mean %.2f%%, ' ...
    '%d/%d sites positive.\n'], ...
    100 * median(cv(:, idx.midpoint), 'omitnan'), ...
    100 * mean(cv(:, idx.midpoint), 'omitnan'), ...
    nnz(cv(:, idx.midpoint) > 0), size(cv, 1));
fprintf(['  Nearest capsule: median CV R2 %.2f%%, mean %.2f%%, ' ...
    '%d/%d sites positive.\n'], ...
    100 * median(cv(:, idx.nearest), 'omitnan'), ...
    100 * mean(cv(:, idx.nearest), 'omitnan'), ...
    nnz(cv(:, idx.nearest) > 0), size(cv, 1));
fprintf(['  Among positive sites: midpoint median %.2f%%; ' ...
    'nearest median %.2f%%.\n'], ...
    100 * median(cv(cv(:, idx.midpoint) > 0, idx.midpoint), 'omitnan'), ...
    100 * median(cv(cv(:, idx.nearest) > 0, idx.nearest), 'omitnan'));
fprintf('  Nearest minus midpoint: median %.2f points; better in %d/%d sites.\n', ...
    100 * median(OUT.nearestMinusMidpointCVRSquared, 'omitnan'), ...
    nnz(OUT.nearestMinusMidpointCVRSquared > 0), size(cv, 1));
fprintf(['  Added beyond direction: midpoint median %.2f%%; ' ...
    'nearest median %.2f%%.\n'], ...
    100 * median(OUT.incrementMidpointBeyondDirection, 'omitnan'), ...
    100 * median(OUT.incrementNearestBeyondDirection, 'omitnan'));
fprintf('  Median predictor correlation: r = %.3f.\n', ...
    median(OUT.predictorCorrelation, 'omitnan'));
end

function [score, responsive] = computeVisualResponseSelection( ...
        R, globalSites, baseline, noiseSD, topK, threshold, nQuartets)
nSites = numel(globalSites);
quartetEarly = nan(nSites, nQuartets);
quartetLate = nan(nSites, nQuartets);
nTrials = double(R.nTrials);
for site = 1:nSites
    globalSite = globalSites(site);
    if isvector(nTrials)
        nTrialSite = double(nTrials(:));
    else
        nTrialSite = double(nTrials(globalSite, :))';
    end
    early = squeeze(double(R.meanAct(globalSite, :, 2)))';
    late = squeeze(double(R.meanAct(globalSite, :, 3)))';
    for q = 1:nQuartets
        members = quartetMembers(q);
        quartetEarly(site, q) = weightedStimulusMean( ...
            early(members), nTrialSite(members));
        quartetLate(site, q) = weightedStimulusMean( ...
            late(members), nTrialSite(members));
    end
end
quartetEarly = (quartetEarly - baseline) ./ noiseSD;
quartetLate = (quartetLate - baseline) ./ noiseSD;
score = max([topKAbsoluteMean(quartetEarly, topK), ...
    topKAbsoluteMean(quartetLate, topK)], [], 2, 'omitnan');
responsive = isfinite(score) & score > threshold;
end

function mu = weightedStimulusMean(response, nTrials)
valid = isfinite(response) & isfinite(nTrials) & nTrials > 0;
if any(valid)
    mu = sum(response(valid) .* nTrials(valid)) / sum(nTrials(valid));
else
    mu = NaN;
end
end

function value = topKAbsoluteMean(responseByQuartet, topK)
nSites = size(responseByQuartet, 1);
value = nan(nSites, 1);
for site = 1:nSites
    x = abs(responseByQuartet(site, :));
    x = sort(x(isfinite(x)), 'descend');
    if ~isempty(x)
        value(site) = mean(x(1:min(topK, numel(x))));
    end
end
end

function members = quartetMembers(quartet)
block = floor((quartet - 1) / 2);
if mod(quartet, 2) == 1
    offsets = [1 2 5 6];
else
    offsets = [3 4 7 8];
end
members = 8 * block + offsets;
end

function difference = angleDifference(a, b)
difference = mod(double(a) - double(b) + 180, 360) - 180;
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 11, 'Layer', 'top');
end
