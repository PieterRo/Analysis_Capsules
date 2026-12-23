function OUT = Compare_V1_V4_IT_same_different_capsule_noise_N(varargin)
%COMPARE_V1_V4_IT_SAME_DIFFERENT_CAPSULE_NOISE_N Lower-area/IT coupling.
%
% Compares exact-stimulus 300-500 ms residual correlations when the RF
% centers of a V1/V4 site and a position-sensitive IT site lie on the same
% versus different capsules. IT position significance is the historical
% uncorrected target-versus-distractor test; rotation is not adjusted for.

p = inputParser;
p.addParameter('PositionAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('LowerAttentionSelection', 'significant', ...
    @(x) any(strcmpi(string(x), ["significant" "nonsignificant"])));
p.addParameter('ITPositionSelection', 'significant', ...
    @(x) any(strcmpi(string(x), ["significant" "nonsignificant"])));
p.addParameter('ITBaseSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "decoder"])));
p.addParameter('ITDistanceAdvantageDeg', 3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('MinTrialsPerCondition', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 5 && x == floor(x));
p.addParameter('NumDistanceBins', 6, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 3 && x == floor(x));
p.addParameter('NumBootstraps', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 170926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itBaseSelection = lower(string(opt.ITBaseSelection));

cfg = config();
if itBaseSelection == "functional"
    noiseFilename = 'Trial_noise_coupling_V1_V4_ITfunctional_N.mat';
else
    noiseFilename = 'Trial_noise_coupling_V1_V4_IT_N.mat';
end
noiseFile = fullfile(cfg.repoRoot, 'results', noiseFilename);
positionFile = fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_IT_N_3bin_timeIdx3.mat');
lowerAttentionFiles = {fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_3bin_timeIdx3.mat'), ...
    fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_V4_N_3bin_timeIdx3.mat')};
assert(isfile(noiseFile) && isfile(positionFile) && ...
    all(cellfun(@isfile, lowerAttentionFiles)), ...
    'A required residual or attention result is missing.');
noiseData = load(noiseFile, 'OUT');
positionData = load(positionFile, 'OUT');
lowerAttention = cellfun(@(file) load(file, 'OUT'), ...
    lowerAttentionFiles, 'UniformOutput', false);
N = noiseData.OUT;
P = positionData.OUT;
assert(isequal(double(N.windowSampled(2, :)), [300 499]), ...
    'Expected 300-499 ms residual samples.');

calibrationFile = fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat');
calibration = load(calibrationFile, 'pixperdeg');
pixelsPerDegree = double(calibration.pixperdeg);
assert(isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'Invalid pixels-per-degree calibration.');
distanceThresholdPx = opt.ITDistanceAdvantageDeg * pixelsPerDegree;

geometry = cell(1, 3);
geometry{1} = loadGeometry(cfg, 'Tall_V1_lines_N.mat', 'Tall_V1');
geometry{2} = loadGeometry(cfg, 'Tall_V4_lines_N.mat', 'Tall_V4');
itGeometryData = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'ALLCOORDS', 'RTAB384');
geometry{3} = itGeometryData.Tall_IT;
areaOffsets = [0 512 768];
roles = cell(1, 3);
centers = cell(1, 3);
for area = 1:3
    sites = double(N.areaSites{area}(:));
    localSites = sites - areaOffsets(area);
    roles{area} = capsuleRoles(geometry{area}, localSites);
    centers{area} = rfCenters(geometry{area}, localSites);
end
roles{3} = nearestCapsuleRoles(geometry{3}, itGeometryData.ALLCOORDS, ...
    itGeometryData.RTAB384, double(N.areaSites{3}(:)) - 768, ...
    distanceThresholdPx);

itSitesAll = double(N.areaSites{3}(:));
itLocalAll = itSitesAll - 768;
itHasRF = all(isfinite(centers{3}), 2) & ...
    logical(geometry{3}(1).T.inBounds(itLocalAll));
itPValue = double(P.pValueTD(itLocalAll));
itDprime = double(P.dprime(itLocalAll));
itSelection = lower(string(opt.ITPositionSelection));
if itSelection == "significant"
    selectIT = itHasRF & isfinite(itPValue) & ...
        itPValue < opt.PositionAlpha;
    itSelectionLabel = sprintf('position-significant (p<%.3f)', ...
        opt.PositionAlpha);
    itSelectionTag = sprintf('ITpositionP%g', opt.PositionAlpha);
else
    selectIT = itHasRF & isfinite(itPValue) & ...
        itPValue >= opt.PositionAlpha;
    itSelectionLabel = sprintf('position-nonsignificant (p>=%.3f)', ...
        opt.PositionAlpha);
    itSelectionTag = sprintf('ITpositionNonSigP%g', opt.PositionAlpha);
end
assert(any(selectIT), 'No IT sites satisfy the requested position selection.');
itSites = itSitesAll(selectIT);
itPositions = double(N.areaPosition{3}(:));
itPositions = itPositions(selectIT);
itRoles = roles{3}(selectIT, :);
itCenters = centers{3}(selectIT, :);
itPValue = itPValue(selectIT);
itDprime = itDprime(selectIT);

stimulus = double(N.stimulus(:));
residual = double(N.stimulusResidual(:, :, 2));
areaNames = {'V1', 'V4'};
resultCell = cell(2, 1);
fprintf(['Lower-area/IT same-different analysis: %d selected IT sites ' ...
    '(%s; no rotation correction).\n'], ...
    numel(itSites), itSelectionLabel);
lowerSelection = lower(string(opt.LowerAttentionSelection));
if lowerSelection == "significant"
    lowerSelectionTag = 'lowerAttentionSig';
else
    lowerSelectionTag = 'lowerAttentionNonSig';
end
for area = 1:2
    lowerSitesAll = double(N.areaSites{area}(:));
    lowerPositionsAll = double(N.areaPosition{area}(:));
    lowerLocalAll = lowerSitesAll - areaOffsets(area);
    attention = lowerAttention{area}.OUT;
    lowerPValueAll = double(attention.pValueTD(lowerLocalAll));
    lowerDprimeAll = double(attention.dprime(lowerLocalAll));
    if lowerSelection == "significant"
        selectLower = isfinite(lowerPValueAll) & ...
            lowerPValueAll < opt.PositionAlpha & ...
            isfinite(lowerDprimeAll) & lowerDprimeAll > 0;
    else
        selectLower = isfinite(lowerPValueAll) & ...
            lowerPValueAll >= opt.PositionAlpha & ...
            isfinite(lowerDprimeAll);
    end
    lowerSites = lowerSitesAll(selectLower);
    lowerPositions = lowerPositionsAll(selectLower);
    lowerRoles = roles{area}(selectLower, :);
    lowerCenters = centers{area}(selectLower, :);
    assert(any(selectLower), '%s has no sites satisfying the selection.', ...
        areaNames{area});
    fprintf('  %s-IT: %d x %d sites, %d trials.\n', areaNames{area}, ...
        numel(lowerSites), numel(itSites), numel(stimulus));
    areaResult = analyzePair(areaNames{area}, lowerSites, itSites, ...
        residual(lowerPositions, :), residual(itPositions, :), stimulus, ...
        lowerRoles, itRoles, lowerCenters, itCenters, ...
        pixelsPerDegree, opt, opt.RandomSeed + area);
    areaResult.lowerPValue = lowerPValueAll(selectLower);
    areaResult.lowerDprime = lowerDprimeAll(selectLower);
    resultCell{area} = areaResult;
end
result = vertcat(resultCell{:});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.sampledWindow = [300 499];
OUT.sourceFile = noiseFile;
OUT.positionFile = positionFile;
OUT.positionAlpha = opt.PositionAlpha;
OUT.lowerAttentionSelection = char(lowerSelection);
OUT.ITPositionSelection = char(itSelection);
OUT.ITBaseSelection = char(itBaseSelection);
OUT.lowerAttentionFiles = lowerAttentionFiles;
OUT.selectedITSites = itSites;
OUT.selectedITPValue = itPValue;
OUT.selectedITDprime = itDprime;
OUT.nSelectedIT = numel(itSites);
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.ITDistanceAdvantageDeg = opt.ITDistanceAdvantageDeg;
OUT.ITDistanceAdvantagePx = distanceThresholdPx;
OUT.options = opt;
OUT.area = result;
OUT.ITSelectionDefinition = sprintf(['Finite in-bounds RF center and ' ...
    'historical uncorrected %s. No correction for rotational tuning; ' ...
    'the sign of the position effect is unrestricted.'], itSelectionLabel);
if lowerSelection == "significant"
    OUT.lowerSelectionDefinition = ['Historical uncorrected pValueTD below ' ...
        'alpha, finite attention d-prime, and target greater than distractor.'];
else
    OUT.lowerSelectionDefinition = ['Historical uncorrected pValueTD at or ' ...
        'above alpha and finite attention d-prime; sign unrestricted.'];
end
OUT.residualDefinition = ['For every site and trial, subtract the mean ' ...
    '300-500 ms response for that exact stimulus.'];
OUT.conditionDefinition = ['V1/V4 must lie on a non-overlapping capsule. ' ...
    'IT is assigned to the complete target or distractor capsule mask with ' ...
    'the nearest point only when the absolute target-minus-distractor ' ...
    'distance difference reaches the requested threshold. Same means equal ' ...
    'capsule role and different means opposite role.'];
OUT.inferenceDefinition = ['Pair means use Fisher-transformed correlations. ' ...
    'Confidence intervals independently resample lower-area and IT sites.'];

stem = sprintf(['V1_V4_IT_noise_same_vs_different_capsule_300to500ms_' ...
    '%s_%s_nearest%gdeg_minTrials%d_N'], lowerSelectionTag, ...
    itSelectionTag, ...
    opt.ITDistanceAdvantageDeg, ...
    opt.MinTrialsPerCondition);
stem = strrep(stem, '.', 'p');
if itBaseSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
summary = combineSummary(result);
OUT.summary = summary;

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, opt);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    for area = 1:2
        writetable(result(area).pairTable, fullfile(cfg.resultsDir, ...
            sprintf('%s_%s_pairs.csv', stem, areaNames{area})));
        writetable(result(area).distanceSummary, fullfile(cfg.resultsDir, ...
            sprintf('%s_%s_distance_bins.csv', stem, areaNames{area})));
    end
    if ~isempty(fig)
        set(fig, 'PaperUnits', 'inches', ...
            'PaperPosition', [0 0 11.5 8.2], 'PaperSize', [11.5 8.2]);
        print(fig, OUT.figureFile, '-dpng', '-r220');
        print(fig, OUT.figurePdf, '-dpdf', '-painters');
    end
    fprintf('Saved %s\nSaved %s\n', OUT.resultFile, OUT.summaryFile);
    if ~isempty(fig)
        fprintf('Saved %s\nSaved %s\n', OUT.figureFile, OUT.figurePdf);
    end
end
if ~isempty(fig) && ~opt.Visible
    close(fig);
elseif ~isempty(fig)
    OUT.figure = fig;
end
end

function Tall = loadGeometry(cfg, fileName, variableName)
data = load(fullfile(cfg.matDir, fileName), variableName);
Tall = data.(variableName);
assert(numel(Tall) == 384, 'Expected 384 stimulus geometry tables.');
end

function roles = capsuleRoles(Tall, localSites)
roles = zeros(numel(localSites), numel(Tall), 'int8');
for stimulus = 1:numel(Tall)
    T = Tall(stimulus).T;
    assignment = string(T.assignment(localSites));
    overlap = logical(T.overlap(localSites));
    roles(assignment == "target" & ~overlap, stimulus) = 1;
    roles(assignment == "distractor" & ~overlap, stimulus) = -1;
end
end

function roles = nearestCapsuleRoles(Tall, ALLCOORDS, RTAB384, localSites, ...
        distanceThresholdPx)
center = rfCenters(Tall, localSites);
hasCenter = all(isfinite(center), 2) & center(:, 1) >= 1 & ...
    center(:, 1) <= 1024 & center(:, 2) >= 1 & center(:, 2) <= 768;
sampleIndex = nan(numel(localSites), 1);
sampleIndex(hasCenter) = sub2ind([768 1024], ...
    round(center(hasCenter, 2)), round(center(hasCenter, 1)));
roles = zeros(numel(localSites), numel(Tall), 'int8');
fprintf('  Assigning IT RF centers to the nearest complete capsule.\n');
for stimulus = 1:numel(Tall)
    [~, masks] = render_stim_with_masks2(ALLCOORDS, RTAB384, stimulus, ...
        'ImageSize', [1024 768], 'DrawDots', false);
    distanceTarget = bwdist(masks.figArm);
    distanceDistractor = bwdist(masks.backArm);
    advantage = nan(numel(localSites), 1);
    advantage(hasCenter) = distanceDistractor(sampleIndex(hasCenter)) - ...
        distanceTarget(sampleIndex(hasCenter));
    roles(advantage >= distanceThresholdPx, stimulus) = 1;
    roles(advantage <= -distanceThresholdPx, stimulus) = -1;
    if mod(stimulus, 48) == 0 || stimulus == numel(Tall)
        fprintf('    IT nearest-capsule geometry %d/%d stimuli.\n', ...
            stimulus, numel(Tall));
    end
end
end

function center = rfCenters(Tall, localSites)
T = Tall(1).T;
center = [double(T.x_px(localSites)), double(T.y_px(localSites))];
end

function R = analyzePair(name, lowerSites, itSites, lowerResidual, ...
        itResidual, stimulus, lowerRoles, itRoles, lowerCenter, itCenter, ...
        pixelsPerDegree, opt, randomSeed)
dx = lowerCenter(:, 1) - itCenter(:, 1)';
dy = lowerCenter(:, 2) - itCenter(:, 2)';
distanceDeg = hypot(dx, dy) / pixelsPerDegree;
moments = accumulateMoments(lowerResidual, itResidual, stimulus, ...
    lowerRoles, itRoles);
same = finishMoments(moments.same, opt.MinTrialsPerCondition);
different = finishMoments(moments.different, opt.MinTrialsPerCondition);
sameTarget = finishMoments(moments.sameTarget, ...
    opt.MinTrialsPerCondition);
sameDistractor = finishMoments(moments.sameDistractor, ...
    opt.MinTrialsPerCondition);
eligible = isfinite(same.r) & isfinite(different.r) & isfinite(distanceDeg);
assert(any(eligible(:)), '%s-IT has no eligible pairs.', name);
zSame = safeAtanh(same.r);
zDifferent = safeAtanh(different.r);
deltaZ = zSame - zDifferent;
binIndex = equalCountDistanceBins(distanceDeg, eligible, ...
    opt.NumDistanceBins);
rng(randomSeed, 'twister');
bootstrap = crossedBootstrap(zSame, zDifferent, distanceDeg, ...
    binIndex, eligible, opt.NumDistanceBins, opt.NumBootstraps, name);
distanceSummary = summarizeBins(distanceDeg, same, different, zSame, ...
    zDifferent, binIndex, bootstrap);

overallSameR = tanh(mean(zSame(eligible)));
overallDifferentR = tanh(mean(zDifferent(eligible)));
overallDeltaZ = mean(deltaZ(eligible));
overallDeltaZCI = percentile(bootstrap.overallDeltaZ, [2.5 97.5]);
distanceSlope = linearSlope(distanceDeg(eligible), deltaZ(eligible));
distanceSlopeCI = percentile(bootstrap.distanceSlope, [2.5 97.5]);
[lowerGrid, itGrid] = ndgrid(lowerSites, itSites);
pairTable = table(lowerGrid(:), itGrid(:), distanceDeg(:), ...
    same.n(:), different.n(:), same.r(:), different.r(:), deltaZ(:), ...
    eligible(:), binIndex(:), 'VariableNames', ...
    {'LowerSiteGlobal', 'ITSiteGlobal', 'RFDistanceDeg', 'NSame', ...
    'NDifferent', 'RSame', 'RDifferent', 'DeltaFisherZ', 'Eligible', ...
    'DistanceBin'});

R = struct();
R.name = [name '-IT'];
R.lowerSites = lowerSites;
R.itSites = itSites;
R.distanceDeg = distanceDeg;
R.same = same;
R.different = different;
R.sameTarget = sameTarget;
R.sameDistractor = sameDistractor;
R.eligible = eligible;
R.binIndex = binIndex;
R.distanceSummary = distanceSummary;
R.pairTable = pairTable;
R.bootstrap = bootstrap;
R.nEligiblePairs = nnz(eligible);
R.overallSameR = overallSameR;
R.overallDifferentR = overallDifferentR;
R.overallDeltaR = overallSameR - overallDifferentR;
R.overallDeltaFisherZ = overallDeltaZ;
R.overallDeltaFisherZCI = overallDeltaZCI;
R.deltaFisherZSlopePerDegree = distanceSlope;
R.deltaFisherZSlopePerDegreeCI = distanceSlopeCI;
R.medianSameTrials = median(same.n(eligible));
R.medianDifferentTrials = median(different.n(eligible));
fprintf(['    Eligible %d/%d pairs; same r %.4f, different r %.4f, ' ...
    'delta r %.4f.\n'], R.nEligiblePairs, numel(eligible), ...
    R.overallSameR, R.overallDifferentR, R.overallDeltaR);
fprintf('    Delta Fisher z %.5f, 95%% CI [%.5f %.5f].\n', ...
    R.overallDeltaFisherZ, R.overallDeltaFisherZCI);
fprintf('    Distance slope %.5f/deg, 95%% CI [%.5f %.5f].\n', ...
    R.deltaFisherZSlopePerDegree, R.deltaFisherZSlopePerDegreeCI);
end

function M = accumulateMoments(x, y, stimulus, roleX, roleY)
M.same = emptyMoments(size(x, 1), size(y, 1));
M.different = emptyMoments(size(x, 1), size(y, 1));
M.sameTarget = emptyMoments(size(x, 1), size(y, 1));
M.sameDistractor = emptyMoments(size(x, 1), size(y, 1));
for stim = unique(stimulus(:))'
    trials = stimulus == stim;
    xStim = x(:, trials);
    yStim = y(:, trials);
    roleProduct = double(roleX(:, stim)) * double(roleY(:, stim))';
    targetMask = double(roleX(:, stim)) == 1 & ...
        double(roleY(:, stim))' == 1;
    distractorMask = double(roleX(:, stim)) == -1 & ...
        double(roleY(:, stim))' == -1;
    M.same = addMoments(M.same, xStim, yStim, roleProduct == 1);
    M.different = addMoments(M.different, xStim, yStim, roleProduct == -1);
    M.sameTarget = addMoments(M.sameTarget, xStim, yStim, targetMask);
    M.sameDistractor = addMoments(M.sameDistractor, xStim, yStim, ...
        distractorMask);
end
end

function M = emptyMoments(nX, nY)
z = zeros(nX, nY);
M = struct('n', z, 'sumX', z, 'sumY', z, 'sumXX', z, ...
    'sumYY', z, 'sumXY', z);
end

function M = addMoments(M, x, y, mask)
if ~any(mask(:))
    return;
end
n = size(x, 2);
M.n = M.n + n * mask;
M.sumX = M.sumX + mask .* sum(x, 2);
M.sumY = M.sumY + mask .* sum(y, 2)';
M.sumXX = M.sumXX + mask .* sum(x.^2, 2);
M.sumYY = M.sumYY + mask .* sum(y.^2, 2)';
M.sumXY = M.sumXY + mask .* (x * y');
end

function R = finishMoments(M, minimumN)
n = M.n;
covariance = M.sumXY - M.sumX .* M.sumY ./ max(n, 1);
varX = M.sumXX - M.sumX.^2 ./ max(n, 1);
varY = M.sumYY - M.sumY.^2 ./ max(n, 1);
denominator = sqrt(max(varX, 0) .* max(varY, 0));
valid = n >= minimumN & denominator > 0;
r = nan(size(n));
r(valid) = covariance(valid) ./ denominator(valid);
r(valid) = min(1, max(-1, r(valid)));
R = struct('n', n, 'r', r);
end

function z = safeAtanh(r)
limit = 1 - 1e-12;
z = atanh(min(limit, max(-limit, r)));
z(~isfinite(r)) = NaN;
end

function binIndex = equalCountDistanceBins(distance, eligible, nBins)
linearEligible = find(eligible & isfinite(distance));
[~, order] = sort(distance(linearEligible));
linearEligible = linearEligible(order);
binIndex = nan(size(distance));
edges = round(linspace(0, numel(linearEligible), nBins + 1));
for bin = 1:nBins
    binIndex(linearEligible((edges(bin) + 1):edges(bin + 1))) = bin;
end
end

function B = crossedBootstrap(zSame, zDifferent, distance, binIndex, ...
        eligible, nBins, nBootstraps, name)
[nLower, nIT] = size(eligible);
B.sameZ = nan(nBootstraps, nBins);
B.differentZ = nan(nBootstraps, nBins);
B.deltaR = nan(nBootstraps, nBins);
B.overallDeltaZ = nan(nBootstraps, 1);
B.distanceSlope = nan(nBootstraps, 1);
timer = tic;
lastReport = 0;
for bootstrap = 1:nBootstraps
    lowerCount = accumarray(randi(nLower, nLower, 1), 1, [nLower 1]);
    itCount = accumarray(randi(nIT, nIT, 1), 1, [nIT 1]);
    weight = lowerCount * itCount';
    use = eligible & weight > 0;
    B.overallDeltaZ(bootstrap) = weightedMean( ...
        zSame(use) - zDifferent(use), weight(use));
    B.distanceSlope(bootstrap) = weightedSlope(distance(use), ...
        zSame(use) - zDifferent(use), weight(use));
    for bin = 1:nBins
        useBin = use & binIndex == bin;
        sameZ = weightedMean(zSame(useBin), weight(useBin));
        differentZ = weightedMean(zDifferent(useBin), weight(useBin));
        B.sameZ(bootstrap, bin) = sameZ;
        B.differentZ(bootstrap, bin) = differentZ;
        B.deltaR(bootstrap, bin) = tanh(sameZ) - tanh(differentZ);
    end
    elapsed = toc(timer);
    if elapsed - lastReport >= 20 || bootstrap == nBootstraps
        remaining = elapsed * (nBootstraps / bootstrap - 1);
        fprintf('    %s-IT bootstrap %d/%d; ETA %.0f s.\n', ...
            name, bootstrap, nBootstraps, remaining);
        lastReport = elapsed;
    end
end
end

function value = weightedMean(x, weight)
value = sum(weight .* x) / sum(weight);
end

function slope = weightedSlope(x, y, weight)
x = double(x(:));
y = double(y(:));
weight = double(weight(:));
x = x - weightedMean(x, weight);
y = y - weightedMean(y, weight);
slope = sum(weight .* x .* y) / sum(weight .* x.^2);
end

function slope = linearSlope(x, y)
x = double(x(:)) - mean(x);
y = double(y(:)) - mean(y);
slope = sum(x .* y) / sum(x.^2);
end

function T = summarizeBins(distance, same, different, zSame, zDifferent, ...
        binIndex, bootstrap)
nBins = max(binIndex(isfinite(binIndex)));
values = nan(nBins, 15);
for bin = 1:nBins
    use = binIndex == bin;
    sameR = tanh(mean(zSame(use)));
    differentR = tanh(mean(zDifferent(use)));
    sameCI = percentile(tanh(bootstrap.sameZ(:, bin)), [2.5 97.5]);
    differentCI = percentile(tanh(bootstrap.differentZ(:, bin)), ...
        [2.5 97.5]);
    deltaCI = percentile(bootstrap.deltaR(:, bin), [2.5 97.5]);
    values(bin, :) = [mean(distance(use)), min(distance(use)), ...
        max(distance(use)), nnz(use), median(same.n(use)), ...
        median(different.n(use)), sameR, sameCI, differentR, ...
        differentCI, sameR - differentR, deltaCI];
end
T = array2table([(1:nBins)' values], 'VariableNames', ...
    {'DistanceBin', 'DistanceMeanDeg', 'DistanceRangeLowDeg', ...
    'DistanceRangeHighDeg', 'NPairs', 'NSameMedian', ...
    'NDifferentMedian', 'RSame', 'RSameCILow', 'RSameCIHigh', ...
    'RDifferent', 'RDifferentCILow', 'RDifferentCIHigh', 'DeltaR', ...
    'DeltaRCILow', 'DeltaRCIHigh'});
end

function T = combineSummary(result)
area = string({result.name});
nLowerSites = arrayfun(@(x) numel(x.lowerSites), result);
nITSites = arrayfun(@(x) numel(x.itSites), result);
nEligiblePairs = [result.nEligiblePairs];
rSame = [result.overallSameR];
rDifferent = [result.overallDifferentR];
deltaR = [result.overallDeltaR];
deltaFisherZ = [result.overallDeltaFisherZ];
deltaFisherZCILow = arrayfun(@(x) x.overallDeltaFisherZCI(1), result);
deltaFisherZCIHigh = arrayfun(@(x) x.overallDeltaFisherZCI(2), result);
distanceSlope = [result.deltaFisherZSlopePerDegree];
distanceSlopeCILow = ...
    arrayfun(@(x) x.deltaFisherZSlopePerDegreeCI(1), result);
distanceSlopeCIHigh = ...
    arrayfun(@(x) x.deltaFisherZSlopePerDegreeCI(2), result);
medianSameTrials = [result.medianSameTrials];
medianDifferentTrials = [result.medianDifferentTrials];
area = area(:);
nLowerSites = nLowerSites(:);
nITSites = nITSites(:);
nEligiblePairs = nEligiblePairs(:);
rSame = rSame(:);
rDifferent = rDifferent(:);
deltaR = deltaR(:);
deltaFisherZ = deltaFisherZ(:);
deltaFisherZCILow = deltaFisherZCILow(:);
deltaFisherZCIHigh = deltaFisherZCIHigh(:);
distanceSlope = distanceSlope(:);
distanceSlopeCILow = distanceSlopeCILow(:);
distanceSlopeCIHigh = distanceSlopeCIHigh(:);
medianSameTrials = medianSameTrials(:);
medianDifferentTrials = medianDifferentTrials(:);
T = table(area, nLowerSites, nITSites, nEligiblePairs, rSame, ...
    rDifferent, deltaR, deltaFisherZ, deltaFisherZCILow, ...
    deltaFisherZCIHigh, distanceSlope, distanceSlopeCILow, ...
    distanceSlopeCIHigh, medianSameTrials, medianDifferentTrials);
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [70 40 1500 1050]);
sameColor = [0.84 0.25 0.12];
differentColor = [0.10 0.39 0.70];
deltaColor = [0.12 0.48 0.32];
for area = 1:2
    R = OUT.area(area);
    T = R.distanceSummary;
    x = T.DistanceMeanDeg;
    ax1 = subplot(2, 2, 2 * area - 1);
    hold(ax1, 'on');
    drawBand(ax1, x, T.RSameCILow, T.RSameCIHigh, sameColor);
    drawBand(ax1, x, T.RDifferentCILow, T.RDifferentCIHigh, ...
        differentColor);
    hSame = plot(ax1, x, T.RSame, '-o', 'Color', sameColor, ...
        'MarkerFaceColor', sameColor, 'LineWidth', 2.2, 'MarkerSize', 6);
    hDifferent = plot(ax1, x, T.RDifferent, '-o', ...
        'Color', differentColor, 'MarkerFaceColor', differentColor, ...
        'LineWidth', 2.2, 'MarkerSize', 6);
    xlabel(ax1, sprintf('Distance between %s and IT RF centers (deg)', ...
        erase(R.name, '-IT')));
    ylabel(ax1, 'Noise correlation, r');
    title(ax1, sprintf('%s: same versus different capsule', R.name));
    if area == 1
        legend(ax1, [hSame hDifferent], ...
            {'Same capsule', 'Different capsules'}, ...
            'Location', 'best', 'Box', 'off');
    end
    styleAxes(ax1);

    ax2 = subplot(2, 2, 2 * area);
    hold(ax2, 'on');
    drawBand(ax2, x, T.DeltaRCILow, T.DeltaRCIHigh, deltaColor);
    plot(ax2, x, T.DeltaR, '-o', 'Color', deltaColor, ...
        'MarkerFaceColor', deltaColor, 'LineWidth', 2.2, 'MarkerSize', 6);
    limits = xlim(ax2);
    plot(ax2, limits, [0 0], ':', 'Color', [0.25 0.25 0.25], ...
        'LineWidth', 1.1);
    xlabel(ax2, sprintf('Distance between %s and IT RF centers (deg)', ...
        erase(R.name, '-IT')));
    ylabel(ax2, 'Same - different noise correlation');
    title(ax2, {sprintf('%s: within-pair capsule effect', R.name), ...
        sprintf('Delta z=%.3f, 95%% CI [%.3f, %.3f]; N=%d pairs', ...
        R.overallDeltaFisherZ, R.overallDeltaFisherZCI(1), ...
        R.overallDeltaFisherZCI(2), R.nEligiblePairs)}, ...
        'FontSize', 10.5);
    styleAxes(ax2);
end
sgtitle({['Nilson lower-area/IT residual noise correlations, ' ...
    '300-500 ms'], sprintf(['%d responsive IT sites with RF center and ' ...
    'position p<%.2f | nearest-capsule contrast >= %g deg | ' ...
    'minimum %d trials/condition'], OUT.nSelectedIT, OUT.positionAlpha, ...
    OUT.ITDistanceAdvantageDeg, opt.MinTrialsPerCondition)}, ...
    'FontSize', 14, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.04 0.005 0.92 0.028], ...
    'String', ['Exact-stimulus residuals; equal-count distance bins; ' ...
    'shading is the 95% crossed-site bootstrap CI. No rotation correction.'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 9, 'Color', [0.25 0.25 0.25]);
end

function drawBand(ax, x, low, high, color)
fill(ax, [x; flipud(x)], [low; flipud(high)], color, ...
    'FaceAlpha', 0.14, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function styleAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 11, ...
    'LineWidth', 1, 'XGrid', 'on', 'YGrid', 'on', ...
    'GridAlpha', 0.12, 'Layer', 'top');
end

function q = percentile(x, requested)
x = sort(double(x(isfinite(x))));
assert(~isempty(x), 'Cannot compute a percentile of an empty vector.');
q = nan(size(requested));
for index = 1:numel(requested)
    position = 1 + (numel(x) - 1) * requested(index) / 100;
    lower = floor(position);
    upper = ceil(position);
    fraction = position - lower;
    q(index) = x(lower) * (1 - fraction) + x(upper) * fraction;
end
end
