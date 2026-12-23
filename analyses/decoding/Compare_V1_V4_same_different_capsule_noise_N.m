function OUT = Compare_V1_V4_same_different_capsule_noise_N(varargin)
%COMPARE_V1_V4_SAME_DIFFERENT_CAPSULE_NOISE_N Matched V1-V4 noise coupling.
%
% For each physical V1-V4 site pair, compares the 300-500 ms residual
% correlation when both RF centers lie on the same capsule versus different
% capsules. Residuals are defined relative to each exact stimulus mean.

p = inputParser;
p.addParameter('SignificantAttentionOnly', false, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('AttentionSelection', 'all', ...
    @(x) any(strcmpi(string(x), ...
    ["all" "significant" "nonsignificant"])));
p.addParameter('AttentionAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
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

cfg = config();
sourceFile = fullfile(cfg.repoRoot, 'results', ...
    'Trial_noise_coupling_V1_V4_IT_N.mat');
assert(isfile(sourceFile), 'Missing trial-residual file %s.', sourceFile);
sourceData = load(sourceFile, 'OUT');
S = sourceData.OUT;
assert(isequal(double(S.windowSampled(2, :)), [300 499]), ...
    'The source file does not contain the expected 300-499 ms samples.');

v1Position = double(S.areaPosition{1}(:));
v4Position = double(S.areaPosition{2}(:));
v1Sites = double(S.areaSites{1}(:));
v4Sites = double(S.areaSites{2}(:));
v1PValue = nan(size(v1Sites));
v4PValue = nan(size(v4Sites));
v1Dprime = nan(size(v1Sites));
v4Dprime = nan(size(v4Sites));
selectionLabel = 'all responsive sites';
selectionTag = '';
attentionSelection = lower(string(opt.AttentionSelection));
if opt.SignificantAttentionOnly
    assert(attentionSelection == "all" || attentionSelection == "significant", ...
        ['SignificantAttentionOnly conflicts with the requested ' ...
        'AttentionSelection.']);
    attentionSelection = "significant";
end
if attentionSelection ~= "all"
    attentionV1 = load(fullfile(cfg.resultsDir, ...
        'OUT_attention_modulation_3bin_timeIdx3.mat'), 'OUT');
    attentionV4 = load(fullfile(cfg.resultsDir, ...
        'OUT_attention_modulation_V4_N_3bin_timeIdx3.mat'), 'OUT');
    v1PValue = double(attentionV1.OUT.pValueTD(v1Sites));
    v4PValue = double(attentionV4.OUT.pValueTD(v4Sites - 512));
    v1Dprime = double(attentionV1.OUT.dprime(v1Sites));
    v4Dprime = double(attentionV4.OUT.dprime(v4Sites - 512));
    if attentionSelection == "significant"
        selectV1 = isfinite(v1PValue) & v1PValue < opt.AttentionAlpha & ...
            isfinite(v1Dprime) & v1Dprime > 0;
        selectV4 = isfinite(v4PValue) & v4PValue < opt.AttentionAlpha & ...
            isfinite(v4Dprime) & v4Dprime > 0;
        selectionLabel = sprintf( ...
            'attention-significant sites (p<%.2f, T>D)', ...
            opt.AttentionAlpha);
        selectionTag = sprintf('attentionSigP%g_', opt.AttentionAlpha);
    else
        selectV1 = isfinite(v1PValue) & v1PValue >= opt.AttentionAlpha & ...
            isfinite(v1Dprime);
        selectV4 = isfinite(v4PValue) & v4PValue >= opt.AttentionAlpha & ...
            isfinite(v4Dprime);
        selectionLabel = sprintf( ...
            'attention-nonsignificant sites (p>=%.2f)', ...
            opt.AttentionAlpha);
        selectionTag = sprintf('attentionNonSigP%g_', opt.AttentionAlpha);
    end
    v1Position = v1Position(selectV1);
    v4Position = v4Position(selectV4);
    v1Sites = v1Sites(selectV1);
    v4Sites = v4Sites(selectV4);
    v1PValue = v1PValue(selectV1);
    v4PValue = v4PValue(selectV4);
    v1Dprime = v1Dprime(selectV1);
    v4Dprime = v4Dprime(selectV4);
end
stimulus = double(S.stimulus(:));
residual = double(S.stimulusResidual(:, :, 2));
assert(size(residual, 2) == numel(stimulus), ...
    'Residual trials and stimulus labels disagree.');

geometryV1 = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'Tall_V1');
geometryV4 = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
[roleV1, roleV4] = capsuleRoles(geometryV1.Tall_V1, ...
    geometryV4.Tall_V4, v1Sites, v4Sites);

calibrationFile = fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat');
assert(isfile(calibrationFile), 'Missing RF calibration %s.', calibrationFile);
calibration = load(calibrationFile, 'pixperdeg');
pixelsPerDegree = double(calibration.pixperdeg);
assert(isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'Invalid pixels-per-degree calibration.');
[distanceDeg, rfCenterV1Px, rfCenterV4Px] = rfDistances( ...
    geometryV1.Tall_V1, geometryV4.Tall_V4, v1Sites, v4Sites, ...
    pixelsPerDegree);

fprintf(['V1-V4 same/different-capsule noise analysis: %d V1 x %d V4 ' ...
    'sites, %d trials.\n'], numel(v1Sites), numel(v4Sites), ...
    numel(stimulus));
moments = accumulateMoments(residual(v1Position, :), ...
    residual(v4Position, :), stimulus, roleV1, roleV4);
same = finishMoments(moments.same, opt.MinTrialsPerCondition);
different = finishMoments(moments.different, opt.MinTrialsPerCondition);
sameTarget = finishMoments(moments.sameTarget, ...
    opt.MinTrialsPerCondition);
sameDistractor = finishMoments(moments.sameDistractor, ...
    opt.MinTrialsPerCondition);

eligible = isfinite(same.r) & isfinite(different.r);
assert(any(eligible(:)), ...
    'No pair has at least %d trials in both conditions.', ...
    opt.MinTrialsPerCondition);
zSame = safeAtanh(same.r);
zDifferent = safeAtanh(different.r);
deltaZ = zSame - zDifferent;
binIndex = equalCountDistanceBins(distanceDeg, eligible, ...
    opt.NumDistanceBins);

rng(opt.RandomSeed, 'twister');
bootstrap = crossedBootstrap(zSame, zDifferent, distanceDeg, ...
    binIndex, eligible, opt.NumDistanceBins, opt.NumBootstraps);
summary = summarizeBins(distanceDeg, same, different, zSame, ...
    zDifferent, binIndex, bootstrap);

overallSameR = tanh(mean(zSame(eligible)));
overallDifferentR = tanh(mean(zDifferent(eligible)));
overallDeltaR = overallSameR - overallDifferentR;
overallDeltaZ = mean(deltaZ(eligible));
overallDeltaZCI = percentile(bootstrap.overallDeltaZ, [2.5 97.5]);
distanceSlope = linearSlope(distanceDeg(eligible), deltaZ(eligible));
distanceSlopeCI = percentile(bootstrap.distanceSlope, [2.5 97.5]);

[v1Grid, v4Grid] = ndgrid(v1Sites, v4Sites);
pairTable = table(v1Grid(:), v4Grid(:), distanceDeg(:), ...
    same.n(:), different.n(:), same.r(:), different.r(:), ...
    deltaZ(:), eligible(:), binIndex(:), ...
    'VariableNames', {'V1SiteGlobal', 'V4SiteGlobal', 'RFDistanceDeg', ...
    'NSame', 'NDifferent', 'RSame', 'RDifferent', 'DeltaFisherZ', ...
    'Eligible', 'DistanceBin'});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.sampledWindow = [300 499];
OUT.sourceFile = sourceFile;
OUT.v1Sites = v1Sites;
OUT.v4Sites = v4Sites;
OUT.v1AttentionPValue = v1PValue;
OUT.v4AttentionPValue = v4PValue;
OUT.v1AttentionDprime = v1Dprime;
OUT.v4AttentionDprime = v4Dprime;
OUT.attentionSelection = char(attentionSelection);
OUT.siteSelectionLabel = selectionLabel;
OUT.rfCenterV1Px = rfCenterV1Px;
OUT.rfCenterV4Px = rfCenterV4Px;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.distanceDeg = distanceDeg;
OUT.roleV1 = roleV1;
OUT.roleV4 = roleV4;
OUT.same = same;
OUT.different = different;
OUT.sameTarget = sameTarget;
OUT.sameDistractor = sameDistractor;
OUT.eligible = eligible;
OUT.binIndex = binIndex;
OUT.summary = summary;
OUT.pairTable = pairTable;
OUT.bootstrap = bootstrap;
OUT.options = opt;
OUT.nEligiblePairs = nnz(eligible);
OUT.overallSameR = overallSameR;
OUT.overallDifferentR = overallDifferentR;
OUT.overallDeltaR = overallDeltaR;
OUT.overallDeltaFisherZ = overallDeltaZ;
OUT.overallDeltaFisherZCI = overallDeltaZCI;
OUT.deltaFisherZSlopePerDegree = distanceSlope;
OUT.deltaFisherZSlopePerDegreeCI = distanceSlopeCI;
OUT.residualDefinition = ['For every site and trial, subtract the mean ' ...
    '300-500 ms response for that exact stimulus.'];
OUT.conditionDefinition = ['Same capsule: both non-overlapping RF centers ' ...
    'are target or both are distractor. Different capsules: one RF center ' ...
    'is target and the other distractor.'];
OUT.inferenceDefinition = ['Pair means use Fisher-transformed correlations. ' ...
    'Confidence intervals independently resample V1 and V4 sites, thereby ' ...
    'preserving dependence among pairs that share a site.'];

stem = sprintf(['V1_V4_noise_same_vs_different_capsule_300to500ms_' ...
    '%sminTrials%d_N'], selectionTag, opt.MinTrialsPerCondition);
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.pairTableFile = fullfile(cfg.resultsDir, [stem '_pairs.csv']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_distance_bins.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

fprintf(['  Eligible pairs: %d/%d. Same r %.4f; different r %.4f; ' ...
    'delta r %.4f.\n'], OUT.nEligiblePairs, numel(eligible), ...
    overallSameR, overallDifferentR, overallDeltaR);
fprintf(['  Mean delta Fisher z %.5f, crossed-bootstrap 95%% CI ' ...
    '[%.5f %.5f].\n'], overallDeltaZ, overallDeltaZCI);
fprintf(['  Delta Fisher z distance slope %.5f/deg, 95%% CI ' ...
    '[%.5f %.5f].\n'], distanceSlope, distanceSlopeCI);
fprintf(['  Median trials among eligible pairs: same %.0f, ' ...
    'different %.0f.\n'], median(same.n(eligible)), ...
    median(different.n(eligible)));

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, opt);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(pairTable, OUT.pairTableFile);
    writetable(summary, OUT.summaryFile);
    if ~isempty(fig)
        set(fig, 'PaperUnits', 'inches', ...
            'PaperPosition', [0 0 11.5 5.6], 'PaperSize', [11.5 5.6]);
        print(fig, OUT.figureFile, '-dpng', '-r220');
        print(fig, OUT.figurePdf, '-dpdf', '-painters');
    end
    fprintf('Saved %s\nSaved %s\nSaved %s\n', OUT.resultFile, ...
        OUT.pairTableFile, OUT.summaryFile);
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

function [roleV1, roleV4] = capsuleRoles(TallV1, TallV4, v1Sites, v4Sites)
nStimuli = numel(TallV1);
assert(numel(TallV4) == nStimuli, 'V1 and V4 geometry sizes differ.');
roleV1 = zeros(numel(v1Sites), nStimuli, 'int8');
roleV4 = zeros(numel(v4Sites), nStimuli, 'int8');
for stimulus = 1:nStimuli
    roleV1(:, stimulus) = tableRoles(TallV1(stimulus).T, v1Sites);
    roleV4(:, stimulus) = tableRoles(TallV4(stimulus).T, v4Sites - 512);
end
end

function role = tableRoles(T, localSites)
assignment = string(T.assignment(localSites));
overlap = false(numel(localSites), 1);
if ismember('overlap', T.Properties.VariableNames)
    overlap = logical(T.overlap(localSites));
end
role = zeros(numel(localSites), 1, 'int8');
role(assignment == "target" & ~overlap) = 1;
role(assignment == "distractor" & ~overlap) = -1;
end

function [distanceDeg, centerV1, centerV4] = rfDistances( ...
        TallV1, TallV4, v1Sites, v4Sites, pixelsPerDegree)
T1 = TallV1(1).T;
T4 = TallV4(1).T;
centerV1 = [double(T1.x_px(v1Sites)), double(T1.y_px(v1Sites))];
centerV4 = [double(T4.x_px(v4Sites - 512)), ...
    double(T4.y_px(v4Sites - 512))];
assert(all(isfinite(centerV1(:))) && all(isfinite(centerV4(:))), ...
    'A selected V1/V4 RF center is non-finite.');
dx = centerV1(:, 1) - centerV4(:, 1)';
dy = centerV1(:, 2) - centerV4(:, 2)';
distanceDeg = hypot(dx, dy) / pixelsPerDegree;
end

function M = accumulateMoments(x, y, stimulus, roleV1, roleV4)
nV1 = size(x, 1);
nV4 = size(y, 1);
M.same = emptyMoments(nV1, nV4);
M.different = emptyMoments(nV1, nV4);
M.sameTarget = emptyMoments(nV1, nV4);
M.sameDistractor = emptyMoments(nV1, nV4);
for stim = unique(stimulus(:))'
    trials = stimulus == stim;
    if ~any(trials)
        continue;
    end
    xStim = x(:, trials);
    yStim = y(:, trials);
    roleProduct = double(roleV1(:, stim)) * double(roleV4(:, stim))';
    sameMask = roleProduct == 1;
    differentMask = roleProduct == -1;
    targetMask = double(roleV1(:, stim)) == 1 & ...
        double(roleV4(:, stim))' == 1;
    distractorMask = double(roleV1(:, stim)) == -1 & ...
        double(roleV4(:, stim))' == -1;
    M.same = addMoments(M.same, xStim, yStim, sameMask);
    M.different = addMoments(M.different, xStim, yStim, differentMask);
    M.sameTarget = addMoments(M.sameTarget, xStim, yStim, targetMask);
    M.sameDistractor = addMoments(M.sameDistractor, xStim, yStim, ...
        distractorMask);
end
end

function M = emptyMoments(nV1, nV4)
z = zeros(nV1, nV4);
M = struct('n', z, 'sumX', z, 'sumY', z, 'sumXX', z, ...
    'sumYY', z, 'sumXY', z);
end

function M = addMoments(M, x, y, mask)
if ~any(mask(:))
    return;
end
n = size(x, 2);
sumX = sum(x, 2);
sumY = sum(y, 2)';
M.n = M.n + n * mask;
M.sumX = M.sumX + mask .* sumX;
M.sumY = M.sumY + mask .* sumY;
M.sumXX = M.sumXX + mask .* sum(x.^2, 2);
M.sumYY = M.sumYY + mask .* sum(y.^2, 2)';
M.sumXY = M.sumXY + mask .* (x * y');
end

function R = finishMoments(M, minimumN)
n = M.n;
covNumerator = M.sumXY - M.sumX .* M.sumY ./ max(n, 1);
varX = M.sumXX - M.sumX.^2 ./ max(n, 1);
varY = M.sumYY - M.sumY.^2 ./ max(n, 1);
denominator = sqrt(max(varX, 0) .* max(varY, 0));
valid = n >= minimumN & denominator > 0;
r = nan(size(n));
r(valid) = covNumerator(valid) ./ denominator(valid);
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
    rows = linearEligible((edges(bin) + 1):edges(bin + 1));
    binIndex(rows) = bin;
end
end

function B = crossedBootstrap(zSame, zDifferent, distance, binIndex, ...
        eligible, nBins, nBootstraps)
[nV1, nV4] = size(eligible);
B.sameZ = nan(nBootstraps, nBins);
B.differentZ = nan(nBootstraps, nBins);
B.deltaR = nan(nBootstraps, nBins);
B.overallDeltaZ = nan(nBootstraps, 1);
B.distanceSlope = nan(nBootstraps, 1);
timer = tic;
lastReport = 0;
for bootstrap = 1:nBootstraps
    countV1 = accumarray(randi(nV1, nV1, 1), 1, [nV1 1]);
    countV4 = accumarray(randi(nV4, nV4, 1), 1, [nV4 1]);
    weight = countV1 * countV4';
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
        fprintf('  Crossed bootstrap %d/%d; ETA %.0f s.\n', ...
            bootstrap, nBootstraps, remaining);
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
xCentered = x - weightedMean(x, weight);
yCentered = y - weightedMean(y, weight);
slope = sum(weight .* xCentered .* yCentered) / ...
    sum(weight .* xCentered.^2);
end

function slope = linearSlope(x, y)
x = double(x(:));
y = double(y(:));
x = x - mean(x);
y = y - mean(y);
slope = sum(x .* y) / sum(x.^2);
end

function T = summarizeBins(distance, same, different, zSame, zDifferent, ...
        binIndex, bootstrap)
nBins = max(binIndex(isfinite(binIndex)));
distanceMeanDeg = nan(nBins, 1);
distanceRangeLowDeg = nan(nBins, 1);
distanceRangeHighDeg = nan(nBins, 1);
nPairs = zeros(nBins, 1);
nSameMedian = nan(nBins, 1);
nDifferentMedian = nan(nBins, 1);
rSame = nan(nBins, 1);
rDifferent = nan(nBins, 1);
deltaR = nan(nBins, 1);
rSameCILow = nan(nBins, 1);
rSameCIHigh = nan(nBins, 1);
rDifferentCILow = nan(nBins, 1);
rDifferentCIHigh = nan(nBins, 1);
deltaRCILow = nan(nBins, 1);
deltaRCIHigh = nan(nBins, 1);
for bin = 1:nBins
    use = binIndex == bin;
    distanceMeanDeg(bin) = mean(distance(use));
    distanceRangeLowDeg(bin) = min(distance(use));
    distanceRangeHighDeg(bin) = max(distance(use));
    nPairs(bin) = nnz(use);
    nSameMedian(bin) = median(same.n(use));
    nDifferentMedian(bin) = median(different.n(use));
    rSame(bin) = tanh(mean(zSame(use)));
    rDifferent(bin) = tanh(mean(zDifferent(use)));
    deltaR(bin) = rSame(bin) - rDifferent(bin);
    q = percentile(tanh(bootstrap.sameZ(:, bin)), [2.5 97.5]);
    rSameCILow(bin) = q(1);
    rSameCIHigh(bin) = q(2);
    q = percentile(tanh(bootstrap.differentZ(:, bin)), [2.5 97.5]);
    rDifferentCILow(bin) = q(1);
    rDifferentCIHigh(bin) = q(2);
    q = percentile(bootstrap.deltaR(:, bin), [2.5 97.5]);
    deltaRCILow(bin) = q(1);
    deltaRCIHigh(bin) = q(2);
end
T = table((1:nBins)', distanceMeanDeg, distanceRangeLowDeg, ...
    distanceRangeHighDeg, nPairs, nSameMedian, nDifferentMedian, ...
    rSame, rSameCILow, rSameCIHigh, rDifferent, rDifferentCILow, ...
    rDifferentCIHigh, deltaR, deltaRCILow, deltaRCIHigh, ...
    'VariableNames', {'DistanceBin', 'DistanceMeanDeg', ...
    'DistanceRangeLowDeg', 'DistanceRangeHighDeg', 'NPairs', ...
    'NSameMedian', 'NDifferentMedian', 'RSame', 'RSameCILow', ...
    'RSameCIHigh', 'RDifferent', 'RDifferentCILow', ...
    'RDifferentCIHigh', 'DeltaR', 'DeltaRCILow', 'DeltaRCIHigh'});
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [80 80 1500 700]);
sameColor = [0.84 0.25 0.12];
differentColor = [0.10 0.39 0.70];
deltaColor = [0.12 0.48 0.32];
T = OUT.summary;
x = T.DistanceMeanDeg;

ax1 = subplot(1, 2, 1);
set(ax1, 'Position', [0.07 0.16 0.40 0.72]);
hold on;
drawBand(x, T.RSameCILow, T.RSameCIHigh, sameColor);
drawBand(x, T.RDifferentCILow, T.RDifferentCIHigh, differentColor);
hSame = plot(x, T.RSame, '-o', 'Color', sameColor, ...
    'MarkerFaceColor', sameColor, 'LineWidth', 2.4, 'MarkerSize', 7);
hDifferent = plot(x, T.RDifferent, '-o', 'Color', differentColor, ...
    'MarkerFaceColor', differentColor, 'LineWidth', 2.4, ...
    'MarkerSize', 7);
xlabel('Distance between V1 and V4 RF centers (deg)');
ylabel('Noise correlation, r');
title('RFs on the same versus different capsules');
legend([hSame hDifferent], {'Same capsule', 'Different capsules'}, ...
    'Location', 'best', 'Box', 'off');
styleAxes(gca);

ax2 = subplot(1, 2, 2);
set(ax2, 'Position', [0.56 0.16 0.40 0.72]);
hold on;
drawBand(x, T.DeltaRCILow, T.DeltaRCIHigh, deltaColor);
plot(x, T.DeltaR, '-o', 'Color', deltaColor, ...
    'MarkerFaceColor', deltaColor, 'LineWidth', 2.4, 'MarkerSize', 7);
plot(xlim(ax2), [0 0], ':', 'Color', [0.25 0.25 0.25], ...
    'LineWidth', 1.2);
xlabel('Distance between V1 and V4 RF centers (deg)');
ylabel('Same - different noise correlation');
title('Within-pair capsule effect');
styleAxes(gca);

summaryText = sprintf(['Overall: r_{same}=%.3f, r_{different}=%.3f\n' ...
    'Delta Fisher z=%.3f, 95%% CI [%.3f, %.3f]\n' ...
    'Distance slope=%.4f/deg, 95%% CI [%.4f, %.4f]'], ...
    OUT.overallSameR, OUT.overallDifferentR, ...
    OUT.overallDeltaFisherZ, OUT.overallDeltaFisherZCI(1), ...
    OUT.overallDeltaFisherZCI(2), ...
    OUT.deltaFisherZSlopePerDegree, ...
    OUT.deltaFisherZSlopePerDegreeCI(1), ...
    OUT.deltaFisherZSlopePerDegreeCI(2));
annotation(fig, 'textbox', [0.58 0.73 0.35 0.105], ...
    'String', summaryText, 'VerticalAlignment', 'top', ...
    'EdgeColor', 'none', 'FontSize', 11, 'BackgroundColor', 'w');

annotation(fig, 'textbox', [0.02 0.935 0.96 0.055], ...
    'String', sprintf(['Nilson V1-V4 residual noise correlations, 300-500 ms | ' ...
    '%s | N=%d site pairs | minimum %d trials in each condition'], ...
    OUT.siteSelectionLabel, OUT.nEligiblePairs, opt.MinTrialsPerCondition), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'EdgeColor', 'none', 'FontSize', 15, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.04 0.015 0.92 0.035], ...
    'String', ['Points are equal-count RF-distance bins; shading is the ' ...
    '95% crossed-site bootstrap CI. RF overlap and background are excluded.'], ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'EdgeColor', 'none', 'FontSize', 10, 'Color', [0.25 0.25 0.25]);
end

function drawBand(x, low, high, color)
fill([x; flipud(x)], [low; flipud(high)], color, ...
    'FaceAlpha', 0.14, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function styleAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 12, ...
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
