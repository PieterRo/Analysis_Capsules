function OUT = Compare_V4_CCA_subspaces_attention_color_N(varargin)
%COMPARE_V4_CCA_SUBSPACES_ATTENTION_COLOR_N Compare two CCA spaces in one area.
%
% Tests whether an area's canonical subspaces shared with the other two
% areas align, and whether attention/color decoder vectors preferentially
% occupy the most strongly aligned principal modes.

p = inputParser;
p.addParameter('CenterArea', 'V4', ...
    @(x) (ischar(x) || (isstring(x) && isscalar(x))) && ...
    ismember(upper(string(x)), ["V1","V4","IT"]));
p.addParameter('NumDimensions', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('NumPermutations', 2000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
p.addParameter('RandomSeed', 210926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
centerArea = char(upper(string(opt.CenterArea)));

cfg = config();
v1v4CCAFile = fullfile(cfg.resultsDir, ...
    'Communication_subspace_ridge_CCA_V1_V4_stimulusResidual_N.mat');
v1itCCAFile = fullfile(cfg.resultsDir, ...
    ['Communication_subspace_ridge_CCA_V1_IT_stimulusResidual_' ...
    'ITfunctional_N.mat']);
v4itCCAFile = fullfile(cfg.resultsDir, ...
    ['Communication_subspace_ridge_CCA_V4_IT_stimulusResidual_' ...
    'ITfunctional_N.mat']);
v1v4DecoderFile = fullfile(cfg.resultsDir, ...
    'Attention_color_decoder_overlap_CCA_V1_V4_stimulusResidual_N.mat');
v1itDecoderFile = fullfile(cfg.resultsDir, ...
    'Decoder_overlap_V1_IT_CCA300to500ms_ITfunctional_N.mat');
v4itDecoderFile = fullfile(cfg.resultsDir, ...
    'Decoder_overlap_V4_IT_CCA300to500ms_ITfunctional_N.mat');
switch centerArea
    case 'V1'
        ccaFileA = v1v4CCAFile;
        ccaFileB = v1itCCAFile;
        decoderFileA = v1v4DecoderFile;
        decoderFileB = v1itDecoderFile;
        partnerA = 'V4';
        partnerB = 'IT';
    case 'V4'
        ccaFileA = v1v4CCAFile;
        ccaFileB = v4itCCAFile;
        decoderFileA = v1v4DecoderFile;
        decoderFileB = v4itDecoderFile;
        partnerA = 'V1';
        partnerB = 'IT';
    case 'IT'
        ccaFileA = v1itCCAFile;
        ccaFileB = v4itCCAFile;
        decoderFileA = v1itDecoderFile;
        decoderFileB = v4itDecoderFile;
        partnerA = 'V1';
        partnerB = 'V4';
end
assert(isfile(ccaFileA), 'Missing first CCA result: %s', ccaFileA);
assert(isfile(ccaFileB), 'Missing second CCA result: %s', ccaFileB);
assert(isfile(decoderFileA), ...
    'Missing first decoder-overlap result: %s', decoderFileA);
assert(isfile(decoderFileB), ...
    'Missing second decoder-overlap result: %s', decoderFileB);

A = load(ccaFileA, 'OUT');
B = load(ccaFileB, 'OUT');
DA = load(decoderFileA, 'OUT');
DB = load(decoderFileB, 'OUT');
ccaA = A.OUT;
ccaB = B.OUT;
decoderA = DA.OUT.(centerArea);
decoderB = DB.OUT.(centerArea);

siteField = ['siteIndexGlobal' centerArea];
coefficientField = ['finalCanonicalCoefficientResponseUnits' centerArea];
siteA = double(ccaA.(siteField)(:));
siteB = double(ccaB.(siteField)(:));
assert(isequal(siteA, siteB), ...
    'The two CCA fits do not contain identical %s sites in identical order.', ...
    centerArea);
assert(isequal(siteA, double(decoderA.siteIndexGlobal(:))) && ...
    isequal(siteA, double(decoderB.siteIndexGlobal(:))), ...
    'Decoder and CCA %s site identities/order differ.', centerArea);

coefficientA = double(ccaA.(coefficientField));
coefficientB = double(ccaB.(coefficientField));
k = opt.NumDimensions;
assert(size(coefficientA, 2) >= k && size(coefficientB, 2) >= k, ...
    'Requested %d dimensions, but a CCA result contains fewer.', k);

% Orthonormal bases in the common normalized-response coordinate system.
[basisA, ~] = qr(coefficientA(:, 1:k), 0);
[basisB, ~] = qr(coefficientB(:, 1:k), 0);
[leftRotation, singularValueMatrix, rightRotation] = svd( ...
    basisA' * basisB, 'econ');
singularValue = diag(singularValueMatrix);
alignmentStrength = singularValue .^ 2;
principalVectorA = basisA * leftRotation;
principalVectorB = basisB * rightRotation;
principalAngleDegrees = acosd(min(max(singularValue, 0), 1));
overallAlignment = mean(alignmentStrength);

[quartet, decoderRowA, decoderRowB] = intersect( ...
    double(decoderA.quartet(:)), double(decoderB.quartet(:)), 'stable');
commonCCAQuartet = intersect(unique(double(ccaA.quartet(:))), ...
    unique(double(ccaB.quartet(:))));
keepQuartet = ismember(quartet, commonCCAQuartet);
quartet = quartet(keepQuartet);
decoderRowA = decoderRowA(keepQuartet);
decoderRowB = decoderRowB(keepQuartet);
attentionVector = double( ...
    decoderA.attentionVectorResponseUnits(decoderRowA, :));
colorVector = double(decoderA.colorVectorResponseUnits(decoderRowA, :));
assert(max(abs(attentionVector - double( ...
    decoderB.attentionVectorResponseUnits(decoderRowB, :))), [], 'all') < 1e-12, ...
    'Effective attention vectors differ between pairwise analyses.');
assert(max(abs(colorVector - double( ...
    decoderB.colorVectorResponseUnits(decoderRowB, :))), [], 'all') < 1e-12, ...
    'Effective color vectors differ between pairwise analyses.');
assert(size(attentionVector, 2) == numel(siteA), ...
    'Decoder vector width differs from the number of %s sites.', centerArea);

attentionMetric = decoderMetrics(attentionVector, principalVectorA, ...
    principalVectorB, alignmentStrength);
colorMetric = decoderMetrics(colorVector, principalVectorA, ...
    principalVectorB, alignmentStrength);
valid = attentionMetric.valid & colorMetric.valid;
assert(any(valid), 'No quartets have valid attention and color vectors.');

[pConditionalPaired, ~, conditionalStats] = signrank( ...
    attentionMetric.conditional(valid), colorMetric.conditional(valid), ...
    'tail', 'right');
[pBridgePaired, ~, bridgeStats] = signrank( ...
    attentionMetric.bridge(valid), colorMetric.bridge(valid), ...
    'tail', 'right');

nPerm = opt.NumPermutations;
nullAlignmentByMode = nan(nPerm, k);
nullOverallAlignment = nan(nPerm, 1);
nullConditionalAttention = nan(nPerm, 1);
nullConditionalColor = nan(nPerm, 1);
nullConditionalDifference = nan(nPerm, 1);
nullBridgeAttention = nan(nPerm, 1);
nullBridgeColor = nan(nPerm, 1);
nullBridgeDifference = nan(nPerm, 1);

rng(opt.RandomSeed, 'twister');
allDecoderVector = [attentionVector; colorVector];
for permutation = 1:nPerm
    siteOrder = randperm(numel(siteA));

    shuffledBasis = basisB(siteOrder, :);
    shuffledSingularValue = svd(basisA' * shuffledBasis, 'econ');
    nullAlignmentByMode(permutation, :) = shuffledSingularValue(:)'.^2;
    nullOverallAlignment(permutation) = mean(shuffledSingularValue.^2);

    modeOrder = randperm(k);
    shuffledStrength = alignmentStrength(modeOrder);
    shuffledAttention = decoderMetricsFromEnergy( ...
        attentionMetric.modeEnergy, attentionMetric.vectorEnergy, ...
        shuffledStrength);
    shuffledColor = decoderMetricsFromEnergy( ...
        colorMetric.modeEnergy, colorMetric.vectorEnergy, shuffledStrength);
    nullConditionalAttention(permutation) = ...
        median(shuffledAttention.conditional(attentionMetric.valid));
    nullConditionalColor(permutation) = ...
        median(shuffledColor.conditional(colorMetric.valid));
    nullConditionalDifference(permutation) = ...
        median(shuffledAttention.conditional(valid) - ...
        shuffledColor.conditional(valid));

    shuffledDecoder = allDecoderVector(:, siteOrder);
    shuffledMetric = decoderMetrics(shuffledDecoder, ...
        principalVectorA, principalVectorB, alignmentStrength);
    shuffledAttentionBridge = shuffledMetric.bridge(1:numel(quartet));
    shuffledColorBridge = shuffledMetric.bridge(numel(quartet) + 1:end);
    nullBridgeAttention(permutation) = ...
        median(shuffledAttentionBridge(attentionMetric.valid));
    nullBridgeColor(permutation) = ...
        median(shuffledColorBridge(colorMetric.valid));
    nullBridgeDifference(permutation) = ...
        median(shuffledAttentionBridge(valid) - shuffledColorBridge(valid));
end

observedConditionalAttention = median( ...
    attentionMetric.conditional(attentionMetric.valid));
observedConditionalColor = median(colorMetric.conditional(colorMetric.valid));
observedConditionalDifference = median( ...
    attentionMetric.conditional(valid) - colorMetric.conditional(valid));
observedBridgeAttention = median(attentionMetric.bridge(attentionMetric.valid));
observedBridgeColor = median(colorMetric.bridge(colorMetric.valid));
observedBridgeDifference = median( ...
    attentionMetric.bridge(valid) - colorMetric.bridge(valid));

permutationPOverallAlignment = permutationP( ...
    overallAlignment, nullOverallAlignment);
permutationPConditionalAttention = permutationP( ...
    observedConditionalAttention, nullConditionalAttention);
permutationPConditionalColor = permutationP( ...
    observedConditionalColor, nullConditionalColor);
permutationPConditionalDifference = permutationP( ...
    observedConditionalDifference, nullConditionalDifference);
permutationPBridgeAttention = permutationP( ...
    observedBridgeAttention, nullBridgeAttention);
permutationPBridgeColor = permutationP( ...
    observedBridgeColor, nullBridgeColor);
permutationPBridgeDifference = permutationP( ...
    observedBridgeDifference, nullBridgeDifference);

OUT = struct();
OUT.description = sprintf(['Alignment of the %s sides of %s-%s and %s-%s ' ...
    'ridge-CCA spaces, and overlap of %s attention/color decoder vectors ' ...
    'with their shared principal modes.'], centerArea, centerArea, partnerA, ...
    centerArea, partnerB, centerArea);
OUT.monkey = ccaA.monkey;
OUT.responseWindow = ccaA.responseWindow;
OUT.centerArea = centerArea;
OUT.partnerA = partnerA;
OUT.partnerB = partnerB;
OUT.numDimensions = k;
OUT.numPermutations = nPerm;
OUT.randomSeed = opt.RandomSeed;
OUT.coordinateSystem = ['Normalized-response units shared by both CCA ' ...
    'fits and the decoder coefficients.'];
OUT.inferenceNote = ['This first-pass analysis uses full-data CCA and ' ...
    'decoder fits. Permutation tests assess geometric specificity but do ' ...
    'not replace confirmation with independently fitted trial splits.'];
OUT.ccaFileA = ccaFileA;
OUT.ccaFileB = ccaFileB;
OUT.decoderFileA = decoderFileA;
OUT.decoderFileB = decoderFileB;
OUT.(['siteIndexGlobal' centerArea]) = siteA;
OUT.quartet = quartet;
OUT.sharedTrialCount = numel(intersect( ...
    double(ccaA.trialIndex(:)), double(ccaB.trialIndex(:))));
OUT.sharedQuartetCount = numel(intersect( ...
    unique(double(ccaA.quartet(:))), unique(double(ccaB.quartet(:)))));
OUT.basisA = basisA;
OUT.basisB = basisB;
OUT.principalVectorA = principalVectorA;
OUT.principalVectorB = principalVectorB;
OUT.principalAngleDegrees = principalAngleDegrees;
OUT.alignmentStrength = alignmentStrength;
OUT.overallAlignment = overallAlignment;
OUT.nullAlignmentByMode = nullAlignmentByMode;
OUT.nullOverallAlignment = nullOverallAlignment;
OUT.permutationPOverallAlignment = permutationPOverallAlignment;
OUT.uniformModeBaseline = mean(alignmentStrength);
OUT.attention = attentionMetric;
OUT.color = colorMetric;
OUT.observedConditionalAttention = observedConditionalAttention;
OUT.observedConditionalColor = observedConditionalColor;
OUT.observedConditionalDifference = observedConditionalDifference;
OUT.observedBridgeAttention = observedBridgeAttention;
OUT.observedBridgeColor = observedBridgeColor;
OUT.observedBridgeDifference = observedBridgeDifference;
OUT.nullConditionalAttention = nullConditionalAttention;
OUT.nullConditionalColor = nullConditionalColor;
OUT.nullConditionalDifference = nullConditionalDifference;
OUT.nullBridgeAttention = nullBridgeAttention;
OUT.nullBridgeColor = nullBridgeColor;
OUT.nullBridgeDifference = nullBridgeDifference;
OUT.permutationPConditionalAttention = permutationPConditionalAttention;
OUT.permutationPConditionalColor = permutationPConditionalColor;
OUT.permutationPConditionalDifference = permutationPConditionalDifference;
OUT.permutationPBridgeAttention = permutationPBridgeAttention;
OUT.permutationPBridgeColor = permutationPBridgeColor;
OUT.permutationPBridgeDifference = permutationPBridgeDifference;
OUT.signrankPConditionalAttentionGreaterColor = pConditionalPaired;
OUT.signrankConditionalStatistic = conditionalStats.signedrank;
OUT.signrankPBridgeAttentionGreaterColor = pBridgePaired;
OUT.signrankBridgeStatistic = bridgeStats.signedrank;

OUT.summaryTable = table( ...
    overallAlignment, permutationPOverallAlignment, ...
    observedConditionalAttention, observedConditionalColor, ...
    observedConditionalDifference, permutationPConditionalAttention, ...
    permutationPConditionalColor, permutationPConditionalDifference, ...
    pConditionalPaired, observedBridgeAttention, observedBridgeColor, ...
    observedBridgeDifference, permutationPBridgeAttention, ...
    permutationPBridgeColor, permutationPBridgeDifference, pBridgePaired);
OUT.modeTable = table((1:k)', principalAngleDegrees, alignmentStrength, ...
    'VariableNames', {'Mode','PrincipalAngleDegrees','CosineSquared'});

stem = sprintf('%s_CCA_subspace_alignment_attention_color_%dto%dms_K%d_N', ...
    centerArea, OUT.responseWindow(1), OUT.responseWindow(2), k);
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.modeFile = fullfile(cfg.resultsDir, [stem '_modes.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(OUT.summaryTable, OUT.summaryFile);
    writetable(OUT.modeTable, OUT.modeFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r220');
        set(fig, 'PaperUnits', 'inches', 'PaperOrientation', 'landscape', ...
            'PaperSize', [14 9], 'PaperPosition', [0 0 14 9]);
        print(fig, OUT.figurePdf, '-dpdf', '-painters');
    end
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s\n', OUT.summaryFile);
    fprintf('Saved %s\n', OUT.modeFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
        fprintf('Saved %s\n', OUT.figurePdf);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end

fprintf('\n%s CCA subspace alignment, first %d dimensions\n', centerArea, k);
fprintf('Mean cos^2 = %.4f, site-shuffle p = %.4g\n', ...
    overallAlignment, permutationPOverallAlignment);
fprintf(['Conditional aligned-mode score: attention %.4f, color %.4f, ' ...
    'paired p = %.4g, mode-shuffle difference p = %.4g\n'], ...
    observedConditionalAttention, observedConditionalColor, ...
    pConditionalPaired, permutationPConditionalDifference);
fprintf(['Absolute bridge overlap: attention %.4f, color %.4f, ' ...
    'paired p = %.4g, site-shuffle difference p = %.4g\n'], ...
    observedBridgeAttention, observedBridgeColor, pBridgePaired, ...
    permutationPBridgeDifference);
end

function metric = decoderMetrics(vector, principalV1V4, principalV4IT, strength)
modeEnergy = 0.5 * ((vector * principalV1V4).^2 + ...
    (vector * principalV4IT).^2);
vectorEnergy = sum(vector.^2, 2);
metric = decoderMetricsFromEnergy(modeEnergy, vectorEnergy, strength);
metric.modeEnergy = modeEnergy;
metric.vectorEnergy = vectorEnergy;
end

function metric = decoderMetricsFromEnergy(modeEnergy, vectorEnergy, strength)
weightedEnergy = modeEnergy * strength(:);
principalEnergy = sum(modeEnergy, 2);
metric = struct();
metric.conditional = weightedEnergy ./ principalEnergy;
metric.bridge = weightedEnergy ./ vectorEnergy;
metric.meanSubspaceOverlap = principalEnergy ./ vectorEnergy;
metric.valid = isfinite(metric.conditional) & isfinite(metric.bridge) & ...
    principalEnergy > eps & vectorEnergy > eps;
end

function pValue = permutationP(observed, nullValue)
nullValue = nullValue(isfinite(nullValue));
if isempty(nullValue)
    pValue = nan;
else
    pValue = (1 + sum(nullValue >= observed)) / (numel(nullValue) + 1);
end
end

function fig = makeFigure(OUT)
attentionColor = [0.82 0.20 0.12];
colorColor = [0.93 0.62 0.08];
blue = [0.12 0.38 0.68];
gray = [0.58 0.60 0.62];
lightGray = [0.82 0.83 0.84];

fig = figure('Color', 'w', 'Position', [80 80 1250 850]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

nexttile(layout, 1);
nullInterval = prctile(100 * OUT.nullAlignmentByMode, [2.5 50 97.5], 1);
x = 1:OUT.numDimensions;
fill([x fliplr(x)], [nullInterval(1,:) fliplr(nullInterval(3,:))], ...
    lightGray, 'EdgeColor', 'none', 'FaceAlpha', 0.55);
hold on;
plot(x, nullInterval(2,:), '-', 'Color', gray, 'LineWidth', 1.7);
plot(x, 100 * OUT.alignmentStrength, '-o', 'Color', blue, ...
    'MarkerFaceColor', blue, 'LineWidth', 2.2, 'MarkerSize', 6);
ylabel('Alignment cos^2 (%)');
xlabel('Principal mode (best aligned first)');
title(sprintf('A  Alignment of the two %s CCA spaces', OUT.centerArea));
legend({'Site-shuffle 95% range','Site-shuffle median','Observed'}, ...
    'Location', 'northeast', 'Box', 'off');
grid on;
axis tight;

nexttile(layout, 2);
histogram(100 * OUT.nullOverallAlignment, 30, ...
    'FaceColor', lightGray, 'EdgeColor', 'none');
hold on;
xline(100 * OUT.overallAlignment, '-', 'Color', blue, 'LineWidth', 2.5);
xlabel('Mean cos^2 across modes (%)');
ylabel('Site permutations');
title(sprintf('B  Overall alignment: %.1f%%, p = %s', ...
    100 * OUT.overallAlignment, formatP(OUT.permutationPOverallAlignment)));
grid on;

nexttile(layout, 3);
pairedDistribution(gca, OUT.attention.conditional, OUT.color.conditional, ...
    OUT.attention.valid & OUT.color.valid, attentionColor, colorColor);
yline(OUT.uniformModeBaseline, ':', 'Uniform mode energy', ...
    'Color', [0.25 0.25 0.25], 'LineWidth', 1.4, ...
    'LabelHorizontalAlignment', 'left');
ylim([0 1]);
ylabel('Conditional aligned-mode score');
title(sprintf(['C  Preference for aligned modes: paired p = %s; ' ...
    'shuffle p(diff) = %s'], ...
    formatP(OUT.signrankPConditionalAttentionGreaterColor), ...
    formatP(OUT.permutationPConditionalDifference)));

nexttile(layout, 4);
pairedDistribution(gca, 100 * OUT.attention.bridge, ...
    100 * OUT.color.bridge, OUT.attention.valid & OUT.color.valid, ...
    attentionColor, colorColor);
ylabel('Absolute bridge overlap (% of decoder length^2)');
title(sprintf(['D  Decoder overlap with shared modes: paired p = %s; ' ...
    'shuffle p(diff) = %s'], ...
    formatP(OUT.signrankPBridgeAttentionGreaterColor), ...
    formatP(OUT.permutationPBridgeDifference)));

set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
set(findall(fig, '-property', 'FontSize'), 'FontSize', 11);
axesHandles = findall(fig, 'Type', 'axes');
for axesIndex = 1:numel(axesHandles)
    if isprop(axesHandles(axesIndex), 'Toolbar') && ...
            ~isempty(axesHandles(axesIndex).Toolbar)
        axesHandles(axesIndex).Toolbar.Visible = 'off';
    end
end
sgtitle(layout, sprintf( ...
    '%s subspaces shared with %s and %s, %d-%d ms (first %d CCA dimensions)', ...
    OUT.centerArea, OUT.partnerA, OUT.partnerB, OUT.responseWindow(1), ...
    OUT.responseWindow(2), OUT.numDimensions), ...
    'FontWeight', 'bold', 'FontSize', 15);
end

function pairedDistribution(ax, first, second, valid, firstColor, secondColor)
first = first(valid);
second = second(valid);
n = numel(first);
jitter = linspace(-0.11, 0.11, max(n, 1))';
hold(ax, 'on');
for row = 1:n
    plot(ax, [1 + jitter(row), 2 + jitter(row)], ...
        [first(row), second(row)], '-', 'Color', [0.86 0.86 0.86], ...
        'LineWidth', 0.5);
end
scatter(ax, 1 + jitter, first, 18, firstColor, 'filled', ...
    'MarkerFaceAlpha', 0.55);
scatter(ax, 2 + jitter, second, 18, secondColor, 'filled', ...
    'MarkerFaceAlpha', 0.55);
plot(ax, [0.72 1.28], repmat(median(first), 1, 2), '-', ...
    'Color', firstColor, 'LineWidth', 3);
plot(ax, [1.72 2.28], repmat(median(second), 1, 2), '-', ...
    'Color', secondColor, 'LineWidth', 3);
set(ax, 'XTick', [1 2], 'XTickLabel', {'Attention','Color'}, ...
    'XLim', [0.55 2.45]);
grid(ax, 'on');
end

function textValue = formatP(pValue)
if ~isfinite(pValue)
    textValue = 'n/a';
elseif pValue < 0.001
    textValue = '<0.001';
else
    textValue = sprintf('%.3f', pValue);
end
end
