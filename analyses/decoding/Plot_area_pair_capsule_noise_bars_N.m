function OUT = Plot_area_pair_capsule_noise_bars_N(varargin)
%PLOT_AREA_PAIR_CAPSULE_NOISE_BARS_N Summarize capsule-conditioned coupling.

p = inputParser;
p.addParameter('NumBootstraps', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 170926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ITBaseSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "decoder"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itBaseSelection = lower(string(opt.ITBaseSelection));

cfg = config();
v1v4File = fullfile(cfg.resultsDir, ...
    ['V1_V4_noise_same_vs_different_capsule_300to500ms_' ...
    'attentionSigP0.05_minTrials20_N.mat']);
lowerITStem = ['V1_V4_IT_noise_same_vs_different_capsule_300to500ms_' ...
    'lowerAttentionSig_ITpositionP0p05_nearest3deg_minTrials20_N'];
if itBaseSelection == "functional"
    lowerITStem = [lowerITStem(1:end-2) '_ITfunctional_N'];
end
lowerITFile = fullfile(cfg.resultsDir, [lowerITStem '.mat']);
assert(isfile(v1v4File) && isfile(lowerITFile), ...
    'Required capsule-conditioned noise-correlation results are missing.');
v1v4Data = load(v1v4File, 'OUT');
lowerITData = load(lowerITFile, 'OUT');

source = {v1v4Data.OUT, lowerITData.OUT.area(1), ...
    lowerITData.OUT.area(2)};
areaPair = ["V1-V4"; "V1-IT"; "V4-IT"];
resultCell = cell(3, 1);
for pair = 1:3
    R = source{pair};
    resultCell{pair} = summarizePair(R, opt, opt.RandomSeed + pair);
    fprintf(['%s: same/different N=%d, r %.4f/%.4f; ' ...
        'TT/DD/different N=%d, r %.4f/%.4f/%.4f.\n'], ...
        char(areaPair(pair)), resultCell{pair}.nSameDifferentPairs, ...
        resultCell{pair}.sameDifferentR, ...
        resultCell{pair}.nThreeConditionPairs, ...
        resultCell{pair}.threeConditionR);
end
result = vertcat(resultCell{:});

sameDifferentR = vertcat(result.sameDifferentR);
sameDifferentSEM = vertcat(result.sameDifferentSEM);
sameDifferentCILow = vertcat(result.sameDifferentCILow);
sameDifferentCIHigh = vertcat(result.sameDifferentCIHigh);
threeConditionR = vertcat(result.threeConditionR);
threeConditionSEM = vertcat(result.threeConditionSEM);
threeConditionCILow = vertcat(result.threeConditionCILow);
threeConditionCIHigh = vertcat(result.threeConditionCIHigh);
nSameDifferentPairs = [result.nSameDifferentPairs]';
nThreeConditionPairs = [result.nThreeConditionPairs]';
sameDifferentP = [result.sameMinusDifferentP]';
threeConditionP = vertcat(result.threeConditionP);

summary = table(areaPair, nSameDifferentPairs, ...
    sameDifferentR(:, 1), sameDifferentSEM(:, 1), ...
    sameDifferentCILow(:, 1), sameDifferentCIHigh(:, 1), ...
    sameDifferentR(:, 2), sameDifferentSEM(:, 2), ...
    sameDifferentCILow(:, 2), sameDifferentCIHigh(:, 2), ...
    nThreeConditionPairs, threeConditionR(:, 1), threeConditionSEM(:, 1), ...
    threeConditionCILow(:, 1), threeConditionCIHigh(:, 1), ...
    threeConditionR(:, 2), threeConditionSEM(:, 2), ...
    threeConditionCILow(:, 2), threeConditionCIHigh(:, 2), ...
    threeConditionR(:, 3), threeConditionSEM(:, 3), ...
    threeConditionCILow(:, 3), threeConditionCIHigh(:, 3), ...
    sameDifferentP, threeConditionP(:, 1), threeConditionP(:, 2), ...
    threeConditionP(:, 3), ...
    'VariableNames', {'AreaPair', 'NSameDifferentPairs', 'RSame', 'RSameSEM', ...
    'RSameCILow', 'RSameCIHigh', 'RDifferent', 'RDifferentSEM', ...
    'RDifferentCILow', 'RDifferentCIHigh', 'NThreeConditionPairs', ...
    'RTT', 'RTTSEM', 'RTTCILow', 'RTTCIHigh', 'RDD', 'RDDSEM', ...
    'RDDCILow', 'RDDCIHigh', 'RDifferentMatched', ...
    'RDifferentMatchedSEM', 'RDifferentMatchedCILow', ...
    'RDifferentMatchedCIHigh', 'PSameVsDifferent', 'PTTVsDD', ...
    'PTTVsDifferent', 'PDDVsDifferent'});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.minimumTrialsPerCondition = 20;
OUT.ITBaseSelection = char(itBaseSelection);
OUT.sourceFiles = {v1v4File, lowerITFile};
OUT.areaPair = areaPair;
OUT.result = result;
OUT.summary = summary;
OUT.definition = ['Bars are back-transformed means of pairwise Fisher-z ' ...
    'correlations. The left panel requires valid same and different ' ...
    'conditions. The right panel uses the common subset valid for TT, DD, ' ...
    'and different conditions.'];
OUT.inference = ['Error bars are bootstrap SEMs from independent resampling ' ...
    'of the two site sets in each area pair. P-values are two-sided ' ...
    'bootstrap-Wald tests in Fisher-z space and are uncorrected.'];

stem = 'Capsule_noise_correlation_bars_V1_V4_IT_300to500ms_SEM_pvalues_N';
if itBaseSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
fig = makeFigure(OUT, opt);

if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    set(fig, 'PaperUnits', 'inches', ...
        'PaperPosition', [0 0 11.5 5.8], 'PaperSize', [11.5 5.8]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.summaryFile, OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
end

function S = summarizePair(R, opt, randomSeed)
rSame = double(R.same.r);
rDifferent = double(R.different.r);
rTT = double(R.sameTarget.r);
rDD = double(R.sameDistractor.r);

sameDifferentEligible = isfinite(rSame) & isfinite(rDifferent);
threeEligible = isfinite(rTT) & isfinite(rDD) & isfinite(rDifferent);
assert(any(sameDifferentEligible(:)) && any(threeEligible(:)), ...
    'An area pair lacks the required condition overlap.');

rng(randomSeed, 'twister');
sameDifferentBootstrap = crossedBootstrapMeans( ...
    {rSame, rDifferent}, sameDifferentEligible, opt.NumBootstraps);
threeBootstrap = crossedBootstrapMeans( ...
    {rTT, rDD, rDifferent}, threeEligible, opt.NumBootstraps);

S = struct();
S.nRows = size(rSame, 1);
S.nColumns = size(rSame, 2);
S.nSameDifferentPairs = nnz(sameDifferentEligible);
S.sameDifferentR = categoryMeans({rSame, rDifferent}, ...
    sameDifferentEligible);
S.sameDifferentSEM = bootstrapSEM(sameDifferentBootstrap);
[S.sameDifferentCILow, S.sameDifferentCIHigh] = ...
    bootstrapIntervals(sameDifferentBootstrap);
S.sameMinusDifferentFisherZ = mean( ...
    safeAtanh(rSame(sameDifferentEligible)) - ...
    safeAtanh(rDifferent(sameDifferentEligible)));
S.sameMinusDifferentFisherZCI = percentile( ...
    sameDifferentBootstrap(:, 1) - sameDifferentBootstrap(:, 2), ...
    [2.5 97.5]);
S.sameMinusDifferentP = bootstrapWaldP( ...
    S.sameMinusDifferentFisherZ, ...
    sameDifferentBootstrap(:, 1) - sameDifferentBootstrap(:, 2));

S.nThreeConditionPairs = nnz(threeEligible);
S.threeConditionR = categoryMeans({rTT, rDD, rDifferent}, ...
    threeEligible);
S.threeConditionSEM = bootstrapSEM(threeBootstrap);
[S.threeConditionCILow, S.threeConditionCIHigh] = ...
    bootstrapIntervals(threeBootstrap);
S.TTMinusDifferentFisherZ = mean( ...
    safeAtanh(rTT(threeEligible)) - ...
    safeAtanh(rDifferent(threeEligible)));
S.DDMinusDifferentFisherZ = mean( ...
    safeAtanh(rDD(threeEligible)) - ...
    safeAtanh(rDifferent(threeEligible)));
S.TTMinusDDFisherZ = mean( ...
    safeAtanh(rTT(threeEligible)) - safeAtanh(rDD(threeEligible)));
S.TTMinusDifferentFisherZCI = percentile( ...
    threeBootstrap(:, 1) - threeBootstrap(:, 3), [2.5 97.5]);
S.DDMinusDifferentFisherZCI = percentile( ...
    threeBootstrap(:, 2) - threeBootstrap(:, 3), [2.5 97.5]);
S.threeConditionP = [ ...
    bootstrapWaldP(S.TTMinusDDFisherZ, ...
    threeBootstrap(:, 1) - threeBootstrap(:, 2)), ...
    bootstrapWaldP(S.TTMinusDifferentFisherZ, ...
    threeBootstrap(:, 1) - threeBootstrap(:, 3)), ...
    bootstrapWaldP(S.DDMinusDifferentFisherZ, ...
    threeBootstrap(:, 2) - threeBootstrap(:, 3))];
end

function means = categoryMeans(r, eligible)
means = nan(1, numel(r));
for category = 1:numel(r)
    z = safeAtanh(r{category});
    means(category) = tanh(mean(z(eligible)));
end
end

function bootstrap = crossedBootstrapMeans(r, eligible, nBootstraps)
[nRows, nColumns] = size(eligible);
nCategories = numel(r);
z = cellfun(@safeAtanh, r, 'UniformOutput', false);
bootstrap = nan(nBootstraps, nCategories);
for sample = 1:nBootstraps
    rowCount = accumarray(randi(nRows, nRows, 1), 1, [nRows 1]);
    columnCount = accumarray(randi(nColumns, nColumns, 1), 1, ...
        [nColumns 1]);
    weight = rowCount * columnCount';
    use = eligible & weight > 0;
    for category = 1:nCategories
        bootstrap(sample, category) = weightedMean( ...
            z{category}(use), weight(use));
    end
end
end

function [low, high] = bootstrapIntervals(bootstrapZ)
nCategories = size(bootstrapZ, 2);
low = nan(1, nCategories);
high = nan(1, nCategories);
for category = 1:nCategories
    interval = percentile(tanh(bootstrapZ(:, category)), [2.5 97.5]);
    low(category) = interval(1);
    high(category) = interval(2);
end
end

function sem = bootstrapSEM(bootstrapZ)
sem = std(tanh(bootstrapZ), 0, 1);
end

function p = bootstrapWaldP(observedDifference, bootstrapDifferences)
standardError = std(bootstrapDifferences, 0, 1);
if standardError == 0
    p = double(observedDifference == 0);
else
    p = erfc(abs(observedDifference / standardError) / sqrt(2));
end
end

function value = weightedMean(x, weight)
value = sum(x .* weight) / sum(weight);
end

function z = safeAtanh(r)
limit = 1 - 1e-12;
z = atanh(min(limit, max(-limit, r)));
z(~isfinite(r)) = NaN;
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [80 80 1500 720]);
sameColor = [0.84 0.25 0.12];
ttColor = [0.82 0.18 0.12];
ddColor = [0.93 0.57 0.12];
differentColor = [0.10 0.39 0.70];
groupX = 1:3;

ax1 = subplot(1, 2, 1);
hold(ax1, 'on');
sameDifferentValues = vertcat(OUT.result.sameDifferentR);
sameDifferentSEM = vertcat(OUT.result.sameDifferentSEM);
offset = [-0.18 0.18];
colors = {sameColor, differentColor};
handles = gobjects(1, 2);
for category = 1:2
    x = groupX + offset(category);
    handles(category) = bar(ax1, x, sameDifferentValues(:, category), 0.32, ...
        'FaceColor', colors{category}, 'EdgeColor', 'none');
    errorbar(ax1, x, sameDifferentValues(:, category), ...
        sameDifferentSEM(:, category), sameDifferentSEM(:, category), 'k', ...
        'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 7);
end
set(ax1, 'XTick', groupX, 'XTickLabel', pairLabels(OUT, false));
ylabel(ax1, 'Mean noise correlation, r');
title(ax1, 'Same versus different capsule');
legend(ax1, handles, {'Same capsule', 'Different capsules'}, ...
    'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
styleAxes(ax1);

ax2 = subplot(1, 2, 2);
hold(ax2, 'on');
threeConditionValues = vertcat(OUT.result.threeConditionR);
threeConditionSEM = vertcat(OUT.result.threeConditionSEM);
offset = [-0.26 0 0.26];
colors = {ttColor, ddColor, differentColor};
handles = gobjects(1, 3);
for category = 1:3
    x = groupX + offset(category);
    handles(category) = bar(ax2, x, threeConditionValues(:, category), 0.24, ...
        'FaceColor', colors{category}, 'EdgeColor', 'none');
    errorbar(ax2, x, threeConditionValues(:, category), ...
        threeConditionSEM(:, category), threeConditionSEM(:, category), 'k', ...
        'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 7);
end
set(ax2, 'XTick', groupX, 'XTickLabel', pairLabels(OUT, true));
ylabel(ax2, 'Mean noise correlation, r');
title(ax2, 'Target-target, distractor-distractor, and different');
legend(ax2, handles, {'TT', 'DD', 'Different'}, ...
    'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
styleAxes(ax2);

yMin = min([0; sameDifferentValues(:) - sameDifferentSEM(:); ...
    threeConditionValues(:) - threeConditionSEM(:)]) - 0.015;
yRange = max([sameDifferentValues(:) + sameDifferentSEM(:); ...
    threeConditionValues(:) + threeConditionSEM(:)]) - yMin;
bracketStep = max(0.010, 0.075 * yRange);
leftBracketY = max(sameDifferentValues + sameDifferentSEM, [], 2) + ...
    0.45 * bracketStep;
rightBaseY = max(threeConditionValues + threeConditionSEM, [], 2) + ...
    0.45 * bracketStep;
yMax = max([leftBracketY; rightBaseY + 2 * bracketStep]) + ...
    1.25 * bracketStep;
ylim(ax1, [yMin yMax]);
ylim(ax2, [yMin yMax]);
plot(ax1, xlim(ax1), [0 0], ':', 'Color', [0.35 0.35 0.35], ...
    'HandleVisibility', 'off');
plot(ax2, xlim(ax2), [0 0], ':', 'Color', [0.35 0.35 0.35], ...
    'HandleVisibility', 'off');

for pair = 1:3
    addPBracket(ax1, groupX(pair) + [-0.18 0.18], ...
        leftBracketY(pair), OUT.result(pair).sameMinusDifferentP, ...
        0.18 * bracketStep);
    p = OUT.result(pair).threeConditionP;
    addPBracket(ax2, groupX(pair) + [-0.26 0], rightBaseY(pair), ...
        p(1), 0.18 * bracketStep);
    addPBracket(ax2, groupX(pair) + [0 0.26], ...
        rightBaseY(pair) + bracketStep, p(3), 0.18 * bracketStep);
    addPBracket(ax2, groupX(pair) + [-0.26 0.26], ...
        rightBaseY(pair) + 2 * bracketStep, p(2), 0.18 * bracketStep);
end

annotation(fig, 'textbox', [0.02 0.935 0.96 0.05], ...
    'String', ['Nilson capsule-conditioned residual noise correlations, ' ...
    '300-500 ms'], 'HorizontalAlignment', 'center', ...
    'EdgeColor', 'none', 'FontSize', 15, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.04 0.018 0.92 0.04], ...
    'String', ['Error bars: crossed-site bootstrap SEM. Two-sided ' ...
    'bootstrap-Wald p-values, uncorrected (red bold: p<0.05). ' ...
    'Minimum 20 trials per condition.'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 8.8, 'Color', [0.25 0.25 0.25]);
end

function addPBracket(ax, x, y, p, capHeight)
if p < 0.05
    color = [0.72 0.08 0.08];
    fontWeight = 'bold';
else
    color = [0.35 0.35 0.35];
    fontWeight = 'normal';
end
plot(ax, [x(1) x(1) x(2) x(2)], ...
    [y - capHeight y y y - capHeight], '-', 'Color', color, ...
    'LineWidth', 1, 'HandleVisibility', 'off');
text(ax, mean(x), y + 0.12 * capHeight, formatPValue(p), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
    'Color', color, 'FontSize', 8.2, 'FontWeight', fontWeight);
end

function label = formatPValue(p)
if p < 0.001
    label = 'p<0.001';
else
    label = sprintf('p=%.3f', p);
end
end

function labels = pairLabels(OUT, useThree)
labels = cell(numel(OUT.areaPair), 1);
for pair = 1:numel(OUT.areaPair)
    if useThree
        n = OUT.result(pair).nThreeConditionPairs;
    else
        n = OUT.result(pair).nSameDifferentPairs;
    end
    labels{pair} = sprintf('%s (N=%d)', char(OUT.areaPair(pair)), n);
end
end

function styleAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 11.5, ...
    'LineWidth', 1, 'YGrid', 'on', 'GridAlpha', 0.12, 'Layer', 'top', ...
    'XLim', [0.5 3.5]);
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
