function OUT = Compare_capsule_noise_attention_groups_N(varargin)
%COMPARE_CAPSULE_NOISE_ATTENTION_GROUPS_N Compare capsule effects by tuning.

p = inputParser;
p.addParameter('NumBootstraps', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 170928, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ITBaseSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "decoder"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itBaseSelection = lower(string(opt.ITBaseSelection));

cfg = config();
if itBaseSelection == "functional"
    itSuffix = '_ITfunctional_N.mat';
    outputSuffix = '_ITfunctional_N';
else
    itSuffix = '_N.mat';
    outputSuffix = '_N';
end
files = struct();
files.significantV1V4 = fullfile(cfg.resultsDir, ...
    ['V1_V4_noise_same_vs_different_capsule_300to500ms_' ...
    'attentionSigP0.05_minTrials20_N.mat']);
files.nonsignificantV1V4 = fullfile(cfg.resultsDir, ...
    ['V1_V4_noise_same_vs_different_capsule_300to500ms_' ...
    'attentionNonSigP0.05_minTrials20_N.mat']);
files.significantIT = fullfile(cfg.resultsDir, ...
    ['V1_V4_IT_noise_same_vs_different_capsule_300to500ms_' ...
    'lowerAttentionSig_ITpositionP0p05_nearest3deg_minTrials20' ...
    itSuffix]);
files.nonsignificantIT = fullfile(cfg.resultsDir, ...
    ['V1_V4_IT_noise_same_vs_different_capsule_300to500ms_' ...
    'lowerAttentionNonSig_ITpositionNonSigP0p05_nearest3deg_' ...
    'minTrials20' itSuffix]);
fileNames = struct2cell(files);
assert(all(cellfun(@isfile, fileNames)), ...
    'A required significant or nonsignificant result file is missing.');

sigV1V4 = load(files.significantV1V4, 'OUT');
nonV1V4 = load(files.nonsignificantV1V4, 'OUT');
sigIT = load(files.significantIT, 'OUT');
nonIT = load(files.nonsignificantIT, 'OUT');
source = cell(2, 3);
source(1, :) = {sigV1V4.OUT, sigIT.OUT.area(1), sigIT.OUT.area(2)};
source(2, :) = {nonV1V4.OUT, nonIT.OUT.area(1), nonIT.OUT.area(2)};
groupName = ["Attention-significant"; "Not significant"];
areaPair = ["V1-V4"; "V1-IT"; "V4-IT"];

analysis = cell(2, 3);
for group = 1:2
    for pair = 1:3
        rng(opt.RandomSeed + 100 * group + pair, 'twister');
        analysis{group, pair} = analyzeResult(source{group, pair}, ...
            opt.NumBootstraps);
    end
end

contrastName = ["Same - different"; "DD - TT"; "DD - different"];
observed = nan(2, 3, 3);
sem = nan(2, 3, 3);
withinP = nan(2, 3, 3);
groupDifferenceP = nan(3, 3);
for pair = 1:3
    for group = 1:2
        observed(group, pair, :) = analysis{group, pair}.observed;
        sem(group, pair, :) = analysis{group, pair}.sem;
        withinP(group, pair, :) = analysis{group, pair}.withinP;
    end
    for contrast = 1:3
        difference = observed(1, pair, contrast) - ...
            observed(2, pair, contrast);
        bootstrapDifference = ...
            analysis{1, pair}.bootstrap(:, contrast) - ...
            analysis{2, pair}.bootstrap(:, contrast);
        groupDifferenceP(pair, contrast) = bootstrapWaldP( ...
            difference, bootstrapDifference);
    end
end

nSigRows = cellfun(@(x) x.nRows, analysis(1, :))';
nSigColumns = cellfun(@(x) x.nColumns, analysis(1, :))';
nNonRows = cellfun(@(x) x.nRows, analysis(2, :))';
nNonColumns = cellfun(@(x) x.nColumns, analysis(2, :))';
nSigSameDifferentPairs = cellfun(@(x) x.nSameDifferentPairs, ...
    analysis(1, :))';
nNonSameDifferentPairs = cellfun(@(x) x.nSameDifferentPairs, ...
    analysis(2, :))';
nSigThreePairs = cellfun(@(x) x.nThreePairs, analysis(1, :))';
nNonThreePairs = cellfun(@(x) x.nThreePairs, analysis(2, :))';
summary = table(areaPair, nSigRows, nSigColumns, nNonRows, nNonColumns, ...
    nSigSameDifferentPairs, nNonSameDifferentPairs, nSigThreePairs, ...
    nNonThreePairs, squeeze(observed(1, :, 1))', ...
    squeeze(withinP(1, :, 1))', squeeze(observed(2, :, 1))', ...
    squeeze(withinP(2, :, 1))', groupDifferenceP(:, 1), ...
    squeeze(observed(1, :, 2))', squeeze(withinP(1, :, 2))', ...
    squeeze(observed(2, :, 2))', squeeze(withinP(2, :, 2))', ...
    groupDifferenceP(:, 2), squeeze(observed(1, :, 3))', ...
    squeeze(withinP(1, :, 3))', squeeze(observed(2, :, 3))', ...
    squeeze(withinP(2, :, 3))', groupDifferenceP(:, 3), ...
    'VariableNames', {'AreaPair', 'NSigArea1', 'NSigArea2', ...
    'NNonSigArea1', 'NNonSigArea2', 'NSigSameDifferentPairs', ...
    'NNonSigSameDifferentPairs', 'NSigThreeConditionPairs', ...
    'NNonSigThreeConditionPairs', 'SigSameMinusDifferentZ', ...
    'PSigSameMinusDifferent', 'NonSigSameMinusDifferentZ', ...
    'PNonSigSameMinusDifferent', 'PGroupDifferenceSameMinusDifferent', ...
    'SigDDMinusTTZ', 'PSigDDMinusTT', 'NonSigDDMinusTTZ', ...
    'PNonSigDDMinusTT', 'PGroupDifferenceDDMinusTT', ...
    'SigDDMinusDifferentZ', 'PSigDDMinusDifferent', ...
    'NonSigDDMinusDifferentZ', 'PNonSigDDMinusDifferent', ...
    'PGroupDifferenceDDMinusDifferent'});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.ITBaseSelection = char(itBaseSelection);
OUT.responseWindow = [300 500];
OUT.areaPair = areaPair;
OUT.groupName = groupName;
OUT.contrastName = contrastName;
OUT.observedFisherZContrast = observed;
OUT.bootstrapSEM = sem;
OUT.withinGroupP = withinP;
OUT.groupDifferenceP = groupDifferenceP;
OUT.analysis = analysis;
OUT.summary = summary;
OUT.sourceFiles = files;
OUT.definition = ['Significant pairs contain significant sites in both ' ...
    'areas; nonsignificant pairs contain p>=0.05 sites in both areas. ' ...
    'Contrasts are differences between mean Fisher-z correlations.'];
OUT.inference = ['Two-sided bootstrap-Wald tests use crossed-site ' ...
    'resampling. Group-difference tests compare independent significant ' ...
    'and nonsignificant bootstrap contrast distributions.'];
OUT.options = opt;

stem = ['Capsule_noise_attention_significant_vs_nonsignificant_' ...
    '300to500ms' char(outputSuffix)];
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
fig = makeFigure(OUT, opt);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    set(fig, 'PaperUnits', 'inches', ...
        'PaperPosition', [0 0 13.2 5.7], 'PaperSize', [13.2 5.7]);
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
disp(summary(:, {'AreaPair', 'SigSameMinusDifferentZ', ...
    'NonSigSameMinusDifferentZ', 'PGroupDifferenceSameMinusDifferent'}));
end

function A = analyzeResult(R, nBootstraps)
rSame = double(R.same.r);
rDifferent = double(R.different.r);
rTT = double(R.sameTarget.r);
rDD = double(R.sameDistractor.r);
sameDifferentEligible = isfinite(rSame) & isfinite(rDifferent);
threeEligible = isfinite(rTT) & isfinite(rDD) & isfinite(rDifferent);
assert(any(sameDifferentEligible(:)) && any(threeEligible(:)), ...
    'An area pair lacks the required condition overlap.');

sameDifferentBootstrap = crossedBootstrapMeans( ...
    {rSame, rDifferent}, sameDifferentEligible, nBootstraps);
threeBootstrap = crossedBootstrapMeans( ...
    {rTT, rDD, rDifferent}, threeEligible, nBootstraps);
zSame = safeAtanh(rSame(sameDifferentEligible));
zDifferent = safeAtanh(rDifferent(sameDifferentEligible));
zTT = safeAtanh(rTT(threeEligible));
zDD = safeAtanh(rDD(threeEligible));

observed = [mean(zSame - zDifferent), mean(zDD - zTT), ...
    mean(zDD - safeAtanh(rDifferent(threeEligible)))];
bootstrap = [sameDifferentBootstrap(:, 1) - ...
    sameDifferentBootstrap(:, 2), ...
    threeBootstrap(:, 2) - threeBootstrap(:, 1), ...
    threeBootstrap(:, 2) - threeBootstrap(:, 3)];
sem = std(bootstrap, 0, 1);
withinP = nan(1, 3);
for contrast = 1:3
    withinP(contrast) = bootstrapWaldP(observed(contrast), ...
        bootstrap(:, contrast));
end

A = struct();
A.nRows = size(rSame, 1);
A.nColumns = size(rSame, 2);
A.nSameDifferentPairs = nnz(sameDifferentEligible);
A.nThreePairs = nnz(threeEligible);
A.observed = observed;
A.sem = sem;
A.withinP = withinP;
A.bootstrap = bootstrap;
end

function bootstrap = crossedBootstrapMeans(r, eligible, nBootstraps)
[nRows, nColumns] = size(eligible);
z = cellfun(@safeAtanh, r, 'UniformOutput', false);
bootstrap = nan(nBootstraps, numel(r));
for sample = 1:nBootstraps
    rowCount = accumarray(randi(nRows, nRows, 1), 1, [nRows 1]);
    columnCount = accumarray(randi(nColumns, nColumns, 1), 1, ...
        [nColumns 1]);
    weight = rowCount * columnCount';
    use = eligible & weight > 0;
    for category = 1:numel(r)
        bootstrap(sample, category) = weightedMean( ...
            z{category}(use), weight(use));
    end
end
end

function value = weightedMean(x, weight)
value = sum(x .* weight) / sum(weight);
end

function p = bootstrapWaldP(observedDifference, bootstrapDifferences)
standardError = std(bootstrapDifferences, 0, 1);
if standardError == 0
    p = double(observedDifference == 0);
else
    p = erfc(abs(observedDifference / standardError) / sqrt(2));
end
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
    'Position', [60 80 1740 710]);
sigColor = [0.82 0.18 0.12];
nonColor = [0.48 0.50 0.52];
groupX = 1:3;
offset = [-0.18 0.18];
axesHandle = gobjects(1, 3);
panelPosition = [0.055 0.15 0.275 0.68; ...
    0.365 0.15 0.275 0.68; 0.675 0.15 0.275 0.68];
for contrast = 1:3
    ax = subplot(1, 3, contrast);
    set(ax, 'Position', panelPosition(contrast, :));
    axesHandle(contrast) = ax;
    hold(ax, 'on');
    values = squeeze(OUT.observedFisherZContrast(:, :, contrast))';
    errors = squeeze(OUT.bootstrapSEM(:, :, contrast))';
    handles = gobjects(1, 2);
    for group = 1:2
        x = groupX + offset(group);
        color = sigColor;
        if group == 2
            color = nonColor;
        end
        handles(group) = bar(ax, x, values(:, group), 0.32, ...
            'FaceColor', color, 'EdgeColor', 'none');
        errorbar(ax, x, values(:, group), errors(:, group), ...
            errors(:, group), 'k', 'LineStyle', 'none', ...
            'LineWidth', 1.2, 'CapSize', 7);
    end
    plot(ax, [0.5 3.5], [0 0], ':', 'Color', [0.3 0.3 0.3], ...
        'HandleVisibility', 'off');
    set(ax, 'XTick', groupX, 'XTickLabel', cellstr(OUT.areaPair));
    ylabel(ax, 'Difference in mean Fisher z');
    title(ax, char(OUT.contrastName(contrast)));
    styleAxes(ax);
    if contrast == 1
        legend(ax, handles, cellstr(OUT.groupName), 'Location', ...
            'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
    end
end

allLow = OUT.observedFisherZContrast - OUT.bootstrapSEM;
allHigh = OUT.observedFisherZContrast + OUT.bootstrapSEM;
yMin = min([0; allLow(:)]) - 0.018;
yRange = max(allHigh(:)) - yMin;
bracketStep = max(0.009, 0.075 * yRange);
yMax = max(allHigh(:)) + 2.5 * bracketStep;
for contrast = 1:3
    ax = axesHandle(contrast);
    ylim(ax, [yMin yMax]);
    values = squeeze(OUT.observedFisherZContrast(:, :, contrast))';
    errors = squeeze(OUT.bootstrapSEM(:, :, contrast))';
    for pair = 1:3
        y = max(values(pair, :) + errors(pair, :)) + ...
            0.55 * bracketStep;
        addPBracket(ax, groupX(pair) + offset, y, ...
            OUT.groupDifferenceP(pair, contrast), 0.18 * bracketStep);
    end
end

annotation(fig, 'textbox', [0.02 0.952 0.96 0.035], ...
    'String', ['Nilson capsule-conditioned residual noise correlations: ' ...
    'attention-significant versus nonsignificant site pairs'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 13.5, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.03 0.012 0.94 0.042], ...
    'String', ['Error bars: crossed-site bootstrap SEM. Brackets test the ' ...
    'difference between site groups (two-sided bootstrap-Wald, ' ...
    'uncorrected). IT parent population: ' ...
    strrep(OUT.ITBaseSelection, '_', ' ') '.'], ...
    'HorizontalAlignment', 'center', ...
    'EdgeColor', 'none', 'FontSize', 9, 'Color', [0.25 0.25 0.25]);
end

function addPBracket(ax, x, y, p, capHeight)
color = [0.35 0.35 0.35];
fontWeight = 'normal';
if p < 0.05
    color = [0.72 0.08 0.08];
    fontWeight = 'bold';
end
plot(ax, [x(1) x(1) x(2) x(2)], ...
    [y - capHeight y y y - capHeight], '-', 'Color', color, ...
    'LineWidth', 1, 'HandleVisibility', 'off');
text(ax, mean(x), y + 0.12 * capHeight, formatPValue(p), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
    'Color', color, 'FontSize', 8.5, 'FontWeight', fontWeight);
end

function label = formatPValue(p)
if p < 0.001
    label = 'p<0.001';
else
    label = sprintf('p=%.3f', p);
end
end

function styleAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 11.5, ...
    'LineWidth', 1, 'YGrid', 'on', 'GridAlpha', 0.12, 'Layer', 'top', ...
    'XLim', [0.5 3.5]);
end
