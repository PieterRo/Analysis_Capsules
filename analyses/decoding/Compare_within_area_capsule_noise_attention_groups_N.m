function OUT = Compare_within_area_capsule_noise_attention_groups_N(varargin)
%COMPARE_WITHIN_AREA_CAPSULE_NOISE_ATTENTION_GROUPS_N Compare tuning groups.
%
% Compares capsule-configuration sensitivity of within-area residual noise
% correlations for unique V1-V1 and V4-V4 site pairs. Both sites in a pair
% are either attention-significant or attention-nonsignificant.

p = inputParser;
p.addParameter('AttentionAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('MinTrialsPerCondition', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 5 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
sigStem = sprintf(['Within_area_capsule_noise_V1_V4_300to500ms_' ...
    'attentionSigP%g_minTrials%d_N'], opt.AttentionAlpha, ...
    opt.MinTrialsPerCondition);
nonStem = sprintf(['Within_area_capsule_noise_V1_V4_300to500ms_' ...
    'attentionNonSigP%g_minTrials%d_N'], opt.AttentionAlpha, ...
    opt.MinTrialsPerCondition);
sigFile = fullfile(cfg.resultsDir, [sigStem '.mat']);
nonFile = fullfile(cfg.resultsDir, [nonStem '.mat']);
assert(isfile(sigFile) && isfile(nonFile), ...
    'Run Compare_within_area_capsule_noise_N for both attention groups first.');

sigData = load(sigFile, 'OUT');
nonData = load(nonFile, 'OUT');
sig = sigData.OUT;
non = nonData.OUT;
assert(numel(sig.area) == 2 && numel(non.area) == 2, ...
    'Expected V1-V1 and V4-V4 source results.');
areaPair = string({sig.area.pairName})';
assert(isequal(areaPair, string({non.area.pairName})'), ...
    'Significant and nonsignificant results have different area order.');

groupName = ["Attention-significant"; "Not significant"];
contrastName = ["Same - different"; "DD - TT"; "DD - different"];
source = {sig, non};
analysis = cell(2, 2);
observed = nan(2, 2, 3);
sem = nan(2, 2, 3);
withinP = nan(2, 2, 3);
groupDifferenceP = nan(2, 3);

for group = 1:2
    for areaIndex = 1:2
        analysis{group, areaIndex} = analyzeArea( ...
            source{group}.area(areaIndex));
        observed(group, areaIndex, :) = ...
            analysis{group, areaIndex}.observed;
        sem(group, areaIndex, :) = analysis{group, areaIndex}.sem;
        withinP(group, areaIndex, :) = analysis{group, areaIndex}.withinP;
    end
end

for areaIndex = 1:2
    assert(isempty(intersect(analysis{1, areaIndex}.sites, ...
        analysis{2, areaIndex}.sites)), ...
        '%s significant and nonsignificant site sets overlap.', ...
        areaPair(areaIndex));
    for contrast = 1:3
        difference = observed(1, areaIndex, contrast) - ...
            observed(2, areaIndex, contrast);
        sigBootstrap = analysis{1, areaIndex}.bootstrap(:, contrast);
        nonBootstrap = analysis{2, areaIndex}.bootstrap(:, contrast);
        assert(numel(sigBootstrap) == numel(nonBootstrap), ...
            'Source bootstrap counts differ for %s.', areaPair(areaIndex));
        groupDifferenceP(areaIndex, contrast) = bootstrapWaldP( ...
            difference, sigBootstrap - nonBootstrap);
    end
end

summary = makeSummary(areaPair, analysis, observed, withinP, ...
    groupDifferenceP);

OUT = struct();
OUT.monkey = 'Mr Nilson';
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
OUT.sourceFiles = {sigFile, nonFile};
OUT.definition = ['Significant pairs contain two sites with p<0.05 and ' ...
    'T>D; nonsignificant pairs contain two sites with p>=0.05. Contrasts ' ...
    'are differences between mean pairwise Fisher-z correlations.'];
OUT.inference = ['Source analyses use one within-area site bootstrap over ' ...
    'unique unordered non-self pairs. Group-difference tests compare the ' ...
    'independent significant and nonsignificant bootstrap contrasts.'];
OUT.options = opt;

stem = sprintf(['Within_area_capsule_noise_attention_significant_vs_' ...
    'nonsignificant_300to500ms_minTrials%d_N'], ...
    opt.MinTrialsPerCondition);
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

fig = makeFigure(OUT, opt);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    set(fig, 'PaperUnits', 'inches', ...
        'PaperPosition', [0 0 12.8 5.7], 'PaperSize', [12.8 5.7]);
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
disp(summary);
end

function A = analyzeArea(R)
rSame = double(R.same.r);
rDifferent = double(R.different.r);
rTT = double(R.targetTarget.r);
rDD = double(R.distractorDistractor.r);
sameDifferentEligible = logical(R.sameDifferentEligible);
threeEligible = logical(R.threeConditionEligible);
assert(any(sameDifferentEligible(:)) && any(threeEligible(:)), ...
    '%s lacks the required condition overlap.', R.pairName);

observed = [ ...
    mean(safeAtanh(rSame(sameDifferentEligible)) - ...
    safeAtanh(rDifferent(sameDifferentEligible))), ...
    mean(safeAtanh(rDD(threeEligible)) - safeAtanh(rTT(threeEligible))), ...
    mean(safeAtanh(rDD(threeEligible)) - ...
    safeAtanh(rDifferent(threeEligible)))];
bootstrap = [ ...
    R.bootstrapSameDifferentFisherZ(:, 1) - ...
    R.bootstrapSameDifferentFisherZ(:, 2), ...
    R.bootstrapThreeConditionFisherZ(:, 2) - ...
    R.bootstrapThreeConditionFisherZ(:, 1), ...
    R.bootstrapThreeConditionFisherZ(:, 2) - ...
    R.bootstrapThreeConditionFisherZ(:, 3)];
sem = std(bootstrap, 0, 1);
withinP = nan(1, 3);
for contrast = 1:3
    withinP(contrast) = bootstrapWaldP(observed(contrast), ...
        bootstrap(:, contrast));
end

A = struct();
A.sites = double(R.sites(:));
A.nSites = numel(A.sites);
A.nSameDifferentPairs = nnz(sameDifferentEligible);
A.nThreePairs = nnz(threeEligible);
A.observed = observed;
A.sem = sem;
A.withinP = withinP;
A.bootstrap = bootstrap;
end

function summary = makeSummary(areaPair, analysis, observed, withinP, groupP)
nSigSites = cellfun(@(x) x.nSites, analysis(1, :))';
nNonSites = cellfun(@(x) x.nSites, analysis(2, :))';
nSigSameDifferentPairs = cellfun( ...
    @(x) x.nSameDifferentPairs, analysis(1, :))';
nNonSameDifferentPairs = cellfun( ...
    @(x) x.nSameDifferentPairs, analysis(2, :))';
nSigThreePairs = cellfun(@(x) x.nThreePairs, analysis(1, :))';
nNonThreePairs = cellfun(@(x) x.nThreePairs, analysis(2, :))';

summary = table(areaPair, nSigSites, nNonSites, ...
    nSigSameDifferentPairs, nNonSameDifferentPairs, ...
    nSigThreePairs, nNonThreePairs, ...
    squeeze(observed(1, :, 1))', squeeze(withinP(1, :, 1))', ...
    squeeze(observed(2, :, 1))', squeeze(withinP(2, :, 1))', ...
    groupP(:, 1), squeeze(observed(1, :, 2))', ...
    squeeze(withinP(1, :, 2))', squeeze(observed(2, :, 2))', ...
    squeeze(withinP(2, :, 2))', groupP(:, 2), ...
    squeeze(observed(1, :, 3))', squeeze(withinP(1, :, 3))', ...
    squeeze(observed(2, :, 3))', squeeze(withinP(2, :, 3))', ...
    groupP(:, 3), 'VariableNames', {'AreaPair', 'NSigSites', ...
    'NNonSigSites', 'NSigSameDifferentPairs', ...
    'NNonSigSameDifferentPairs', 'NSigThreeConditionPairs', ...
    'NNonSigThreeConditionPairs', 'SigSameMinusDifferentZ', ...
    'PSigSameMinusDifferent', 'NonSigSameMinusDifferentZ', ...
    'PNonSigSameMinusDifferent', 'PGroupDifferenceSameMinusDifferent', ...
    'SigDDMinusTTZ', 'PSigDDMinusTT', 'NonSigDDMinusTTZ', ...
    'PNonSigDDMinusTT', 'PGroupDifferenceDDMinusTT', ...
    'SigDDMinusDifferentZ', 'PSigDDMinusDifferent', ...
    'NonSigDDMinusDifferentZ', 'PNonSigDDMinusDifferent', ...
    'PGroupDifferenceDDMinusDifferent'});
end

function p = bootstrapWaldP(observedDifference, bootstrapDifferences)
bootstrapDifferences = bootstrapDifferences(isfinite(bootstrapDifferences));
standardError = std(bootstrapDifferences, 0);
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
groupX = 1:2;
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
    plot(ax, [0.5 2.5], [0 0], ':', 'Color', [0.3 0.3 0.3], ...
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
    for areaIndex = 1:2
        y = max(values(areaIndex, :) + errors(areaIndex, :)) + ...
            0.55 * bracketStep;
        addPBracket(ax, groupX(areaIndex) + offset, y, ...
            OUT.groupDifferenceP(areaIndex, contrast), ...
            0.18 * bracketStep);
    end
end

annotation(fig, 'textbox', [0.02 0.952 0.96 0.035], ...
    'String', ['Nilson within-area capsule-conditioned residual noise ' ...
    'correlations: attention-significant versus nonsignificant pairs'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 13.5, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.03 0.012 0.94 0.042], ...
    'String', sprintf(['Unique unordered non-self pairs; minimum %d trials ' ...
    'per condition. Error bars: within-area site-bootstrap SEM. Brackets ' ...
    'test the difference between site groups (two-sided bootstrap-Wald, ' ...
    'uncorrected).'], opt.MinTrialsPerCondition), ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 9, 'Color', [0.25 0.25 0.25]);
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
    'XLim', [0.5 2.5]);
end
