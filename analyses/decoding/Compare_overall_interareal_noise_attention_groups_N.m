function OUT = Compare_overall_interareal_noise_attention_groups_N(varargin)
%COMPARE_OVERALL_INTERAREAL_NOISE_ATTENTION_GROUPS_N SNR-matched groups.

% Compares overall 300-500 ms interareal residual noise correlations for
% pairs in which both sites show significant attentional modulation versus
% pairs in which neither site does. Sites are matched one-to-one on visual
% responsiveness within each area before constructing interareal pairs.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('SNRCaliperSD', 0.25, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('NumBootstraps', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 170930, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
if itSelection == "functional"
    noiseName = 'Trial_noise_coupling_V1_V4_ITfunctional_N.mat';
    itResponseName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_N.mat'];
    outputSuffix = '_ITfunctional_N';
else
    noiseName = 'Trial_noise_coupling_V1_V4_IT_N.mat';
    itResponseName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat'];
    outputSuffix = '_N';
end
noiseData = load(fullfile(cfg.repoRoot, 'results', noiseName), 'OUT');
N = noiseData.OUT;
assert(isequal(double(N.windowSampled(2, :)), [300 499]), ...
    'Expected exact-stimulus residuals from 300-499 ms.');

v1Attention = load(fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_3bin_timeIdx3.mat'), 'OUT');
v4Attention = load(fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_V4_N_3bin_timeIdx3.mat'), 'OUT');
v1Response = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_V1_proof_margin0deg_minSites20_quartetCentered_N.mat'), ...
    'OUT');
v4Response = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_V4_fullFisher_minSites20_quartetCentered_N.mat'), ...
    'OUT');
itResponse = load(fullfile(cfg.resultsDir, itResponseName), 'OUT');

areaName = ["V1"; "V4"; "IT"];
areaSites = N.areaSites;
areaPosition = N.areaPosition;
nAreas = numel(areaName);
attentionP = cell(nAreas, 1);
visualScore = cell(nAreas, 1);
isSignificant = cell(nAreas, 1);
isNonsignificant = cell(nAreas, 1);

localV1 = double(areaSites{1}(:));
attentionP{1} = double(v1Attention.OUT.pValueTD(localV1));
visualScore{1} = double(v1Response.OUT.bestSNR(localV1));
isSignificant{1} = isfinite(attentionP{1}) & attentionP{1} < opt.Alpha;
isNonsignificant{1} = isfinite(attentionP{1}) & ...
    attentionP{1} >= opt.Alpha;

localV4 = double(areaSites{2}(:)) - 512;
attentionP{2} = double(v4Attention.OUT.pValueTD(localV4));
visualScore{2} = double(v4Response.OUT.bestSNR(localV4));
isSignificant{2} = isfinite(attentionP{2}) & attentionP{2} < opt.Alpha;
isNonsignificant{2} = isfinite(attentionP{2}) & ...
    attentionP{2} >= opt.Alpha;

itSites = double(areaSites{3}(:));
[foundResponse, responseRow] = ismember(itSites, ...
    double(itResponse.OUT.IT.siteIndexGlobal(:)));
assert(all(foundResponse), ...
    'An IT noise site is absent from the responsiveness data.');
visualScore{3} = double(itResponse.OUT.IT.visualResponseScore(responseRow));
if itSelection == "functional"
    functionalSelection = IT_functional_inclusion_N();
    attentionModel = load(fullfile(cfg.matDir, ...
        'Attention_TargetSide_DistanceControl_IT_N.mat'), 'OUT');
    attentionModel = attentionModel.OUT;
    [foundAttention, attentionRow] = ismember(itSites, ...
        double(attentionModel.RFrange(:)));
    assert(all(foundAttention), ...
        'A functional IT site is absent from the attention model.');
    directionP = double(attentionModel.ctrlPLate(attentionRow));
    distanceP = double(attentionModel.distGivenDirPLate(attentionRow));
    attentionP{3} = [directionP, distanceP];
    [foundFunctional, functionalRow] = ismember(itSites, ...
        double(functionalSelection.siteIndexGlobal(:)));
    assert(all(foundFunctional) && ...
        all(functionalSelection.included(functionalRow)), ...
        'The trial-noise IT sites do not match the functional selection.');
    isSignificant{3} = (isfinite(directionP) & directionP < opt.Alpha) | ...
        (isfinite(distanceP) & distanceP < opt.Alpha);
    if abs(opt.Alpha - 0.05) < eps
        assert(isequal(isSignificant{3}, logical( ...
            functionalSelection.attention(functionalRow))), ...
            'Functional IT attention flags disagree with their p-values.');
    end
    isNonsignificant{3} = ~isSignificant{3};
else
    itAttention = load(fullfile(cfg.resultsDir, ...
        'OUT_attention_modulation_IT_N_3bin_timeIdx3.mat'), 'OUT');
    itRotation = load(fullfile(cfg.resultsDir, ...
        'Attention_rotation_compatibility_noise_V1_V4_IT_300to500ms_N.mat'), ...
        'OUT');
    [foundRotation, rotationRow] = ismember(itSites, ...
        double(itRotation.OUT.ITRotation.siteIndexGlobal(:)));
    assert(all(foundRotation), ...
        'An IT noise site is absent from the rotation data.');
    rotationP = double(itRotation.OUT.ITRotation.pValue(rotationRow));
    positionP = double(itAttention.OUT.pValueTD(itSites - 768));
    attentionP{3} = [rotationP, positionP];
    hasValidITTest = isfinite(rotationP) | isfinite(positionP);
    isSignificant{3} = (isfinite(rotationP) & rotationP < opt.Alpha) | ...
        (isfinite(positionP) & positionP < opt.Alpha);
    isNonsignificant{3} = hasValidITTest & ~isSignificant{3};
end

matchCell = cell(nAreas, 1);
for area = 1:nAreas
    assert(all(isfinite(visualScore{area})), ...
        '%s contains a site without a finite visual-response score.', ...
        areaName(area));
    if area < 3 || itSelection == "visual"
        assert(all(visualScore{area} > 0.7), ...
            '%s contains a site outside the visual-response selection.', ...
            areaName(area));
    end
    matchCell{area} = matchVisualResponse(double(areaSites{area}(:)), ...
        visualScore{area}, isSignificant{area}, ...
        isNonsignificant{area}, opt.SNRCaliperSD);
    areaMatch = matchCell{area};
    fprintf(['%s: attention-significant %d, nonsignificant %d; ' ...
        '%d SNR-matched sites per group.\n'], areaName(area), ...
        nnz(isSignificant{area}), nnz(isNonsignificant{area}), ...
        areaMatch.nMatched);
    fprintf(['  Visual score matched median %.3f vs %.3f; ' ...
        'median absolute pair gap %.3f (max %.3f); SMD %.3f.\n'], ...
        areaMatch.medianSignificantScore, ...
        areaMatch.medianNonsignificantScore, ...
        areaMatch.medianAbsoluteDifference, ...
        areaMatch.maxAbsoluteDifference, ...
        areaMatch.standardizedMeanDifference);
end
match = vertcat(matchCell{:});

residual = double(N.stimulusResidual(:, :, 2));
assert(all(isfinite(residual(:))), 'Residual trial data are incomplete.');
pairIndex = [1 2; 1 3; 2 3];
pairName = ["V1-V4"; "V1-IT"; "V4-IT"];
nPairs = size(pairIndex, 1);
correlation = cell(nPairs, 2);
fisherZ = cell(nPairs, 2);
meanZ = nan(nPairs, 2);
meanR = nan(nPairs, 2);
nSitePairs = nan(nPairs, 1);
for pair = 1:nPairs
    a = pairIndex(pair, 1);
    b = pairIndex(pair, 2);
    sigA = matchedPositions(areaSites{a}, areaPosition{a}, ...
        match(a).significantSites);
    sigB = matchedPositions(areaSites{b}, areaPosition{b}, ...
        match(b).significantSites);
    nonA = matchedPositions(areaSites{a}, areaPosition{a}, ...
        match(a).nonsignificantSites);
    nonB = matchedPositions(areaSites{b}, areaPosition{b}, ...
        match(b).nonsignificantSites);
    correlation{pair, 1} = correlationMatrix( ...
        residual(sigA, :), residual(sigB, :));
    correlation{pair, 2} = correlationMatrix( ...
        residual(nonA, :), residual(nonB, :));
    for group = 1:2
        fisherZ{pair, group} = safeAtanh(correlation{pair, group});
        meanZ(pair, group) = mean(fisherZ{pair, group}(:));
        meanR(pair, group) = tanh(meanZ(pair, group));
    end
    nSitePairs(pair) = match(a).nMatched * match(b).nMatched;
end

rng(opt.RandomSeed, 'twister');
[bootstrapZ, bootstrapDifference] = bootstrapMatchedAreas( ...
    fisherZ, [match.nMatched]', pairIndex, opt.NumBootstraps);
bootstrapR = tanh(bootstrapZ);
semR = squeeze(std(bootstrapR, 0, 1));
differenceZ = meanZ(:, 1) - meanZ(:, 2);
pValue = nan(nPairs, 1);
for pair = 1:nPairs
    pValue(pair) = bootstrapWaldP(differenceZ(pair), ...
        bootstrapDifference(:, pair));
end
holmP = holmAdjust(pValue);

nSitesArea1 = arrayfun(@(x) match(x).nMatched, pairIndex(:, 1));
nSitesArea2 = arrayfun(@(x) match(x).nMatched, pairIndex(:, 2));
summary = table(pairName, nSitesArea1, nSitesArea2, nSitePairs, ...
    meanR(:, 1), semR(:, 1), meanR(:, 2), semR(:, 2), ...
    differenceZ, pValue, holmP, ...
    'VariableNames', {'AreaPair', 'NMatchedSitesArea1', ...
    'NMatchedSitesArea2', 'NSitePairsPerGroup', ...
    'AttentionSignificantMeanR', 'AttentionSignificantSEM', ...
    'NonsignificantMeanR', 'NonsignificantSEM', ...
    'DifferenceMeanFisherZ', 'PValue', 'HolmPValue'});

matchingSummary = table(areaName, ...
    arrayfun(@(x) x.nSignificantAvailable, match), ...
    arrayfun(@(x) x.nNonsignificantAvailable, match), ...
    arrayfun(@(x) x.nMatched, match), ...
    arrayfun(@(x) x.medianSignificantScore, match), ...
    arrayfun(@(x) x.medianNonsignificantScore, match), ...
    arrayfun(@(x) x.medianAbsoluteDifference, match), ...
    arrayfun(@(x) x.maxAbsoluteDifference, match), ...
    arrayfun(@(x) x.standardizedMeanDifference, match), ...
    'VariableNames', {'Area', 'NSignificantAvailable', ...
    'NNonsignificantAvailable', 'NMatchedPerGroup', ...
    'MedianVisualScoreSignificant', ...
    'MedianVisualScoreNonsignificant', 'MedianAbsolutePairDifference', ...
    'MaximumAbsolutePairDifference', 'StandardizedMeanDifference'});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.ITSelection = char(itSelection);
OUT.responseWindow = [300 500];
OUT.sampledWindow = [300 499];
OUT.alpha = opt.Alpha;
if itSelection == "functional"
    OUT.visualResponsivenessThresholdByArea = [0.7 0.7 NaN];
else
    OUT.visualResponsivenessThresholdByArea = [0.7 0.7 0.7];
end
OUT.visualMatchingCaliperSD = opt.SNRCaliperSD;
OUT.areaName = areaName;
OUT.areaSites = areaSites;
OUT.visualScore = visualScore;
OUT.attentionP = attentionP;
OUT.isAttentionSignificant = isSignificant;
OUT.isAttentionNonsignificant = isNonsignificant;
OUT.match = match;
OUT.pairName = pairName;
OUT.correlation = correlation;
OUT.meanCorrelation = meanR;
OUT.bootstrapSEM = semR;
OUT.differenceMeanFisherZ = differenceZ;
OUT.pValue = pValue;
OUT.holmPValue = holmP;
OUT.summary = summary;
OUT.matchingSummary = matchingSummary;
OUT.sourceFile = fullfile(cfg.repoRoot, 'results', noiseName);
if itSelection == "functional"
    OUT.ITFunctionalSelection = functionalSelection;
    OUT.groupDefinition = ['Significant pairs contain a significant site ' ...
        'in both areas; nonsignificant pairs contain a p>=alpha site in ' ...
        'both areas. Mixed pairs are excluded. V1/V4 use the historical ' ...
        'T-D test. IT is significant for direction after distance control ' ...
        'or distance after direction control. IT nonsignificant sites are ' ...
        'the complement within the functional 159-site population; no ' ...
        'site is discarded because an RF-dependent p-value is unavailable.'];
else
    OUT.groupDefinition = ['Significant pairs contain a significant site ' ...
        'in both areas; nonsignificant pairs contain a p>=alpha site in ' ...
        'both areas. Mixed pairs are excluded. V1/V4 use the historical ' ...
        'T-D test. IT is significant when either the added-rotation test ' ...
        'or historical position test is significant, without ' ...
        'multiple-test correction.'];
end
OUT.matchingDefinition = ['Within each area, attention-significant and ' ...
    'nonsignificant sites are optimally matched one-to-one without ' ...
    'replacement on the visual-response score, with the requested ' ...
    'within-area SD caliper. Matched pairs are resampled together.'];
OUT.residualDefinition = ['For each site and trial, subtract the mean ' ...
    '300-500 ms response for that exact stimulus. All 1581 common trials ' ...
    'are used without an RF or capsule mask.'];
OUT.inferenceDefinition = ['Pair means are calculated in Fisher-z space. ' ...
    'A joint crossed-site bootstrap resamples matched site pairs within ' ...
    'each area and preserves shared-area dependence. P-values are ' ...
    'two-sided bootstrap-Wald tests; Holm values cover the three area ' ...
    'comparisons.'];
OUT.options = opt;

stem = ['Overall_interareal_noise_attention_significant_vs_' ...
    'nonsignificant_SNRmatched_300to500ms' char(outputSuffix)];
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.matchingFile = fullfile(cfg.resultsDir, [stem '_matching.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
fig = makeFigure(OUT, opt);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    writetable(matchingSummary, OUT.matchingFile);
    set(fig, 'PaperUnits', 'inches', ...
        'PaperPosition', [0 0 9.4 6.3], 'PaperSize', [9.4 6.3]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.summaryFile, OUT.matchingFile, ...
        OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
disp(summary);
disp(matchingSummary);
end

function M = matchVisualResponse(sites, score, significant, ...
        nonsignificant, caliperSD)
sigRows = find(significant & isfinite(score));
nonRows = find(nonsignificant & isfinite(score));
assert(~isempty(sigRows) && ~isempty(nonRows), ...
    'Both attention groups need finite visual-response scores.');
scale = std(score([sigRows; nonRows]), 0);
assert(isfinite(scale) && scale > 0, ...
    'Visual-response score has no between-site variance.');
cost = abs(score(sigRows) - score(nonRows)') / scale;
blocked = cost > caliperSD;
cost(blocked) = 10 * caliperSD;
[pairs, unmatchedSig, unmatchedNon] = matchpairs(cost, caliperSD);
assert(~isempty(pairs), 'No visual-response matches survived the caliper.');
sigMatchedRows = sigRows(pairs(:, 1));
nonMatchedRows = nonRows(pairs(:, 2));
absoluteDifference = abs(score(sigMatchedRows) - score(nonMatchedRows));
assert(all(absoluteDifference <= caliperSD * scale + 1e-10), ...
    'Visual-response matching violated its caliper.');

M = struct();
M.significantSites = sites(sigMatchedRows);
M.nonsignificantSites = sites(nonMatchedRows);
M.significantScore = score(sigMatchedRows);
M.nonsignificantScore = score(nonMatchedRows);
M.significantRows = sigMatchedRows;
M.nonsignificantRows = nonMatchedRows;
M.nSignificantAvailable = numel(sigRows);
M.nNonsignificantAvailable = numel(nonRows);
M.nMatched = size(pairs, 1);
M.unmatchedSignificantSites = sites(sigRows(unmatchedSig));
M.unmatchedNonsignificantSites = sites(nonRows(unmatchedNon));
M.scoreSD = scale;
M.caliperRaw = caliperSD * scale;
M.medianSignificantScore = median(M.significantScore);
M.medianNonsignificantScore = median(M.nonsignificantScore);
M.medianAbsoluteDifference = median(absoluteDifference);
M.maxAbsoluteDifference = max(absoluteDifference);
pooledSD = sqrt(0.5 * (var(M.significantScore) + ...
    var(M.nonsignificantScore)));
M.standardizedMeanDifference = ...
    (mean(M.significantScore) - mean(M.nonsignificantScore)) / pooledSD;
end

function positions = matchedPositions(areaSites, areaPositions, sites)
[found, row] = ismember(double(sites(:)), double(areaSites(:)));
assert(all(found), 'A matched site is absent from the noise data.');
positions = double(areaPositions(row));
end

function r = correlationMatrix(x, y)
x = x - mean(x, 2);
y = y - mean(y, 2);
xNorm = sqrt(sum(x.^2, 2));
yNorm = sqrt(sum(y.^2, 2));
assert(all(xNorm > 0) && all(yNorm > 0), ...
    'A site has zero residual variance.');
r = (x * y') ./ (xNorm * yNorm');
r = min(1, max(-1, r));
end

function [bootstrapZ, bootstrapDifference] = bootstrapMatchedAreas( ...
        fisherZ, nMatched, pairIndex, nBootstraps)
nPairs = size(pairIndex, 1);
bootstrapZ = nan(nBootstraps, nPairs, 2);
for sample = 1:nBootstraps
    count = cell(3, 1);
    for area = 1:3
        count{area} = accumarray( ...
            randi(nMatched(area), nMatched(area), 1), 1, ...
            [nMatched(area) 1]);
    end
    for pair = 1:nPairs
        a = pairIndex(pair, 1);
        b = pairIndex(pair, 2);
        denominator = nMatched(a) * nMatched(b);
        for group = 1:2
            bootstrapZ(sample, pair, group) = ...
                (count{a}' * fisherZ{pair, group} * count{b}) / ...
                denominator;
        end
    end
end
bootstrapDifference = bootstrapZ(:, :, 1) - bootstrapZ(:, :, 2);
end

function p = bootstrapWaldP(observedDifference, bootstrapDifferences)
standardError = std(bootstrapDifferences, 0, 1);
if standardError == 0
    p = double(observedDifference == 0);
else
    p = erfc(abs(observedDifference / standardError) / sqrt(2));
end
end

function adjusted = holmAdjust(p)
p = double(p(:));
adjusted = nan(size(p));
valid = isfinite(p);
[sortedP, order] = sort(p(valid));
m = numel(sortedP);
if m == 0
    return;
end
sortedAdjusted = min(1, (m - (1:m)' + 1) .* sortedP);
sortedAdjusted = cummax(sortedAdjusted);
validRows = find(valid);
adjusted(validRows(order)) = sortedAdjusted;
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
    'Position', [100 70 1120 760]);
ax = axes(fig, 'Position', [0.11 0.20 0.84 0.66]);
hold(ax, 'on');
colors = [0.84 0.25 0.12; 0.62 0.65 0.68];
bars = bar(ax, 1:3, OUT.meanCorrelation, 0.76, 'grouped');
for group = 1:2
    bars(group).FaceColor = colors(group, :);
    bars(group).EdgeColor = 'none';
end
offset = [-0.16 0.16];
for group = 1:2
    errorbar(ax, (1:3) + offset(group), OUT.meanCorrelation(:, group), ...
        OUT.bootstrapSEM(:, group), OUT.bootstrapSEM(:, group), 'k', ...
        'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 8);
end
plot(ax, [0.5 3.5], [0 0], ':', 'Color', [0.3 0.3 0.3], ...
    'HandleVisibility', 'off');
labels = cell(3, 1);
for pair = 1:3
    labels{pair} = sprintf('%s (N=%d pairs/group)', ...
        char(OUT.pairName(pair)), ...
        OUT.summary.NSitePairsPerGroup(pair));
end
set(ax, 'XTick', 1:3, 'XTickLabel', labels, 'Box', 'off', ...
    'TickDir', 'out', 'FontSize', 11.5, 'LineWidth', 1, 'YGrid', 'on', ...
    'GridAlpha', 0.12, 'Layer', 'top', 'XLim', [0.5 3.5]);
ylabel(ax, 'Mean interareal noise correlation, r');
title(ax, 'Visual-responsiveness-matched site groups');
legend(ax, bars, {'Both sites attention-significant', ...
    'Both sites not significant'}, 'Location', 'northwest', ...
    'Box', 'off');

dataTop = max(OUT.meanCorrelation + OUT.bootstrapSEM, [], 2);
dataBottom = min(OUT.meanCorrelation - OUT.bootstrapSEM, [], 2);
yRange = max(dataTop) - min([0; dataBottom]);
step = max(0.008, 0.14 * yRange);
for pair = 1:3
    y = dataTop(pair) + 0.7 * step;
    addPBracket(ax, pair + offset, y, OUT.pValue(pair), ...
        OUT.holmPValue(pair), 0.18 * step);
end
ylim(ax, [min(0, min(dataBottom)) - step, max(dataTop) + 2.3 * step]);

annotation(fig, 'textbox', [0.03 0.93 0.94 0.055], ...
    'String', ['Nilson overall interareal residual noise correlations, ' ...
    '300-500 ms'], 'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 15, 'FontWeight', 'bold');
if string(OUT.ITSelection) == "functional"
    selectionText = ['V1/V4 SNR > 0.7; IT uses the functional ' ...
        'visual OR attention OR color selection'];
else
    selectionText = 'V1/V4/IT SNR > 0.7';
end
annotation(fig, 'textbox', [0.035 0.018 0.93 0.085], ...
    'String', sprintf(['Sites matched 1:1 within area on visual-response ' ...
    'score (caliper %.2f SD): V1 %d, V4 %d, IT %d sites/group; %s. ' ...
    'Exact-stimulus residuals over ' ...
    'all 1581 trials; no RF/capsule mask. Error bars: matched crossed-site ' ...
    'bootstrap SEM. P: uncorrected; Holm p: three area-pair tests.'], ...
    opt.SNRCaliperSD, OUT.match(1).nMatched, OUT.match(2).nMatched, ...
    OUT.match(3).nMatched, selectionText), 'HorizontalAlignment', 'center', ...
    'EdgeColor', 'none', 'FontSize', 9, 'Color', [0.25 0.25 0.25]);
end

function addPBracket(ax, x, y, p, holmP, capHeight)
color = [0.35 0.35 0.35];
fontWeight = 'normal';
if holmP < 0.05
    color = [0.72 0.08 0.08];
    fontWeight = 'bold';
end
plot(ax, [x(1) x(1) x(2) x(2)], ...
    [y - capHeight y y y - capHeight], '-', 'Color', color, ...
    'LineWidth', 1, 'HandleVisibility', 'off');
text(ax, mean(x), y + 0.12 * capHeight, ...
    sprintf('%s; Holm %s', formatPValue(p), formatPValue(holmP)), ...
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
