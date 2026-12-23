function OUT = Correlate_attention_decoder_noise_V1_V4_IT(varargin)
%CORRELATE_ATTENTION_DECODER_NOISE_V1_V4_IT Pairwise decoder correlations.
%
% Uses final target-aligned V1, V4, and IT decoder scores. The mean score
% for each exact stimulus is subtracted separately within each area before
% pooling trial residuals. The main figure shows all three area pairs on
% one common trial set shared by all three decoders. Pairwise-maximum
% results remain in the MAT output for backwards compatibility.

p = inputParser;
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
v1v4File = fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
if itSelection == "functional"
    itFilename = ['Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_N.mat'];
else
    itFilename = ['Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat'];
end
itFile = fullfile(cfg.resultsDir, itFilename);
assert(isfile(v1v4File), 'Missing %s.', v1v4File);
assert(isfile(itFile), 'Missing %s.', itFile);

V = load(v1v4File, 'OUT');
I = load(itFile, 'OUT');
area = struct();
area.V1 = V.OUT.V1;
area.V4 = V.OUT.V4;
area.IT = I.OUT.IT;
areaNames = {'V1', 'V4', 'IT'};

for idx = 1:numel(areaNames)
    name = areaNames{idx};
    validateDecoderArea(area.(name), name);
end

commonTrialIndex = intersect(intersect( ...
    area.V1.trialIndex(:), area.V4.trialIndex(:)), area.IT.trialIndex(:));
assert(~isempty(commonTrialIndex), 'The three decoders have no common trials.');

pairs = {'V1','V4'; 'V1','IT'; 'V4','IT'};
commonResults = repmat(emptyPairResult(), size(pairs, 1), 1);
maximumResults = repmat(emptyPairResult(), size(pairs, 1), 1);
for pairIdx = 1:size(pairs, 1)
    xName = pairs{pairIdx, 1};
    yName = pairs{pairIdx, 2};
    commonResults(pairIdx) = correlatePair( ...
        area.(xName), area.(yName), xName, yName, commonTrialIndex, ...
        'common_all_areas');

    pairTrialIndex = intersect( ...
        area.(xName).trialIndex(:), area.(yName).trialIndex(:));
    maximumResults(pairIdx) = correlatePair( ...
        area.(xName), area.(yName), xName, yName, pairTrialIndex, ...
        'maximum_pairwise_overlap');
end

validateExistingV1V4(cfg, commonResults(1));

OUT = struct();
OUT.description = ['Pairwise Pearson correlations of final target-aligned ' ...
    'attention-decoder residuals after exact-stimulus mean subtraction.'];
OUT.monkey = 'Mr Nilson';
OUT.scoreSource = 'finalTargetAlignedScore';
OUT.residualization = ['Each area is centered separately by exact stimulus ' ...
    'using only the trials in the relevant correlation.'];
OUT.v1v4SourceFile = v1v4File;
OUT.itSourceFile = itFile;
OUT.ITSelection = char(itSelection);
OUT.commonTrialIndex = commonTrialIndex;
OUT.commonTrialSet = commonResults;
OUT.maximumPairwiseTrialSet = maximumResults;
OUT.commonTable = makeSummaryTable(commonResults);
OUT.maximumPairwiseTable = makeSummaryTable(maximumResults);
OUT.figureTrialSet = ['Intersection of trials included by V1, V4, and IT; ' ...
    'the same trials are used in all three panels.'];

stem = 'Attention_decoder_noise_correlation_V1_V4_IT_nearestCurve_N';
if itSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end
resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.resultFile = resultFile;
OUT.figureFile = figureFile;

fig = [];
if opt.MakeFigure
    fig = makeFigure(commonResults, itSelection);
end

if opt.SaveOutputs
    save(resultFile, 'OUT');
    if ~isempty(fig)
        print(fig, figureFile, '-dpng', '-r180');
    end
    fprintf('Saved %s\n', resultFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', figureFile);
    end
end

if ~isempty(fig)
    OUT.figure = fig;
end

printSummary('Common trial set for all areas', commonResults);
end

function validateDecoderArea(D, name)
required = {'trialIndex','stimulus','quartet','classLabel', ...
    'finalTargetAlignedScore'};
for idx = 1:numel(required)
    assert(isfield(D, required{idx}), ...
        '%s decoder is missing field %s.', name, required{idx});
end
n = numel(D.trialIndex);
assert(numel(D.stimulus) == n && numel(D.quartet) == n && ...
    numel(D.classLabel) == n && numel(D.finalTargetAlignedScore) == n, ...
    '%s decoder trial fields have inconsistent lengths.', name);
assert(all(isfinite(D.finalTargetAlignedScore(:))), ...
    '%s final target-aligned scores contain non-finite values.', name);
end

function R = correlatePair(X, Y, xName, yName, trialIndex, trialSetName)
trialIndexXY = trialIndex(:);
[foundX, xIdx] = ismember(trialIndexXY, X.trialIndex(:));
[foundY, yIdx] = ismember(trialIndexXY, Y.trialIndex(:));
assert(all(foundX) && all(foundY), ...
    '%s-%s requested trial set is not present in both decoders.', ...
    xName, yName);

stimulusX = double(X.stimulus(xIdx));
stimulusY = double(Y.stimulus(yIdx));
quartetX = double(X.quartet(xIdx));
quartetY = double(Y.quartet(yIdx));
classX = double(X.classLabel(xIdx));
classY = double(Y.classLabel(yIdx));
assert(isequal(stimulusX, stimulusY), ...
    '%s-%s stimulus labels differ on matched trials.', xName, yName);
assert(isequal(quartetX, quartetY), ...
    '%s-%s quartet labels differ on matched trials.', xName, yName);
assert(isequal(classX, classY), ...
    '%s-%s class labels differ on matched trials.', xName, yName);

scoreX = double(X.finalTargetAlignedScore(xIdx));
scoreY = double(Y.finalTargetAlignedScore(yIdx));
[residualX, stimulusValues, meanX, trialsPerStimulus] = ...
    subtractStimulusMean(scoreX, stimulusX);
[residualY, stimulusValuesY, meanY, trialsPerStimulusY] = ...
    subtractStimulusMean(scoreY, stimulusY);
assert(isequal(stimulusValues, stimulusValuesY) && ...
    isequal(trialsPerStimulus, trialsPerStimulusY), ...
    '%s-%s stimulus residualization differs between areas.', xName, yName);

[correlation, pValue] = corr(residualX, residualY, 'Type', 'Pearson');
nTrials = numel(trialIndexXY);
fisherZ = atanh(max(-1 + eps, min(1 - eps, correlation)));
zHalfWidth = 1.96 / sqrt(nTrials - 3);
confidenceInterval = tanh(fisherZ + [-1 1] * zHalfWidth);
regression = [ones(nTrials, 1), residualX] \ residualY;

R = emptyPairResult();
R.pair = sprintf('%s-%s', xName, yName);
R.xArea = xName;
R.yArea = yName;
R.trialSet = trialSetName;
R.trialIndex = trialIndexXY;
R.stimulus = stimulusX;
R.quartet = quartetX;
R.classLabel = classX;
R.scoreX = scoreX;
R.scoreY = scoreY;
R.residualX = residualX;
R.residualY = residualY;
R.stimulusValues = stimulusValues;
R.meanByStimulusX = meanX;
R.meanByStimulusY = meanY;
R.trialsPerStimulus = trialsPerStimulus;
R.nTrials = nTrials;
R.nStimuli = numel(stimulusValues);
R.nQuartets = numel(unique(quartetX));
R.pearsonR = correlation;
R.pValue = pValue;
R.confidenceInterval95 = confidenceInterval;
R.regressionIntercept = regression(1);
R.regressionSlope = regression(2);
end

function R = emptyPairResult()
R = struct('pair', '', 'xArea', '', 'yArea', '', 'trialSet', '', ...
    'trialIndex', [], 'stimulus', [], 'quartet', [], 'classLabel', [], ...
    'scoreX', [], 'scoreY', [], 'residualX', [], 'residualY', [], ...
    'stimulusValues', [], 'meanByStimulusX', [], 'meanByStimulusY', [], ...
    'trialsPerStimulus', [], 'nTrials', NaN, 'nStimuli', NaN, ...
    'nQuartets', NaN, 'pearsonR', NaN, 'pValue', NaN, ...
    'confidenceInterval95', [NaN NaN], 'regressionIntercept', NaN, ...
    'regressionSlope', NaN);
end

function [residual, stimulusValues, meanByStimulus, trialsPerStimulus] = ...
        subtractStimulusMean(score, stimulus)
[stimulusValues, ~, stimulusIndex] = unique(stimulus(:), 'sorted');
nStimuli = numel(stimulusValues);
meanByStimulus = nan(nStimuli, 1);
trialsPerStimulus = zeros(nStimuli, 1);
residual = nan(size(score));
for stimulusIdx = 1:nStimuli
    use = stimulusIndex == stimulusIdx;
    trialsPerStimulus(stimulusIdx) = nnz(use);
    meanByStimulus(stimulusIdx) = mean(score(use));
    residual(use) = score(use) - meanByStimulus(stimulusIdx);
end
assert(all(isfinite(residual)), ...
    'Exact-stimulus residualization produced non-finite values.');
end

function validateExistingV1V4(cfg, result)
referenceFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_noise_correlation_V1_V4_N.mat');
if ~isfile(referenceFile)
    fprintf('Existing V1-V4 reference is absent; skipping reproduction check.\n');
    return;
end
reference = load(referenceFile, 'OUT');
assert(abs(result.pearsonR - reference.OUT.pearsonR) < 1e-12, ...
    'The common-set V1-V4 correlation does not reproduce the saved analysis.');
assert(isequal(result.trialIndex, reference.OUT.trialIndex(:)), ...
    'The common-set V1-V4 trial indices differ from the saved analysis.');
fprintf('Reproduced existing V1-V4 correlation exactly (r = %.6f).\n', ...
    result.pearsonR);
end

function T = makeSummaryTable(results)
n = numel(results);
pair = strings(n, 1);
nTrials = zeros(n, 1);
nStimuli = zeros(n, 1);
nQuartets = zeros(n, 1);
pearsonR = nan(n, 1);
ciLow = nan(n, 1);
ciHigh = nan(n, 1);
pValue = nan(n, 1);
for idx = 1:n
    pair(idx) = string(results(idx).pair);
    nTrials(idx) = results(idx).nTrials;
    nStimuli(idx) = results(idx).nStimuli;
    nQuartets(idx) = results(idx).nQuartets;
    pearsonR(idx) = results(idx).pearsonR;
    ciLow(idx) = results(idx).confidenceInterval95(1);
    ciHigh(idx) = results(idx).confidenceInterval95(2);
    pValue(idx) = results(idx).pValue;
end
T = table(pair, nTrials, nStimuli, nQuartets, pearsonR, ciLow, ciHigh, pValue);
end

function fig = makeFigure(commonResults, itSelection)
fig = figure('Color', 'w', 'Position', [60 100 1680 580]);
for pairIdx = 1:3
    subplot(1, 3, pairIdx);
    plotPair(commonResults(pairIdx));
end
if itSelection == "functional"
    itLabel = 'functional IT inclusion';
else
    itLabel = 'visual-response IT inclusion';
end
sgtitle(sprintf(['Nilson attention-decoder noise correlations | common ' ...
    'V1-V4-IT trials | nearest-curve IT decoder | %s'], itLabel), ...
    'FontWeight', 'bold');
end

function plotPair(R)
scatter(R.residualX, R.residualY, 14, [0.25 0.55 0.82], ...
    'filled', 'MarkerFaceAlpha', 0.28, 'MarkerEdgeAlpha', 0.12);
hold on;
xLimits = paddedLimits(R.residualX);
yLimits = paddedLimits(R.residualY);
xFit = linspace(xLimits(1), xLimits(2), 200);
plot(xFit, R.regressionIntercept + R.regressionSlope * xFit, '-', ...
    'Color', [0.82 0.12 0.12], 'LineWidth', 2.2);
xline(0, ':', 'Color', [0.55 0.55 0.55]);
yline(0, ':', 'Color', [0.55 0.55 0.55]);
xlim(xLimits);
ylim(yLimits);
xlabel(sprintf('%s decoder residual', R.xArea));
ylabel(sprintf('%s decoder residual', R.yArea));
title({R.pair, sprintf('r = %.3f, p = %.2g, N = %d', ...
    R.pearsonR, R.pValue, R.nTrials)});
text(0.97, 0.05, sprintf('%d stimuli\n%d quartets', ...
    R.nStimuli, R.nQuartets), 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
    'FontSize', 9, 'BackgroundColor', 'w', 'Margin', 3);
axis square;
grid on;
box off;
set(gca, 'FontSize', 10, 'Layer', 'top');
end

function limits = paddedLimits(values)
limits = [min(values), max(values)];
padding = 0.05 * diff(limits);
if padding == 0
    padding = max(1, abs(limits(1)) * 0.05);
end
limits = limits + [-padding padding];
end

function printSummary(label, results)
fprintf('\n%s\n', label);
for idx = 1:numel(results)
    R = results(idx);
    fprintf(['  %s: r = %.4f, 95%% CI [%.4f %.4f], p = %.4g, ' ...
        'N = %d trials, %d stimuli, %d quartets.\n'], ...
        R.pair, R.pearsonR, R.confidenceInterval95(1), ...
        R.confidenceInterval95(2), R.pValue, R.nTrials, ...
        R.nStimuli, R.nQuartets);
end
end
