function OUT = Correlate_attention_color_decoder_matrix_V1_V4_IT(varargin)
%CORRELATE_ATTENTION_COLOR_DECODER_MATRIX_V1_V4_IT Nine decoder correlations.
%
% Rows contain attention-decoder residuals and columns contain color-decoder
% residuals for V1, V4, and IT. All panels use the same trials shared by all
% six decoders. Fixed, unaligned class-score axes are used because attention
% and color class assignments are orthogonal. Each score is centered within
% each exact stimulus before trial residuals are pooled.

p = inputParser;
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
attentionV1V4File = fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
if itSelection == "functional"
    attentionITFilename = ['Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_N.mat'];
    colorITFilename = ['Color_configuration_decoder_elastic_net_CV_IT_' ...
        'combined_ITfunctional_N.mat'];
else
    attentionITFilename = ['Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat'];
    colorITFilename = ['Color_configuration_decoder_elastic_net_CV_IT_' ...
        'combined_respSNR0p7_N.mat'];
end
attentionITFile = fullfile(cfg.resultsDir, attentionITFilename);
colorV1V4File = fullfile(cfg.resultsDir, ...
    ['Color_configuration_decoder_elastic_net_CV_V1_V4_' ...
    'quartetCentered_minSites20_N.mat']);
colorITFile = fullfile(cfg.resultsDir, colorITFilename);
sourceFiles = {attentionV1V4File, attentionITFile, ...
    colorV1V4File, colorITFile};
for fileIdx = 1:numel(sourceFiles)
    assert(isfile(sourceFiles{fileIdx}), 'Missing %s.', sourceFiles{fileIdx});
end

AV = load(attentionV1V4File, 'OUT');
AI = load(attentionITFile, 'OUT');
CV = load(colorV1V4File, 'OUT');
CI = load(colorITFile, 'OUT');
attention = struct('V1', AV.OUT.V1, 'V4', AV.OUT.V4, 'IT', AI.OUT.IT);
color = struct('V1', CV.OUT.V1, 'V4', CV.OUT.V4, 'IT', CI.OUT.IT);
areas = {'V1','V4','IT'};

for areaIdx = 1:numel(areas)
    name = areas{areaIdx};
    validateDecoder(attention.(name), name, 'finalClassScore');
    validateDecoder(color.(name), name, 'finalClassScore');
end

trialIndex = attention.V1.trialIndex(:);
for areaIdx = 1:numel(areas)
    name = areas{areaIdx};
    trialIndex = intersect(trialIndex, attention.(name).trialIndex(:));
    trialIndex = intersect(trialIndex, color.(name).trialIndex(:));
end
assert(~isempty(trialIndex), 'The six decoders have no common trials.');

scoreAttention = struct();
scoreColor = struct();
residualAttention = struct();
residualColor = struct();
stimulus = [];
quartet = [];
stimulusValues = [];
trialsPerStimulus = [];
for areaIdx = 1:numel(areas)
    name = areas{areaIdx};
    [scoreAttention.(name), stimulusA, quartetA] = extractScore( ...
        attention.(name), trialIndex, 'finalClassScore');
    [scoreColor.(name), stimulusC, quartetC] = extractScore( ...
        color.(name), trialIndex, 'finalClassScore');
    assert(isequal(stimulusA, stimulusC) && isequal(quartetA, quartetC), ...
        'Attention and color labels differ for %s.', name);
    if isempty(stimulus)
        stimulus = stimulusA;
        quartet = quartetA;
    else
        assert(isequal(stimulus, stimulusA) && isequal(quartet, quartetA), ...
            'Matched stimulus labels differ across areas.');
    end

    [residualAttention.(name), valuesA, ~, countsA] = ...
        subtractStimulusMean(scoreAttention.(name), stimulus);
    [residualColor.(name), valuesC, ~, countsC] = ...
        subtractStimulusMean(scoreColor.(name), stimulus);
    assert(isequal(valuesA, valuesC) && isequal(countsA, countsC), ...
        'Stimulus residualization differs between decoders.');
    if isempty(stimulusValues)
        stimulusValues = valuesA;
        trialsPerStimulus = countsA;
    else
        assert(isequal(stimulusValues, valuesA) && ...
            isequal(trialsPerStimulus, countsA), ...
            'Stimulus grouping differs across areas.');
    end
end

nAreas = numel(areas);
statistics = repmat(emptyStatistics(), nAreas, nAreas);
for attentionIdx = 1:nAreas
    for colorIdx = 1:nAreas
        aName = areas{attentionIdx};
        cName = areas{colorIdx};
        statistics(attentionIdx, colorIdx) = correlationStatistics( ...
            residualColor.(cName), residualAttention.(aName));
        statistics(attentionIdx, colorIdx).attentionArea = aName;
        statistics(attentionIdx, colorIdx).colorArea = cName;
    end
end

OUT = struct();
OUT.description = ['Three-by-three matrix of Pearson correlations between ' ...
    'attention- and color-decoder residuals in V1, V4, and IT.'];
OUT.monkey = 'Mr Nilson';
OUT.ITSelection = char(itSelection);
OUT.matrixConvention = ['Rows are attention areas; columns are color areas. ' ...
    'Diagonal panels compare color and attention within the same area.'];
OUT.attentionScoreSource = 'finalClassScore';
OUT.colorScoreSource = 'finalClassScore';
OUT.signConvention = ['Fixed, unaligned decoder axes are correlated. Attention ' ...
    'uses its odd-versus-even class convention; color uses its orthogonal ' ...
    'configuration-A-versus-B convention. No trial-wise class sign is applied.'];
OUT.residualization = ['Each of the six decoder scores is centered separately ' ...
    'within exact stimulus on the common trial set, then residuals are pooled.'];
OUT.sourceFiles = struct('attentionV1V4', attentionV1V4File, ...
    'attentionIT', attentionITFile, 'colorV1V4', colorV1V4File, ...
    'colorIT', colorITFile);
OUT.areaNames = areas;
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.stimulusValues = stimulusValues;
OUT.trialsPerStimulus = trialsPerStimulus;
OUT.scoreAttention = scoreAttention;
OUT.scoreColor = scoreColor;
OUT.residualAttention = residualAttention;
OUT.residualColor = residualColor;
OUT.statistics = statistics;
OUT.pearsonR = reshape([statistics.pearsonR], nAreas, nAreas);
OUT.pValue = reshape([statistics.pValue], nAreas, nAreas);
OUT.nTrials = numel(trialIndex);
OUT.nStimuli = numel(stimulusValues);
OUT.nQuartets = numel(unique(quartet));
OUT.summaryTable = makeSummaryTable(statistics);

stem = ['Attention_color_decoder_noise_matrix_V1_V4_IT_' ...
    'fixedAxes_nearestCurve_N'];
if itSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(OUT.summaryTable, OUT.summaryFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r180');
    end
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s\n', OUT.summaryFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end
printSummary(OUT);
end

function validateDecoder(D, area, scoreField)
required = {'trialIndex','stimulus','quartet',scoreField};
for fieldIdx = 1:numel(required)
    assert(isfield(D, required{fieldIdx}), ...
        '%s decoder lacks %s.', area, required{fieldIdx});
end
n = numel(D.trialIndex);
assert(numel(D.stimulus) == n && numel(D.quartet) == n && ...
    numel(D.(scoreField)) == n, '%s decoder fields differ in length.', area);
assert(all(isfinite(D.(scoreField)(:))), ...
    '%s %s contains non-finite scores.', area, scoreField);
end

function [score, stimulus, quartet] = extractScore(D, trialIndex, scoreField)
[found, index] = ismember(trialIndex, D.trialIndex(:));
assert(all(found), 'Requested trials are absent from a decoder.');
score = double(D.(scoreField)(index));
stimulus = double(D.stimulus(index));
quartet = double(D.quartet(index));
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

function stats = correlationStatistics(x, y)
nTrials = numel(x);
[r, pValue] = corr(x, y, 'Type', 'Pearson');
fisherZ = atanh(max(-1 + eps, min(1 - eps, r)));
zHalfWidth = 1.96 / sqrt(nTrials - 3);
regression = [ones(nTrials, 1), x] \ y;
stats = emptyStatistics();
stats.pearsonR = r;
stats.pValue = pValue;
stats.confidenceInterval95 = tanh(fisherZ + [-1 1] * zHalfWidth);
stats.regressionIntercept = regression(1);
stats.regressionSlope = regression(2);
end

function stats = emptyStatistics()
stats = struct('attentionArea', '', 'colorArea', '', 'pearsonR', NaN, ...
    'pValue', NaN, 'confidenceInterval95', [NaN NaN], ...
    'regressionIntercept', NaN, 'regressionSlope', NaN);
end

function T = makeSummaryTable(statistics)
n = numel(statistics);
attentionArea = strings(n, 1);
colorArea = strings(n, 1);
pearsonR = nan(n, 1);
ciLow = nan(n, 1);
ciHigh = nan(n, 1);
pValue = nan(n, 1);
row = 0;
for attentionIdx = 1:size(statistics, 1)
    for colorIdx = 1:size(statistics, 2)
        row = row + 1;
        item = statistics(attentionIdx, colorIdx);
        attentionArea(row) = string(item.attentionArea);
        colorArea(row) = string(item.colorArea);
        pearsonR(row) = item.pearsonR;
        ciLow(row) = item.confidenceInterval95(1);
        ciHigh(row) = item.confidenceInterval95(2);
        pValue(row) = item.pValue;
    end
end
T = table(attentionArea, colorArea, pearsonR, ciLow, ciHigh, pValue);
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [40 40 1740 1540]);
for attentionIdx = 1:3
    for colorIdx = 1:3
        panel = (attentionIdx - 1) * 3 + colorIdx;
        ax = subplot(3, 3, panel);
        aName = OUT.areaNames{attentionIdx};
        cName = OUT.areaNames{colorIdx};
        x = OUT.residualColor.(cName);
        y = OUT.residualAttention.(aName);
        stats = OUT.statistics(attentionIdx, colorIdx);
        if attentionIdx == colorIdx
            pointColor = [0.20 0.56 0.40];
        else
            pointColor = [0.25 0.55 0.82];
        end
        scatter(ax, x, y, 11, pointColor, 'filled', ...
            'MarkerFaceAlpha', 0.22, 'MarkerEdgeAlpha', 0.08);
        hold(ax, 'on');
        xLimits = paddedLimits(x);
        yLimits = paddedLimits(y);
        plot(ax, xLimits, stats.regressionIntercept + ...
            stats.regressionSlope * xLimits, '-', ...
            'Color', [0.82 0.12 0.12], 'LineWidth', 2);
        xline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
        yline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
        xlim(ax, xLimits);
        ylim(ax, yLimits);
        if attentionIdx == 3
            xlabel(ax, sprintf('Color %s residual', cName));
        end
        if colorIdx == 1
            ylabel(ax, sprintf('Attention %s residual', aName));
        end
        title(ax, {sprintf('Attention %s vs color %s', aName, cName), ...
            sprintf('r = %.3f, p = %.2g', stats.pearsonR, stats.pValue)});
        axis(ax, 'square');
        grid(ax, 'on');
        box(ax, 'off');
        set(ax, 'FontSize', 9, 'Layer', 'top');
    end
end
sgtitle(sprintf(['Color-attention decoder noise correlations | fixed axes, ' ...
    'common trials | IT %s inclusion | N = %d, %d stimuli, %d quartets'], ...
    OUT.ITSelection, OUT.nTrials, OUT.nStimuli, OUT.nQuartets), ...
    'FontWeight', 'bold');
end

function limits = paddedLimits(values)
limits = [min(values), max(values)];
padding = 0.05 * diff(limits);
if padding == 0
    padding = max(1, abs(limits(1)) * 0.05);
end
limits = limits + [-padding padding];
end

function printSummary(OUT)
fprintf('\nColor-attention decoder noise-correlation matrix\n');
fprintf('  Common set: %d trials, %d stimuli, %d quartets.\n', ...
    OUT.nTrials, OUT.nStimuli, OUT.nQuartets);
for attentionIdx = 1:3
    fprintf('  Attention %-2s:', OUT.areaNames{attentionIdx});
    for colorIdx = 1:3
        fprintf('  color %s r=% .4f', OUT.areaNames{colorIdx}, ...
            OUT.statistics(attentionIdx, colorIdx).pearsonR);
    end
    fprintf('\n');
end
end
