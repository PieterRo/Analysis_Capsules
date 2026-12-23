function OUT = Plot_Comp4_Behavioral_Accuracy_Audit(varargin)
%PLOT_COMP4_BEHAVIORAL_ACCURACY_AUDIT Summarize accuracy and trial counts.

p = inputParser;
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
conditionFile = fullfile(metadataDir, 'comp4_stimulus_conditions.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
assert(isfile(conditionFile), 'Missing %s.', conditionFile);
assert(isfile(trialFile), 'Missing %s.', trialFile);

C = load(conditionFile, 'stimulusConditions');
M = load(trialFile, 'ALLMAT');
stimulusConditions = C.stimulusConditions;
ALLMAT = double(M.ALLMAT);
stimulus = ALLMAT(:,1);
assert(all(stimulus == floor(stimulus)) && ...
    all(stimulus >= 1 & stimulus <= height(stimulusConditions)), ...
    'Trial stimulus IDs are invalid.');
assert(all(ismember(unique(ALLMAT(:,9)), [-1 1])), ...
    'Expected correctness values -1 and 1 in ALLMAT column 9.');
correct = ALLMAT(:,9) == 1;

frontLevels = ["monkey"; "crocodile"];
colorLevels = ["purple"; "yellow"];
frontObject = string(stimulusConditions.frontObject(stimulus));
attendedColor = string(stimulusConditions.attendedColor(stimulus));
nConditions = numel(frontLevels) * numel(colorLevels);
front = strings(nConditions, 1);
color = strings(nConditions, 1);
nTrials = zeros(nConditions, 1);
nCorrect = zeros(nConditions, 1);
accuracyPct = nan(nConditions, 1);
ciLowPct = nan(nConditions, 1);
ciHighPct = nan(nConditions, 1);

row = 0;
for frontIndex = 1:numel(frontLevels)
    for colorIndex = 1:numel(colorLevels)
        row = row + 1;
        front(row) = frontLevels(frontIndex);
        color(row) = colorLevels(colorIndex);
        select = frontObject == front(row) & attendedColor == color(row);
        nTrials(row) = nnz(select);
        nCorrect(row) = nnz(select & correct);
        accuracyPct(row) = 100 * nCorrect(row) / nTrials(row);
        [ciLowPct(row), ciHighPct(row)] = ...
            wilsonIntervalPct(nCorrect(row), nTrials(row));
    end
end
conditionSummary = table(front, color, nTrials, nCorrect, accuracyPct, ...
    ciLowPct, ciHighPct);

nStimuli = height(stimulusConditions);
correctTrialsPerStimulus = accumarray( ...
    stimulus(correct), 1, [nStimuli 1], @sum, 0);
trialCountLevels = (0:max(correctTrialsPerStimulus)).';
nStimuliAtCount = accumarray(correctTrialsPerStimulus + 1, 1, ...
    [numel(trialCountLevels) 1], @sum, 0);
trialCountHistogram = table(trialCountLevels, nStimuliAtCount, ...
    'VariableNames', {'nCorrectTrials', 'nStimuli'});

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 behavioral accuracy audit', 'NumberTitle', 'off', ...
    'Position', [100 100 1500 650]);
layout = tiledlayout(h, 1, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');

axAccuracy = nexttile(layout);
hold(axAccuracy, 'on');
xPositions = [1 2 4 5];
purple = [153 153 179] / 255;
yellow = [153 158 120] / 255;
barColors = [purple; yellow; purple; yellow];
for condition = 1:nConditions
    bar(axAccuracy, xPositions(condition), accuracyPct(condition), 0.78, ...
        'FaceColor', barColors(condition,:), ...
        'EdgeColor', 0.45 * barColors(condition,:), 'LineWidth', 1.2);
end
errorbar(axAccuracy, xPositions, accuracyPct, ...
    accuracyPct - ciLowPct, ciHighPct - accuracyPct, ...
    'k', 'LineStyle', 'none', 'LineWidth', 1.4, 'CapSize', 10);
for condition = 1:nConditions
    text(axAccuracy, xPositions(condition), ciHighPct(condition) + 2.0, ...
        sprintf('%.1f%%\nn=%d', accuracyPct(condition), nTrials(condition)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 10);
end
set(axAccuracy, 'XTick', xPositions, 'XTickLabel', ...
    {'Monkey front | purple', 'Monkey front | yellow', ...
     'Crocodile front | purple', 'Crocodile front | yellow'}, ...
    'TickDir', 'out', 'Box', 'off');
xtickangle(axAccuracy, 18);
xlim(axAccuracy, [0.25 5.75]);
ylim(axAccuracy, [0 105]);
ylabel(axAccuracy, 'Correct trials (%)');
title(axAccuracy, 'Accuracy in the four Comp4 conditions');
grid(axAccuracy, 'on');
axAccuracy.YGrid = 'on';
axAccuracy.XGrid = 'off';

axCounts = nexttile(layout);
bars = bar(axCounts, trialCountLevels, nStimuliAtCount, 0.82, ...
    'FaceColor', [0.20 0.48 0.68], 'EdgeColor', [0.08 0.25 0.38], ...
    'LineWidth', 1.2);
hold(axCounts, 'on');
for countIndex = 1:numel(trialCountLevels)
    if nStimuliAtCount(countIndex) > 0
        text(axCounts, trialCountLevels(countIndex), ...
            nStimuliAtCount(countIndex) + 0.02 * max(nStimuliAtCount), ...
            sprintf('%d', nStimuliAtCount(countIndex)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontSize', 10);
    end
end
set(axCounts, 'XTick', trialCountLevels, 'TickDir', 'out', 'Box', 'off');
xlim(axCounts, [-0.6 max(trialCountLevels) + 0.6]);
ylim(axCounts, [0 1.12 * max(nStimuliAtCount)]);
xlabel(axCounts, 'Correct trials per stimulus');
ylabel(axCounts, 'Number of stimuli');
title(axCounts, sprintf('Correct-trial distribution across %d stimuli', ...
    nStimuli));
grid(axCounts, 'on');
axCounts.YGrid = 'on';
axCounts.XGrid = 'off';

title(layout, 'Mr Nilson Comp4 behavioral data audit', ...
    'FontWeight', 'bold');

OUT = struct();
OUT.conditionSummary = conditionSummary;
OUT.correctTrialsPerStimulus = correctTrialsPerStimulus;
OUT.trialCountHistogram = trialCountHistogram;
OUT.correctnessColumn = 9;
OUT.correctValue = 1;
OUT.sourceTrialFile = trialFile;
OUT.sourceConditionFile = conditionFile;
OUT.figure = h;
OUT.barHandle = bars;

fprintf('Comp4 behavioral accuracy audit\n');
disp(conditionSummary);
disp(trialCountHistogram);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_behavioral_accuracy_audit';
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultFile = fullfile(metadataDir, [stem '.mat']);
    print(h, pngFile, '-dpng', '-r220');
    print(h, pdfFile, '-dpdf', '-bestfit');
    savefig(h, figFile);
    resultToSave = rmfield(OUT, {'figure', 'barHandle'});
    save(resultFile, 'resultToSave');
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.resultFile = resultFile;
    fprintf('Saved %s\n', pngFile);
    fprintf('Saved %s\n', pdfFile);
end
end


function [lowerPct, upperPct] = wilsonIntervalPct(nCorrect, nTrials)
z = 1.95996398454005;
proportion = nCorrect / nTrials;
denominator = 1 + z^2 / nTrials;
center = (proportion + z^2 / (2 * nTrials)) / denominator;
halfWidth = z * sqrt(proportion * (1 - proportion) / nTrials + ...
    z^2 / (4 * nTrials^2)) / denominator;
lowerPct = 100 * max(0, center - halfWidth);
upperPct = 100 * min(1, center + halfWidth);
end
