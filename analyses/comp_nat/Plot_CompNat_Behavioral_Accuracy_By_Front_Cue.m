function OUT = Plot_CompNat_Behavioral_Accuracy_By_Front_Cue(varargin)
% Plot completed-trial accuracy by foreground animal and its cue location.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();

parser = inputParser;
addParameter(parser, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
parse(parser, varargin{:});
outputRoot = char(parser.Results.OutputRoot);
figuresDir = fullfile(outputRoot, 'figures');
metadataDir = fullfile(outputRoot, 'metadata');

sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp_nat', ...
    'ObjAtt_Shapes_comp_nat_MUA_trials.mat');
assert(exist(sessionFile, 'file') == 2, 'Missing %s.', sessionFile);
assert(exist(trialFile, 'file') == 2, 'Missing %s.', trialFile);

S = load(sessionFile, 'ALLMAT');
T = load(trialFile, 'ALLMAT');
conditions = double(S.ALLMAT);
trials = double(T.ALLMAT);
assert(size(conditions, 1) == 160 && size(trials, 2) >= 9, ...
    'Unexpected comp_nat condition or trial table.');
stimulus = trials(:,1);
assert(all(stimulus == floor(stimulus) & stimulus >= 1 & ...
    stimulus <= 160), 'Invalid stimulus IDs in neural trials.');
assert(all(max(abs(trials(:,1:8) - conditions(stimulus,:)), [], 2) < 1e-9), ...
    'Neural trial definitions differ from Nilson session definitions.');
assert(all(ismember(unique(trials(:,9)), [-1 1])), ...
    'Expected completed-trial outcomes -1 and 1 in column 9.');

primaryClass = conditions(:,5);
foreground = conditions(:,4);
primaryCue = conditions(:,7);
assert(all(ismember(primaryClass, [1 2])) && ...
    all(ismember(foreground, [1 2])) && ...
    all(ismember(primaryCue, [1 2])), ...
    'Unexpected object or cue codes in session conditions.');
frontClass = primaryClass;
frontClass(foreground == 1) = 3 - primaryClass(foreground == 1);
frontCue = ones(160, 1);
frontCue(foreground == 2) = primaryCue(foreground == 2);

correct = trials(:,9) == 1;
animal = strings(4, 1);
cueIndex = zeros(4, 1);
nStimuli = zeros(4, 1);
nTrials = zeros(4, 1);
nCorrect = zeros(4, 1);
accuracyPct = nan(4, 1);
ciLowPct = nan(4, 1);
ciHighPct = nan(4, 1);
row = 0;
for animalClass = [2 1]
    for cue = 1:2
        row = row + 1;
        if animalClass == 2
            animal(row) = "Monkey";
        else
            animal(row) = "Crocodile";
        end
        cueIndex(row) = cue;
        stimulusSelect = frontClass == animalClass & frontCue == cue;
        trialSelect = stimulusSelect(stimulus);
        nStimuli(row) = nnz(stimulusSelect);
        nTrials(row) = nnz(trialSelect);
        nCorrect(row) = nnz(trialSelect & correct);
        assert(nTrials(row) > 0, 'No trials for %s cue %d.', animal(row), cue);
        accuracyPct(row) = 100 * nCorrect(row) / nTrials(row);
        [ciLowPct(row), ciHighPct(row)] = ...
            wilsonIntervalPct(nCorrect(row), nTrials(row));
    end
end
assert(sum(nStimuli) == 160 && sum(nTrials) == size(trials, 1), ...
    'The four cue groups do not cover the full dataset.');
summary = table(animal, cueIndex, nStimuli, nTrials, nCorrect, ...
    accuracyPct, ciLowPct, ciHighPct);

h = figure('Color', 'w', 'Name', 'CompNat behavioral accuracy by cue', ...
    'NumberTitle', 'off', 'Position', [100 100 1000 650]);
ax = axes(h);
hold(ax, 'on');
xPositions = [1 2 4 5];
barColors = [0.13 0.49 0.68; 0.42 0.69 0.80; ...
             0.17 0.48 0.38; 0.45 0.69 0.55];
for condition = 1:4
    bar(ax, xPositions(condition), accuracyPct(condition), 0.72, ...
        'FaceColor', barColors(condition,:), ...
        'EdgeColor', 0.55 * barColors(condition,:), 'LineWidth', 1.0);
end
errorbar(ax, xPositions, accuracyPct, ...
    accuracyPct - ciLowPct, ciHighPct - accuracyPct, ...
    'k', 'LineStyle', 'none', 'LineWidth', 1.3, 'CapSize', 9);
for condition = 1:4
    text(ax, xPositions(condition), ciHighPct(condition) + 1.4, ...
        sprintf('%.1f%%\n%d/%d', accuracyPct(condition), ...
        nCorrect(condition), nTrials(condition)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 10);
end
set(ax, 'XTick', xPositions, 'XTickLabel', ...
    {'Monkey cue 1', 'Monkey cue 2', ...
     'Crocodile cue 1', 'Crocodile cue 2'}, ...
    'TickDir', 'out', 'Box', 'off');
xlim(ax, [0.3 5.7]);
ylim(ax, [0 112]);
yticks(ax, 0:10:100);
ylabel(ax, 'Correct responses (%)');
title(ax, 'Nilson comp\_nat | accuracy by foreground animal and cue', ...
    'FontWeight', 'bold');
ax.YGrid = 'on';
ax.XGrid = 'off';
text(ax, 0.5, -0.13, ...
    'Completed trials only (correct or incorrect); outcome-0 trials excluded.', ...
    'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'Color', [0.35 0.38 0.39], 'FontSize', 9);

if exist(figuresDir, 'dir') ~= 7
    mkdir(figuresDir);
end
if exist(metadataDir, 'dir') ~= 7
    mkdir(metadataDir);
end
fileStem = 'comp_nat_accuracy_by_foreground_animal_and_cue';
pngFile = fullfile(figuresDir, [fileStem '.png']);
pdfFile = fullfile(figuresDir, [fileStem '.pdf']);
figureFile = fullfile(figuresDir, [fileStem '.fig']);
metadataFile = fullfile(metadataDir, [fileStem '.mat']);
print(h, pngFile, '-dpng', '-r300');
print(h, pdfFile, '-dpdf', '-bestfit');
savefig(h, figureFile);
save(metadataFile, 'summary', 'sessionFile', 'trialFile');

OUT = struct('summary', summary, 'pngFile', pngFile, ...
    'pdfFile', pdfFile, 'figureFile', figureFile, ...
    'metadataFile', metadataFile);
disp(summary);
fprintf('Saved %s\n', pngFile);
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
