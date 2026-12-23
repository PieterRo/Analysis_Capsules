function OUT = Analyze_IT_Attended_Color_Global_N(varargin)
%ANALYZE_IT_ATTENDED_COLOR_GLOBAL_N Compare Nilson IT yellow/purple targets.
% All functionally included IT sites contribute, with no RF masking. The
% contrast is paired within the same color configuration and recording day.
% Paired stimuli differ in overlap color, so this is a target-color
% condition effect, not an isolated measure of color-directed attention.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, 'Nilson_IT_attended_color_global');
end

selection = IT_functional_inclusion_N( ...
    'Monkey', 'N', 'VisualSNRThreshold', 0.7);
allSites = double(selection.siteIndexGlobal(:));
sites = double(selection.siteIndexGlobal(selection.included));
assert(~isempty(sites) && all(diff(sites) > 0), ...
    'The included IT site indices must be sorted and nonempty.');
assert(all(diff(allSites) == 1), ...
    'The IT channel range must be contiguous for partial matfile reads.');

dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
responseFile = fullfile(dataDir, 'ObjAtt_lines_normMUA.mat');
trialFile = fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat');
assert(isfile(responseFile) && isfile(trialFile), ...
    'Missing Nilson trial response or metadata file.');
responseMat = matfile(responseFile);
trialMat = matfile(trialFile);
ALLMAT = double(trialMat.ALLMAT);
tb = double(trialMat.tb);
tb = tb(:);

stimulusAll = double(ALLMAT(:, 1));
valid = ALLMAT(:, 9) == 1 & ismember(ALLMAT(:, 11), [1 2]) & ...
    isfinite(stimulusAll) & stimulusAll == floor(stimulusAll) & ...
    stimulusAll >= 1 & stimulusAll <= 384;
trialIndex = find(valid);
stimulus = stimulusAll(trialIndex);
day = double(ALLMAT(trialIndex, 11));
position = mod(stimulus - 1, 8) + 1;
targetYellow = position >= 5;
pairWithinBlock = [1 2 3 4 2 1 4 3];
withinBlock = pairWithinBlock(position(:));
configuration = 4 * floor((stimulus - 1) / 8) + withinBlock(:);

preSamples = find(tb >= -200 & tb < 0);
earlySamples = find(tb >= 40 & tb < 240);
lateSamples = find(tb >= 300 & tb <= 500);
assert(numel(preSamples) == 200 && numel(earlySamples) == 200 && ...
    numel(lateSamples) == 200, ...
    'Unexpected time sampling in the response windows.');
nSites = numel(sites);
nTrials = numel(trialIndex);
pre = nan(nTrials, nSites);
early = nan(nTrials, nSites);
late = nan(nTrials, nSites);
trialRow = zeros(size(valid));
trialRow(trialIndex) = 1:nTrials;
for firstTrial = 1:50:numel(valid)
    lastTrial = min(numel(valid), firstTrial + 49);
    range = firstTrial:lastTrial;
    kept = valid(range);
    if ~any(kept)
        continue;
    end
    raw = double(responseMat.normMUA(allSites, range, 1:numel(tb)));
    raw = raw(selection.included, :, :);
    rows = trialRow(range(kept));
    pre(rows, :) = squeeze(mean(raw(:, kept, preSamples), 3, 'omitnan'))';
    early(rows, :) = squeeze(mean(raw(:, kept, earlySamples), 3, 'omitnan'))';
    late(rows, :) = squeeze(mean(raw(:, kept, lateSamples), 3, 'omitnan'))';
end

exclusions = site_session_exclusions('N');
for exclusion = 1:height(exclusions)
    siteColumn = find(sites == double(exclusions.siteGlobal(exclusion)), 1);
    if isempty(siteColumn)
        continue;
    end
    rows = day == double(exclusions.day(exclusion));
    pre(rows, siteColumn) = NaN;
    early(rows, siteColumn) = NaN;
    late(rows, siteColumn) = NaN;
end

[prePaired, ~] = pairedContrasts(pre, configuration, day, targetYellow);
[earlyPaired, ~] = pairedContrasts(early, configuration, day, targetYellow);
[latePaired, lateByDay] = pairedContrasts(late, configuration, day, targetYellow);
nPairedConfigurations = sum(isfinite(latePaired), 1);
assert(all(nPairedConfigurations >= 2), ...
    'A site has too few matched configurations for the t-test.');

[~, pPre] = ttest(prePaired, 0, 'Dim', 1);
[~, pEarly] = ttest(earlyPaired, 0, 'Dim', 1);
[~, pLate, ~, statsLate] = ttest(latePaired, 0, 'Dim', 1);
preMean = mean(prePaired, 1, 'omitnan');
earlyMean = mean(earlyPaired, 1, 'omitnan');
lateMean = mean(latePaired, 1, 'omitnan');
lateSEM = std(latePaired, 0, 1, 'omitnan') ./ sqrt(nPairedConfigurations);
spontaneousSD = std(pre, 0, 1, 'omitnan');
assert(all(isfinite(spontaneousSD) & spontaneousSD > 0), ...
    'At least one included site has invalid spontaneous variability.');
lateEffectSD = lateMean ./ spontaneousSD;
earlyEffectSD = earlyMean ./ spontaneousSD;
preEffectSD = preMean ./ spontaneousSD;
lateDayMean = squeeze(mean(lateByDay, 1, 'omitnan'));
lateDayN = squeeze(sum(isfinite(lateByDay), 1));

OUT = struct();
OUT.description = ['Nilson IT attended-yellow versus attended-purple ' ...
    'condition contrast; overlap color also changes between paired stimuli.'];
OUT.siteIndexGlobal = sites(:);
OUT.siteSelection = selection;
OUT.trialIndex = trialIndex;
OUT.responseWindowMs = [300 500];
OUT.earlyWindowMs = [40 240];
OUT.prestimulusWindowMs = [-200 0];
OUT.correctTrials = nTrials;
OUT.pairing = 'Within configuration and recording day; days averaged per configuration.';
OUT.conditionCaveat = ['Paired conditions match color geometry outside the ' ...
    'overlap but differ in overlap color. This comparison cannot isolate ' ...
    'attention to yellow versus purple from that visual difference.'];
OUT.test = 'Two-sided paired-configuration t-test across configurations, uncorrected.';
OUT.siteSessionExclusions = exclusions;
OUT.nPairedConfigurations = nPairedConfigurations(:);
OUT.prestimulusDifference = preMean(:);
OUT.earlyDifference = earlyMean(:);
OUT.lateDifference = lateMean(:);
OUT.lateSEM = lateSEM(:);
OUT.spontaneousSD = spontaneousSD(:);
OUT.prestimulusEffectSD = preEffectSD(:);
OUT.earlyEffectSD = earlyEffectSD(:);
OUT.lateEffectSD = lateEffectSD(:);
OUT.pPrestimulus = pPre(:);
OUT.pEarly = pEarly(:);
OUT.pLate = pLate(:);
OUT.tLate = statsLate.tstat(:);
OUT.lateDayMean = lateDayMean;
OUT.lateDayN = lateDayN;
OUT.nSignificantLate = nnz(pLate < 0.05);
OUT.nYellowFavoringLate = nnz(pLate < 0.05 & lateMean > 0);
OUT.nPurpleFavoringLate = nnz(pLate < 0.05 & lateMean < 0);

fprintf('Nilson IT: %d included sites, %d correct trials.\n', nSites, nTrials);
fprintf('Matched configurations per site: %d-%d.\n', ...
    min(nPairedConfigurations), max(nPairedConfigurations));
fprintf('Late p<0.05 uncorrected: %d sites (%d yellow, %d purple).\n', ...
    OUT.nSignificantLate, OUT.nYellowFavoringLate, OUT.nPurpleFavoringLate);
fprintf('Early p<0.05: %d; prestimulus p<0.05: %d.\n', ...
    nnz(pEarly < 0.05), nnz(pPre < 0.05));

if opt.SaveOutputs || opt.MakeFigure
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
end
if opt.SaveOutputs
    save(fullfile(outputDir, 'Nilson_IT_attended_color_global.mat'), ...
        'OUT', '-v7.3');
    T = table(sites(:), nPairedConfigurations(:), earlyMean(:), pEarly(:), ...
        lateMean(:), lateSEM(:), lateEffectSD(:), pLate(:), ...
        preMean(:), pPre(:), lateDayMean(1, :)', lateDayN(1, :)', ...
        lateDayMean(2, :)', lateDayN(2, :)', ...
        'VariableNames', {'siteGlobal', 'nPairedConfigurations', ...
        'earlyYellowMinusPurple', 'pEarlyUncorrected', ...
        'lateYellowMinusPurple', 'lateSEM', 'lateEffectSpontaneousSD', ...
        'pLateUncorrected', 'prestimulusYellowMinusPurple', ...
        'pPrestimulusUncorrected', 'day1LateDifference', 'day1Pairs', ...
        'day2LateDifference', 'day2Pairs'});
    writetable(T, fullfile(outputDir, 'Nilson_IT_attended_color_sites.csv'));
end
if opt.MakeFigure
    fig = makeFigure(OUT);
    print(fig, fullfile(outputDir, 'Nilson_IT_attended_color_global.png'), ...
        '-dpng', '-r180');
    close(fig);
end
end

function [paired, byDay] = pairedContrasts(response, configuration, day, targetYellow)
nSites = size(response, 2);
byDay = nan(192, 2, nSites);
for pair = 1:192
    for recordingDay = 1:2
        yellow = configuration == pair & day == recordingDay & targetYellow;
        purple = configuration == pair & day == recordingDay & ~targetYellow;
        if any(yellow) && any(purple)
            byDay(pair, recordingDay, :) = ...
                mean(response(yellow, :), 1, 'omitnan') - ...
                mean(response(purple, :), 1, 'omitnan');
        end
    end
end
paired = squeeze(mean(byDay, 2, 'omitnan'));
end

function fig = makeFigure(OUT)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1450 440]);
effect = OUT.lateEffectSD;
significant = OUT.pLate < 0.05;
yellow = significant & effect > 0;
purple = significant & effect < 0;
edges = linspace(prctile(effect, 1), prctile(effect, 99), 24);
subplot(1, 3, 1);
histogram(effect, edges, 'FaceColor', [0.82 0.82 0.82], 'EdgeColor', 'w');
hold on;
histogram(effect(yellow), edges, 'FaceColor', [0.69 0.54 0], 'EdgeColor', 'w');
histogram(effect(purple), edges, 'FaceColor', [0.45 0.22 0.66], 'EdgeColor', 'w');
xline(0, 'k-');
xlabel('Yellow-target minus purple-target (spontaneous SD)');
ylabel('IT sites');
title(sprintf('Nilson IT | 300-500 ms | N=%d', numel(effect)));
legend({'All included', 'Yellow greater, uncorrected p<0.05', ...
    'Purple greater, uncorrected p<0.05'}, 'Location', 'northeast');

subplot(1, 3, 2);
scatter(OUT.earlyEffectSD, effect, 20, [0.65 0.65 0.65], 'filled');
hold on;
scatter(OUT.earlyEffectSD(yellow), effect(yellow), ...
    25, [0.69 0.54 0], 'filled');
scatter(OUT.earlyEffectSD(purple), effect(purple), ...
    25, [0.45 0.22 0.66], 'filled');
xline(0, 'k-'); yline(0, 'k-');
xlabel('40-240 ms effect (spontaneous SD)');
ylabel('300-500 ms effect (spontaneous SD)');
title('Early versus late');

subplot(1, 3, 3);
scatter(OUT.prestimulusEffectSD, effect, 20, [0.65 0.65 0.65], 'filled');
hold on;
scatter(OUT.prestimulusEffectSD(yellow), effect(yellow), ...
    25, [0.69 0.54 0], 'filled');
scatter(OUT.prestimulusEffectSD(purple), effect(purple), ...
    25, [0.45 0.22 0.66], 'filled');
xline(0, 'k-'); yline(0, 'k-');
xlabel('Prestimulus effect (spontaneous SD)');
ylabel('300-500 ms effect (spontaneous SD)');
title('Prestimulus control');
annotation(fig, 'textbox', [0.11 0.005 0.78 0.04], ...
    'String', ['Paired conditions differ in overlap color; ' ...
    'colored sites: uncorrected p<0.05'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 9, 'Color', [0.35 0.35 0.35]);
end
