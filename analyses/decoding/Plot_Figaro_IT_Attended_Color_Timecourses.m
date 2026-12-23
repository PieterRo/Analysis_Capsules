function OUT = Plot_Figaro_IT_Attended_Color_Timecourses(varargin)
%PLOT_FIGARO_IT_ATTENDED_COLOR_TIMECOURSES Matched IT color-condition PSTHs.
% Paired stimuli share configuration but differ in target and overlap color.
% Means are balanced by configuration and day; the same site/day spontaneous
% mean is subtracted from both conditions before population averaging.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SmoothMs', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, 'Figaro_IT_attended_color_global');
end
selection = IT_functional_inclusion_N( ...
    'Monkey', 'F', 'VisualSNRThreshold', 0.5);
allSites = double(selection.siteIndexGlobal(:));
sites = allSites(selection.included);
assert(all(diff(allSites) == 1), ...
    'The Figaro IT channel range must be contiguous.');

geometryFile = fullfile(fileparts(cfg.resultsRoot), ...
    'Figaro files', 'Tall_IT_lines_F.mat');
G = load(geometryFile, 'ALLTAB');
stimulusTable = double(G.ALLTAB);
assert(size(stimulusTable, 1) == 216 && ...
    all(stimulusTable(:, 8) == repmat([ones(4, 1); 2 * ones(4, 1)], 27, 1)), ...
    'Unexpected Figaro target-color ordering.');
pairRows = reshape(1:216, 8, [])';
assert(isequal(stimulusTable(pairRows(:, 1:4), 2:7), ...
    stimulusTable(pairRows(:, 5:8), 2:7)), ...
    'Paired Figaro stimuli differ in geometry.');

dataDir = fullfile(cfg.dataRoot, 'Figaro');
trialMat = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
responseMat = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
ALLMAT = double(trialMat.ALLMAT);
tb = double(trialMat.tb);
tb = tb(:)';
assert(size(ALLMAT, 2) == 10 && all(diff(tb) == 1), ...
    'Unexpected Figaro trial metadata or time base.');
stimulusAll = ALLMAT(:, 1);
validTrial = ALLMAT(:, 9) == 1 & ismember(ALLMAT(:, 10), 1:3) & ...
    isfinite(stimulusAll) & stimulusAll == floor(stimulusAll) & ...
    stimulusAll >= 1 & stimulusAll <= 216;
trialIndex = find(validTrial);
stimulus = stimulusAll(trialIndex);
day = ALLMAT(trialIndex, 10);
targetYellow = stimulusTable(stimulus, 8) == 2;
configuration = 4 * floor((stimulus - 1) / 8) + ...
    mod(stimulus - 1, 4) + 1;
assert(numel(trialIndex) == 2562 && numel(unique(configuration)) == 108, ...
    'Unexpected Figaro trial or configuration count.');

nSites = numel(sites);
nTime = numel(tb);
nTrials = numel(trialIndex);
preSamples = tb >= -200 & tb < 0;
lateSamples = tb >= 300 & tb < 500;
assert(nnz(preSamples) == 200 && nnz(lateSamples) == 200, ...
    'Unexpected Figaro spontaneous or late response window.');
sumResponse = zeros(nSites, nTime, 108, 3, 2, 'single');
nResponse = zeros(nSites, nTime, 108, 3, 2, 'uint16');
preTrial = nan(nTrials, nSites);
trialRow = zeros(size(validTrial));
trialRow(trialIndex) = 1:nTrials;
exclusions = site_session_exclusions('F');
siteDayValid = true(nSites, 3);
for i = 1:height(exclusions)
    siteColumn = find(sites == double(exclusions.siteGlobal(i)), 1);
    d = double(exclusions.day(i));
    if ~isempty(siteColumn) && d >= 1 && d <= 3
        siteDayValid(siteColumn, d) = false;
    end
end

for firstTrial = 1:50:numel(validTrial)
    range = firstTrial:min(numel(validTrial), firstTrial + 49);
    kept = find(validTrial(range));
    if isempty(kept)
        continue;
    end
    raw = double(responseMat.normMUA(allSites, range, 1:nTime));
    raw = raw(selection.included, :, :);
    for k = 1:numel(kept)
        j = kept(k);
        row = trialRow(range(j));
        d = day(row);
        q = configuration(row);
        condition = 1 + targetYellow(row);
        values = squeeze(raw(:, j, :));
        values(~siteDayValid(:, d), :) = NaN;
        preTrial(row, :) = mean(values(:, preSamples), 2, 'omitnan')';
        finite = isfinite(values);
        values(~finite) = 0;
        sumResponse(:, :, q, d, condition) = ...
            sumResponse(:, :, q, d, condition) + single(values);
        nResponse(:, :, q, d, condition) = ...
            nResponse(:, :, q, d, condition) + uint16(finite);
    end
end

baselineDay = nan(nSites, 3);
preResidual = preTrial;
for d = 1:3
    baselineDay(:, d) = mean(preTrial(day == d, :), 1, 'omitnan')';
    preResidual(day == d, :) = preTrial(day == d, :) - baselineDay(:, d)';
end
spontaneousSD = std(preResidual, 0, 1, 'omitnan')';
assert(all(isfinite(spontaneousSD) & spontaneousSD > 0), ...
    'At least one Figaro IT site has invalid spontaneous variability.');

yellowSum = zeros(nSites, nTime);
purpleSum = zeros(nSites, nTime);
nConfigurations = zeros(nSites, 1);
pairedLate = nan(108, nSites);
for q = 1:108
    pairYellow = zeros(nSites, nTime);
    pairPurple = zeros(nSites, nTime);
    pairLate = zeros(nSites, 1);
    nDays = zeros(nSites, 1);
    for d = 1:3
        countYellow = double(nResponse(:, :, q, d, 2));
        countPurple = double(nResponse(:, :, q, d, 1));
        complete = all(countYellow > 0 & countPurple > 0, 2);
        if ~any(complete)
            continue;
        end
        responseYellow = double(sumResponse(:, :, q, d, 2));
        responsePurple = double(sumResponse(:, :, q, d, 1));
        responseYellow(complete, :) = ...
            responseYellow(complete, :) ./ countYellow(complete, :);
        responsePurple(complete, :) = ...
            responsePurple(complete, :) ./ countPurple(complete, :);
        pairYellow(complete, :) = pairYellow(complete, :) + ...
            responseYellow(complete, :) - baselineDay(complete, d);
        pairPurple(complete, :) = pairPurple(complete, :) + ...
            responsePurple(complete, :) - baselineDay(complete, d);
        pairLate(complete) = pairLate(complete) + ...
            mean(responseYellow(complete, lateSamples) - ...
            responsePurple(complete, lateSamples), 2);
        nDays(complete) = nDays(complete) + 1;
    end
    complete = nDays > 0;
    yellowSum(complete, :) = yellowSum(complete, :) + ...
        pairYellow(complete, :) ./ nDays(complete);
    purpleSum(complete, :) = purpleSum(complete, :) + ...
        pairPurple(complete, :) ./ nDays(complete);
    pairedLate(q, complete) = pairLate(complete) ./ nDays(complete);
    nConfigurations(complete) = nConfigurations(complete) + 1;
end
assert(all(nConfigurations >= 2), ...
    'A Figaro IT site has too few paired configurations.');
[~, pLate] = ttest(pairedLate, 0, 'Dim', 1);
lateDifference = mean(pairedLate, 1, 'omitnan')';
yellowTarget = yellowSum ./ nConfigurations ./ spontaneousSD;
purpleTarget = purpleSum ./ nConfigurations ./ spontaneousSD;
yellowTarget = movmean(yellowTarget, opt.SmoothMs, 2);
purpleTarget = movmean(purpleTarget, opt.SmoothMs, 2);
yellowFavoring = pLate(:) < 0.05 & lateDifference > 0;
purpleFavoring = pLate(:) < 0.05 & lateDifference < 0;

OUT = struct();
OUT.description = ['Figaro IT paired yellow-target and purple-target ' ...
    'condition responses; this is not an isolated attention-to-color effect.'];
OUT.conditionCaveat = ['Complementary stimuli change overlap color, so ' ...
    'sensory and attention-to-color effects are not separated.'];
OUT.siteIndexGlobal = sites(:);
OUT.siteSelection = selection;
OUT.trialIndex = trialIndex;
OUT.timeMs = tb(:);
OUT.yellowTargetPurpleDistractor = yellowTarget;
OUT.purpleTargetYellowDistractor = purpleTarget;
OUT.spontaneousSD = spontaneousSD;
OUT.blockBaseline = baselineDay;
OUT.pairedLate = pairedLate;
OUT.lateDifference = lateDifference;
OUT.lateEffectSD = lateDifference ./ spontaneousSD;
OUT.pLate = pLate(:);
OUT.yellowFavoringSites = sites(yellowFavoring);
OUT.purpleFavoringSites = sites(purpleFavoring);
OUT.nPairedConfigurations = nConfigurations;
OUT.nCorrectTrials = nTrials;
OUT.smoothMs = opt.SmoothMs;
OUT.baseline = 'Site-specific spontaneous mean subtracted separately for each recording day.';
OUT.selectionWindowMs = [300 500];
OUT.selectionP = 'Uncorrected two-sided p<0.05 across matched configurations.';

if opt.SaveOutputs && ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
if opt.SaveOutputs
    save(fullfile(outputDir, 'Figaro_IT_attended_color_timecourses.mat'), ...
        'OUT', '-v7.3');
end
fig = makeFigure(OUT, yellowFavoring, purpleFavoring);
if opt.SaveOutputs
    print(fig, fullfile(outputDir, 'Figaro_IT_attended_color_timecourses.png'), ...
        '-dpng', '-r180');
end
close(fig);
fprintf('Figaro IT time courses: %d sites, %d trials, %d-%d configurations; late p<0.05: %d yellow, %d purple.\n', ...
    nSites, nTrials, min(nConfigurations), max(nConfigurations), ...
    nnz(yellowFavoring), nnz(purpleFavoring));
end

function fig = makeFigure(OUT, yellowFavoring, purpleFavoring)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1220 850]);
t = OUT.timeMs(:)';
yellow = OUT.yellowTargetPurpleDistractor;
purple = OUT.purpleTargetYellowDistractor;
blueColor = [0.10 0.38 0.76];
redColor = [0.82 0.17 0.15];

subplot(2, 2, 1);
plotGroup(t, yellow, purple, true(size(yellow, 1), 1), ...
    [0.64 0.48 0], [0.42 0.23 0.62], ...
    'Yellow T / purple D', 'Purple T / yellow D');
title(sprintf('All included IT sites (N=%d)', size(yellow, 1)));

subplot(2, 2, 2);
plotGroup(t, yellow, purple, yellowFavoring, ...
    blueColor, redColor, 'Yellow T', 'Yellow D');
title(sprintf('Late yellow-favoring sites (N=%d)', nnz(yellowFavoring)));

subplot(2, 2, 3);
plotGroup(t, purple, yellow, purpleFavoring, ...
    blueColor, redColor, 'Purple T', 'Purple D');
title(sprintf('Late purple-favoring sites (N=%d)', nnz(purpleFavoring)));

subplot(2, 2, 4);
lateSamples = t >= 300 & t < 500;
yellowLate = mean(yellow(:, lateSamples), 2);
eligible = find(yellowFavoring & yellowLate > 0.5);
if isempty(eligible)
    eligible = find(yellowFavoring);
end
if isempty(eligible)
    [~, example] = min(OUT.pLate);
else
    [~, best] = min(OUT.pLate(eligible));
    example = eligible(best);
end
plot(t, yellow(example, :), 'Color', blueColor, 'LineWidth', 2); hold on;
plot(t, purple(example, :), 'Color', redColor, 'LineWidth', 2);
xline(0, 'k--'); yline(0, 'k:');
xlim([t(1) t(end)]);
xlabel('Time from stimulus onset (ms)');
ylabel('Response (spontaneous SD)');
legend({'Yellow T', 'Yellow D'}, 'Location', 'northwest');
title(sprintf('Example site %d', OUT.siteIndexGlobal(example)));

annotation(fig, 'textbox', [0.08 0.002 0.84 0.04], ...
    'String', sprintf(['%g-ms boxcar; paired by configuration and day. ' ...
    'The overlap changes color between T/D conditions.'], OUT.smoothMs), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 9, 'Color', [0.35 0.35 0.35]);
end

function plotGroup(t, first, second, useSite, firstColor, secondColor, ...
        firstLabel, secondLabel)
n = nnz(useSite);
hold on;
if n == 0
    text(0.5, 0.5, 'No sites at uncorrected p<0.05', ...
        'Units', 'normalized', 'HorizontalAlignment', 'center');
else
    firstMean = mean(first(useSite, :), 1, 'omitnan');
    secondMean = mean(second(useSite, :), 1, 'omitnan');
    firstSEM = std(first(useSite, :), 0, 1, 'omitnan') / sqrt(n);
    secondSEM = std(second(useSite, :), 0, 1, 'omitnan') / sqrt(n);
    fill([t fliplr(t)], [firstMean + firstSEM fliplr(firstMean - firstSEM)], ...
        firstColor, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    fill([t fliplr(t)], [secondMean + secondSEM fliplr(secondMean - secondSEM)], ...
        secondColor, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    plot(t, firstMean, 'Color', firstColor, 'LineWidth', 2);
    plot(t, secondMean, 'Color', secondColor, 'LineWidth', 2);
end
xline(0, 'k--'); yline(0, 'k:');
xlim([t(1) t(end)]);
xlabel('Time from stimulus onset (ms)');
ylabel('Response (spontaneous SD)');
if n > 0
    legend({firstLabel, secondLabel}, 'Location', 'northwest');
end
end
