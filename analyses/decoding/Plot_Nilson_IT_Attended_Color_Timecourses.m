function OUT = Plot_Nilson_IT_Attended_Color_Timecourses(varargin)
%PLOT_NILSON_IT_ATTENDED_COLOR_TIMECOURSES T/D color-condition responses.
% Uses the established Nilson IT functional site set and the late-window
% significance groups from Analyze_IT_Attended_Color_Global_N. Responses
% are balanced within configuration and recording day before site averaging.

p = inputParser;
p.addParameter('ResultFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SmoothMs', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
resultFile = char(opt.ResultFile);
if isempty(resultFile)
    resultFile = fullfile(cfg.resultsDir, ...
        'Nilson_IT_attended_color_global', ...
        'Nilson_IT_attended_color_global.mat');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fileparts(resultFile);
end
assert(isfile(resultFile), 'Missing attended-color result: %s', resultFile);
saved = load(resultFile, 'OUT');
S = saved.OUT;
selection = IT_functional_inclusion_N( ...
    'Monkey', 'N', 'VisualSNRThreshold', 0.7);
sites = double(selection.siteIndexGlobal(selection.included));
assert(isequal(sites(:), double(S.siteIndexGlobal(:))), ...
    'The saved result does not match the current IT inclusion set.');
assert(all(diff(double(selection.siteIndexGlobal(:))) == 1), ...
    'The full IT channel range must be contiguous for partial matfile reads.');

dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
trialMat = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
responseMat = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
ALLMAT = double(trialMat.ALLMAT);
tb = double(trialMat.tb);
tb = tb(:)';
assert(isequal(diff(tb), ones(1, numel(tb) - 1)), ...
    'SmoothMs assumes one millisecond per time sample.');

stimulusAll = double(ALLMAT(:, 1));
validTrial = ALLMAT(:, 9) == 1 & ismember(ALLMAT(:, 11), [1 2]) & ...
    isfinite(stimulusAll) & stimulusAll == floor(stimulusAll) & ...
    stimulusAll >= 1 & stimulusAll <= 384;
trialIndex = find(validTrial);
assert(isequal(trialIndex(:), double(S.trialIndex(:))), ...
    'The available correct trials differ from the saved analysis.');
stimulus = stimulusAll(trialIndex);
day = double(ALLMAT(trialIndex, 11));
position = mod(stimulus - 1, 8) + 1;
targetYellow = position >= 5;
pairWithinBlock = [1 2 3 4 2 1 4 3];
withinBlock = pairWithinBlock(position(:));
configuration = 4 * floor((stimulus - 1) / 8) + withinBlock(:);

nSites = numel(sites);
nTime = numel(tb);
nTrials = numel(trialIndex);
siteDayValid = true(nSites, 2);
exclusions = site_session_exclusions('N');
for exclusion = 1:height(exclusions)
    siteColumn = find(sites == double(exclusions.siteGlobal(exclusion)), 1);
    if ~isempty(siteColumn)
        siteDayValid(siteColumn, double(exclusions.day(exclusion))) = false;
    end
end

% Accumulate correct trials separately for each matched configuration, day,
% and attended color. Counts also handle any non-finite time samples.
sumResponse = zeros(nSites, nTime, 192, 2, 2, 'single');
nResponse = zeros(nSites, nTime, 192, 2, 2, 'uint16');
trialRow = zeros(size(validTrial));
trialRow(trialIndex) = 1:nTrials;
allSites = double(selection.siteIndexGlobal(:));
for firstTrial = 1:50:numel(validTrial)
    lastTrial = min(numel(validTrial), firstTrial + 49);
    range = firstTrial:lastTrial;
    kept = validTrial(range);
    if ~any(kept)
        continue;
    end
    raw = double(responseMat.normMUA(allSites, range, 1:nTime));
    raw = raw(selection.included, :, :);
    localTrials = find(kept);
    for k = 1:numel(localTrials)
        j = localTrials(k);
        row = trialRow(range(j));
        d = day(row);
        q = configuration(row);
        condition = 1 + targetYellow(row);
        values = squeeze(raw(:, j, :));
        values(~siteDayValid(:, d), :) = NaN;
        finite = isfinite(values);
        values(~finite) = 0;
        sumResponse(:, :, q, d, condition) = ...
            sumResponse(:, :, q, d, condition) + single(values);
        nResponse(:, :, q, d, condition) = ...
            nResponse(:, :, q, d, condition) + uint16(finite);
    end
end

yellowSum = zeros(nSites, nTime);
purpleSum = zeros(nSites, nTime);
nConfigurations = zeros(nSites, 1);
for q = 1:192
    pairYellow = zeros(nSites, nTime);
    pairPurple = zeros(nSites, nTime);
    nDays = zeros(nSites, 1);
    for d = 1:2
        countYellow = double(nResponse(:, :, q, d, 2));
        countPurple = double(nResponse(:, :, q, d, 1));
        complete = all(countYellow > 0 & countPurple > 0, 2);
        if ~any(complete)
            continue;
        end
        responseYellow = double(sumResponse(:, :, q, d, 2));
        responsePurple = double(sumResponse(:, :, q, d, 1));
        pairYellow(complete, :) = pairYellow(complete, :) + ...
            responseYellow(complete, :) ./ countYellow(complete, :);
        pairPurple(complete, :) = pairPurple(complete, :) + ...
            responsePurple(complete, :) ./ countPurple(complete, :);
        nDays(complete) = nDays(complete) + 1;
    end
    complete = nDays > 0;
    yellowSum(complete, :) = yellowSum(complete, :) + ...
        pairYellow(complete, :) ./ nDays(complete);
    purpleSum(complete, :) = purpleSum(complete, :) + ...
        pairPurple(complete, :) ./ nDays(complete);
    nConfigurations(complete) = nConfigurations(complete) + 1;
end
assert(isequal(nConfigurations(:), double(S.nPairedConfigurations(:))), ...
    'Time-course and late-window analyses have different paired coverage.');

yellowTarget = yellowSum ./ nConfigurations;
purpleTarget = purpleSum ./ nConfigurations;
preSamples = tb >= -200 & tb < 0;
sharedBaseline = mean(0.5 * (yellowTarget(:, preSamples) + ...
    purpleTarget(:, preSamples)), 2);
yellowTarget = (yellowTarget - sharedBaseline) ./ double(S.spontaneousSD(:));
purpleTarget = (purpleTarget - sharedBaseline) ./ double(S.spontaneousSD(:));
yellowTarget = movmean(yellowTarget, opt.SmoothMs, 2);
purpleTarget = movmean(purpleTarget, opt.SmoothMs, 2);

yellowFavoring = S.pLate < 0.05 & S.lateDifference > 0;
purpleFavoring = S.pLate < 0.05 & S.lateDifference < 0;
OUT = struct();
OUT.description = ['Nilson IT matched yellow-target/purple-target ' ...
    'condition time courses, retaining the established functional IT set.'];
OUT.conditionCaveat = S.conditionCaveat;
OUT.siteIndexGlobal = sites(:);
OUT.timeMs = tb(:);
OUT.yellowTargetPurpleDistractor = yellowTarget;
OUT.purpleTargetYellowDistractor = purpleTarget;
OUT.yellowFavoringSites = sites(yellowFavoring);
OUT.purpleFavoringSites = sites(purpleFavoring);
OUT.nPairedConfigurations = nConfigurations;
OUT.smoothMs = opt.SmoothMs;
OUT.baseline = 'Common mean of both conditions at -200 to 0 ms per site.';
OUT.normalization = 'Each site divided by its spontaneous trial SD from the late-window analysis.';
OUT.selectionWindowMs = [300 500];
OUT.selectionP = 'Uncorrected two-sided p<0.05 across matched configurations.';

if opt.SaveOutputs
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    save(fullfile(outputDir, 'Nilson_IT_attended_color_timecourses.mat'), ...
        'OUT', '-v7.3');
end
fig = makeFigure(OUT, yellowFavoring, purpleFavoring);
if opt.SaveOutputs
    print(fig, fullfile(outputDir, 'Nilson_IT_attended_color_timecourses.png'), ...
        '-dpng', '-r180');
end
close(fig);
fprintf('Nilson IT time courses: %d sites; yellow-favoring %d; purple-favoring %d.\n', ...
    nSites, nnz(yellowFavoring), nnz(purpleFavoring));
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
example = find(OUT.siteIndexGlobal == 910, 1);
assert(~isempty(example), 'Example IT site 910 is missing.');
plot(t, yellow(example, :), 'Color', blueColor, 'LineWidth', 2); hold on;
plot(t, purple(example, :), 'Color', redColor, 'LineWidth', 2);
xline(0, 'k--'); yline(0, 'k:');
xlim([t(1) t(end)]);
xlabel('Time from stimulus onset (ms)');
ylabel('Response (spontaneous SD)');
legend({'Yellow T', 'Yellow D'}, 'Location', 'northwest');
title('Example site 910');

annotation(fig, 'textbox', [0.08 0.002 0.84 0.04], ...
    'String', ['15-ms boxcar; paired by configuration and day. ' ...
    'The overlap changes color between T/D conditions.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 9, 'Color', [0.35 0.35 0.35]);
end

function plotGroup(t, first, second, useSite, firstColor, secondColor, ...
        firstLabel, secondLabel)
n = nnz(useSite);
assert(n > 0, 'A requested plot group has no sites.');
firstMean = mean(first(useSite, :), 1, 'omitnan');
secondMean = mean(second(useSite, :), 1, 'omitnan');
firstSEM = std(first(useSite, :), 0, 1, 'omitnan') / sqrt(n);
secondSEM = std(second(useSite, :), 0, 1, 'omitnan') / sqrt(n);
hold on;
fill([t fliplr(t)], [firstMean + firstSEM fliplr(firstMean - firstSEM)], ...
    firstColor, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
fill([t fliplr(t)], [secondMean + secondSEM fliplr(secondMean - secondSEM)], ...
    secondColor, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
plot(t, firstMean, 'Color', firstColor, 'LineWidth', 2);
plot(t, secondMean, 'Color', secondColor, 'LineWidth', 2);
xline(0, 'k--'); yline(0, 'k:');
xlim([t(1) t(end)]);
xlabel('Time from stimulus onset (ms)');
ylabel('Response (spontaneous SD)');
legend({firstLabel, secondLabel}, 'Location', 'northwest');
end
