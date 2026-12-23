function OUT = Analyze_Nilson_IT_Attended_Color_Consistency(varargin)
%ANALYZE_NILSON_IT_ATTENDED_COLOR_CONSISTENCY Effects by matched stimulus pair.
% Compare matched yellow-target and purple-target stimuli within recording
% day. Paired displays also differ in overlap color, so the difference is
% not an isolated attention-to-color effect.

p = inputParser;
p.addParameter('SiteGlobal', 910, ...
    @(x) isnumeric(x) && isscalar(x) && x == floor(x));
p.addParameter('ResultFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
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
saved = load(resultFile, 'OUT');
previous = saved.OUT;
siteColumn = find(double(previous.siteIndexGlobal(:)) == opt.SiteGlobal, 1);
assert(~isempty(siteColumn), 'Site %d is not in the established IT set.', ...
    opt.SiteGlobal);

dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
trialMat = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
responseMat = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
ALLMAT = double(trialMat.ALLMAT);
tb = double(trialMat.tb);
tb = tb(:);
lateSamples = find(tb >= 300 & tb < 500);
preSamples = find(tb >= -200 & tb < 0);
assert(numel(lateSamples) == 200 && numel(preSamples) == 200, ...
    'Unexpected Nilson response time base.');
stimulus = ALLMAT(:, 1);
valid = ALLMAT(:, 9) == 1 & ismember(ALLMAT(:, 11), [1 2]) & ...
    isfinite(stimulus) & stimulus == floor(stimulus) & ...
    stimulus >= 1 & stimulus <= 384;
assert(isequal(find(valid), double(previous.trialIndex(:))), ...
    'Correct trials differ from the previous Nilson IT analysis.');
day = ALLMAT(:, 11);
position = mod(stimulus(valid) - 1, 8) + 1;
pairWithinBlock = [1 2 3 4 2 1 4 3];
configuration = nan(size(stimulus));
configuration(valid) = 4 * floor((stimulus(valid) - 1) / 8) + ...
    pairWithinBlock(position(:))';
targetYellow = false(size(stimulus));
targetYellow(valid) = position >= 5;

rawLate = squeeze(double(responseMat.normMUA( ...
    opt.SiteGlobal, 1:numel(stimulus), lateSamples)));
rawPre = squeeze(double(responseMat.normMUA( ...
    opt.SiteGlobal, 1:numel(stimulus), preSamples)));
lateResponse = mean(rawLate, 2, 'omitnan');
preResponse = mean(rawPre, 2, 'omitnan');
baselineByDay = nan(1, 2);
for d = 1:2
    baselineByDay(d) = mean(preResponse(valid & day == d), 'omitnan');
end

yellowByDay = nan(192, 2);
purpleByDay = nan(192, 2);
nYellowByDay = zeros(192, 2);
nPurpleByDay = zeros(192, 2);
for q = 1:192
    for d = 1:2
        yellowTrials = valid & configuration == q & day == d & targetYellow;
        purpleTrials = valid & configuration == q & day == d & ~targetYellow;
        if ~any(yellowTrials) || ~any(purpleTrials)
            continue;
        end
        nYellowByDay(q, d) = nnz(yellowTrials);
        nPurpleByDay(q, d) = nnz(purpleTrials);
        yellowByDay(q, d) = ...
            mean(lateResponse(yellowTrials), 'omitnan') - baselineByDay(d);
        purpleByDay(q, d) = ...
            mean(lateResponse(purpleTrials), 'omitnan') - baselineByDay(d);
    end
end

yellow = mean(yellowByDay, 2, 'omitnan');
purple = mean(purpleByDay, 2, 'omitnan');
difference = yellow - purple;
differenceByDay = yellowByDay - purpleByDay;
paired = isfinite(difference);
sharedDays = all(isfinite(differenceByDay), 2);
strict = sharedDays & all(nYellowByDay >= 2 & nPurpleByDay >= 2, 2);
spontaneousSD = double(previous.spontaneousSD(siteColumn));
[~, pairedP] = ttest(difference(paired), 0);
assert(nnz(paired) == double(previous.nPairedConfigurations(siteColumn)) && ...
    abs(mean(difference(paired)) - ...
    double(previous.lateDifference(siteColumn))) < 1e-8 && ...
    abs(pairedP - double(previous.pLate(siteColumn))) < 1e-8, ...
    'Pair contrasts do not reproduce the saved Nilson IT result.');

OUT = struct();
OUT.siteGlobal = opt.SiteGlobal;
OUT.windowMs = [300 500];
OUT.conditionCaveat = previous.conditionCaveat;
OUT.pairIndex = (1:192)';
OUT.stimulusQuartet = ceil(OUT.pairIndex / 2);
OUT.yellowResponseSD = yellow / spontaneousSD;
OUT.purpleResponseSD = purple / spontaneousSD;
OUT.yellowMinusPurpleSD = difference / spontaneousSD;
OUT.dayDifferenceSD = differenceByDay / spontaneousSD;
OUT.nYellowByDay = nYellowByDay;
OUT.nPurpleByDay = nPurpleByDay;
OUT.paired = paired;
OUT.sharedDays = sharedDays;
OUT.strictTwoTrialsEachConditionEachDay = strict;
OUT.nPositive = nnz(difference(paired) > 0);
OUT.nNegative = nnz(difference(paired) < 0);
OUT.nStrictPositive = nnz(difference(strict) > 0);
OUT.nStrictNegative = nnz(difference(strict) < 0);
OUT.nBothDaysPositive = nnz(all(differenceByDay(sharedDays, :) > 0, 2));
OUT.nBothDaysNegative = nnz(all(differenceByDay(sharedDays, :) < 0, 2));
OUT.nMixedDays = nnz(prod(differenceByDay(sharedDays, :), 2) < 0);
OUT.dayCorrelation = corr(differenceByDay(sharedDays, 1), ...
    differenceByDay(sharedDays, 2));
OUT.pairedP = pairedP;
OUT.spontaneousSD = spontaneousSD;
OUT.baselineByDay = baselineByDay;

baseName = sprintf('Nilson_IT_site%d_attended_color_consistency', ...
    opt.SiteGlobal);
if opt.SaveOutputs && ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
if opt.SaveOutputs
    save(fullfile(outputDir, [baseName '.mat']), 'OUT');
    T = table(OUT.pairIndex, OUT.stimulusQuartet, ...
        OUT.yellowResponseSD, ...
        OUT.purpleResponseSD, OUT.yellowMinusPurpleSD, ...
        OUT.dayDifferenceSD(:, 1), OUT.dayDifferenceSD(:, 2), ...
        nYellowByDay(:, 1), nPurpleByDay(:, 1), ...
        nYellowByDay(:, 2), nPurpleByDay(:, 2), strict, ...
        'VariableNames', {'pairIndex', 'stimulusQuartet', ...
        'yellowResponseSD', ...
        'purpleResponseSD', 'yellowMinusPurpleSD', ...
        'day1DifferenceSD', 'day2DifferenceSD', ...
        'day1YellowTrials', 'day1PurpleTrials', ...
        'day2YellowTrials', 'day2PurpleTrials', ...
        'strictTwoTrialsEachConditionEachDay'});
    writetable(T, fullfile(outputDir, [baseName '.csv']));
end
fig = makeFigure(OUT);
if opt.SaveOutputs
    print(fig, fullfile(outputDir, [baseName '.png']), '-dpng', '-r180');
    print(fig, fullfile(outputDir, [baseName '.svg']), '-dsvg');
end
close(fig);
fprintf(['Nilson IT site %d: %d/%d matched pairs yellow > purple; ' ...
    'shared days %d (both + %d, both - %d, mixed %d), r=%.3f; ' ...
    'strict %d/%d yellow > purple.\n'], opt.SiteGlobal, ...
    OUT.nPositive, nnz(paired), nnz(sharedDays), ...
    OUT.nBothDaysPositive, OUT.nBothDaysNegative, ...
    OUT.nMixedDays, OUT.dayCorrelation, ...
    OUT.nStrictPositive, nnz(strict));
end

function fig = makeFigure(S)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1500 530]);
yellowColor = [0.66 0.51 0];
purpleColor = [0.42 0.22 0.62];
neutralColor = [0.55 0.55 0.55];
positive = S.paired & S.yellowMinusPurpleSD > 0;
negative = S.paired & S.yellowMinusPurpleSD < 0;

subplot(1, 3, 1);
scatter(S.purpleResponseSD(positive), S.yellowResponseSD(positive), ...
    18, yellowColor, 'filled'); hold on;
scatter(S.purpleResponseSD(negative), S.yellowResponseSD(negative), ...
    18, purpleColor, 'filled');
lims = [min([S.purpleResponseSD(S.paired); S.yellowResponseSD(S.paired)]) ...
    max([S.purpleResponseSD(S.paired); S.yellowResponseSD(S.paired)])];
pad = 0.06 * diff(lims);
lims = lims + [-pad pad];
plot(lims, lims, 'k--', 'LineWidth', 1);
axis equal;
xlim(lims); ylim(lims);
xlabel('Purple target response (spontaneous SD)');
ylabel('Yellow target response (spontaneous SD)');
title(sprintf('Matched pair means | %d/%d yellow greater', ...
    S.nPositive, nnz(S.paired)));

subplot(1, 3, 2);
scatter(S.pairIndex(positive), S.yellowMinusPurpleSD(positive), ...
    20, yellowColor, 'filled'); hold on;
scatter(S.pairIndex(negative), S.yellowMinusPurpleSD(negative), ...
    20, purpleColor, 'filled');
yline(0, 'k-');
xlim([0 193]);
xlabel('Matched-pair index');
ylabel('Yellow minus purple (spontaneous SD)');
title(sprintf('All %d matched pairs', nnz(S.paired)));

subplot(1, 3, 3);
d = S.dayDifferenceSD;
bothPositive = S.sharedDays & all(d > 0, 2);
bothNegative = S.sharedDays & all(d < 0, 2);
mixed = S.sharedDays & ~(bothPositive | bothNegative);
scatter(d(mixed, 1), d(mixed, 2), 20, neutralColor, 'filled'); hold on;
scatter(d(bothPositive, 1), d(bothPositive, 2), ...
    20, yellowColor, 'filled');
scatter(d(bothNegative, 1), d(bothNegative, 2), ...
    20, purpleColor, 'filled');
xline(0, 'k:'); yline(0, 'k:');
lim = max(abs(d(S.sharedDays, :)), [], 'all') * 1.08;
xlim([-lim lim]); ylim([-lim lim]);
axis square;
xlabel('Day 1 difference (spontaneous SD)');
ylabel('Day 2 difference (spontaneous SD)');
title(sprintf('Both days | N=%d, r=%.2f', ...
    nnz(S.sharedDays), S.dayCorrelation));

annotation(fig, 'textbox', [0.08 0.005 0.84 0.055], ...
    'String', sprintf(['Site %d | 300-500 ms | stricter set: %d/%d ' ...
    'yellow greater (at least 2 trials per condition per day). ' ...
    'Overlap color also differs.'], S.siteGlobal, ...
    S.nStrictPositive, nnz(S.strictTwoTrialsEachConditionEachDay)), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 9, 'Color', [0.35 0.35 0.35]);
end
