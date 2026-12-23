function OUT = Compare_color_proximity_measures_IT(varargin)
%COMPARE_COLOR_PROXIMITY_MEASURES_IT Compare raw and relative RF proximity.
%
% The old predictor is dPurple-dYellow. The new bounded predictor is:
%
%   (dPurple-dYellow) / (dPurple+dYellow)
%
% Both are evaluated on the same target-balanced complementary color
% configurations and late-window IT responses. Repeated cross-validation
% measures standalone explained variance and variance added beyond color
% direction tuning.

p = inputParser;
p.addParameter('NumFolds', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('RandomSeed', 140926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinPairs', 80, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 8 && x == floor(x));
p.addParameter('VarianceFloorFraction', 1e-3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
directionFile = fullfile(cfg.resultsDir, ...
    'Color_direction_tuning_IT_respSNR0p7_N.mat');
nearestFile = fullfile(cfg.resultsDir, ...
    'Color_tuning_IT_nearest_curve_respSNR0p7_N.mat');
assert(isfile(directionFile), 'Missing %s.', directionFile);
assert(isfile(nearestFile), 'Missing %s.', nearestFile);

D = load(directionFile, 'OUT');
N = load(nearestFile, 'OUT');
D = D.OUT;
N = N.OUT;
validateSources(D, N);

sites = intersect(double(D.siteIndexLocal(:)), ...
    double(N.siteIndexLocal(:)), 'stable');
nSites = numel(sites);
nPairs = size(D.complementaryConfigurations, 1);
foldIndex = makeFoldIndex(nPairs, opt);
modelNames = {'Raw','Relative','Raw+Relative','Direction', ...
    'Direction+Raw','Direction+Relative','Direction+Raw+Relative'};
nModels = numel(modelNames);
cvByRepeat = nan(nSites, nModels, opt.NumRepeats);
rawPredictor = nan(nSites, nPairs);
relativePredictor = nan(nSites, nPairs);
predictorCorrelation = nan(nSites, 1);
bothZeroFraction = nan(nSites, 1);
nValidPairs = zeros(nSites, 1);

fprintf('\nComparing IT color-proximity measures on %d matched sites.\n', nSites);
for row = 1:nSites
    data = buildSiteData(sites(row), D, N);
    models = {data.raw, data.relative, [data.raw data.relative], ...
        data.direction, [data.direction data.raw], ...
        [data.direction data.relative], ...
        [data.direction data.raw data.relative]};
    [cv, valid] = crossValidatedModels( ...
        data.response, data.variance, models, foldIndex, opt);
    cvByRepeat(row, :, :) = reshape(cv, [1 nModels opt.NumRepeats]);
    rawPredictor(row, :) = data.raw(:)';
    relativePredictor(row, :) = data.relative(:)';
    predictorCorrelation(row) = corr(data.raw(valid), data.relative(valid));
    bothZeroFraction(row) = data.bothZeroFraction;
    nValidPairs(row) = nnz(valid);
end

cvMean = mean(cvByRepeat, 3, 'omitnan');
idx = modelIndex(modelNames);
standaloneDifference = cvMean(:, idx.relative) - cvMean(:, idx.raw);
incrementRawBeyondDirection = ...
    cvMean(:, idx.directionRaw) - cvMean(:, idx.direction);
incrementRelativeBeyondDirection = ...
    cvMean(:, idx.directionRelative) - cvMean(:, idx.direction);
uniqueRawBeyondDirectionRelative = ...
    cvMean(:, idx.full) - cvMean(:, idx.directionRelative);
uniqueRelativeBeyondDirectionRaw = ...
    cvMean(:, idx.full) - cvMean(:, idx.directionRaw);

shapleyRaw = 0.5 * (cvMean(:, idx.raw) + ...
    cvMean(:, idx.rawRelative) - cvMean(:, idx.relative));
shapleyRelative = 0.5 * (cvMean(:, idx.relative) + ...
    cvMean(:, idx.rawRelative) - cvMean(:, idx.raw));
assert(max(abs(shapleyRaw + shapleyRelative - ...
    cvMean(:, idx.rawRelative)), [], 'omitnan') < 1e-10, ...
    'Raw/relative Shapley contributions do not sum to full CV R-squared.');

OUT = struct();
OUT.description = ['Repeated cross-validated comparison of raw signed ' ...
    'nearest-curve distance and bounded relative nearest-curve proximity in IT.'];
OUT.monkey = 'Mr Nilson';
OUT.window = 'late 300-500 ms';
OUT.rawDefinition = 'dPurple - dYellow';
OUT.relativeDefinition = '(dPurple - dYellow) / (dPurple + dYellow)';
OUT.zeroDenominatorPolicy = ['When both distances are zero, relative ' ...
    'proximity is set to zero because the color assignment is ambiguous.'];
OUT.pairDefinition = ['Each predictor is averaged over the two target ' ...
    'assignments per color configuration, then configuration A minus B is used.'];
OUT.responseDefinition = ['Target-balanced configuration-A-minus-B response ' ...
    'in spontaneous-SD units.'];
OUT.cvDefinition = ['Weighted repeated K-fold prediction across 96 configuration ' ...
    'pairs; predictor scaling is estimated from training pairs only.'];
OUT.options = opt;
OUT.sourceFiles = struct('direction', directionFile, 'nearest', nearestFile);
OUT.siteIndexLocal = sites;
OUT.siteIndexGlobal = N.siteIndexGlobal( ...
    arrayfun(@(s) find(double(N.siteIndexLocal(:)) == s, 1), sites));
OUT.modelNames = modelNames;
OUT.foldIndex = foldIndex;
OUT.cvRSquaredByModelRepeat = cvByRepeat;
OUT.cvRSquaredByModel = cvMean;
OUT.rawPairPredictor = rawPredictor;
OUT.relativePairPredictor = relativePredictor;
OUT.predictorCorrelation = predictorCorrelation;
OUT.bothZeroStimulusFraction = bothZeroFraction;
OUT.nValidPairs = nValidPairs;
OUT.relativeMinusRawCVRSquared = standaloneDifference;
OUT.incrementRawBeyondDirection = incrementRawBeyondDirection;
OUT.incrementRelativeBeyondDirection = incrementRelativeBeyondDirection;
OUT.uniqueRawBeyondDirectionRelative = uniqueRawBeyondDirectionRelative;
OUT.uniqueRelativeBeyondDirectionRaw = uniqueRelativeBeyondDirectionRaw;
OUT.shapleyRaw = shapleyRaw;
OUT.shapleyRelative = shapleyRelative;
OUT.summary = buildSummary(OUT, idx);
OUT.siteTable = buildSiteTable(OUT, idx);

stem = 'Color_proximity_raw_vs_relative_IT_300to500ms_N';
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.siteFile = fullfile(cfg.resultsDir, [stem '_sites.csv']);

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, idx);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(OUT.summary, OUT.summaryFile);
    writetable(OUT.siteTable, OUT.siteFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r190');
    end
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s\n', OUT.summaryFile);
    fprintf('Saved %s\n', OUT.siteFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end

printSummary(OUT, idx);
end

function validateSources(D, N)
requiredDirection = {'siteIndexLocal','siteIndexGlobal','configurationStimuli', ...
    'complementaryConfigurations','configurationThetaDeg', ...
    'configurationResponse','configurationVariance'};
requiredNearest = {'siteIndexLocal','siteIndexGlobal','distanceYellowPx', ...
    'distancePurplePx'};
for field = requiredDirection
    assert(isfield(D, field{1}), 'Direction output lacks %s.', field{1});
end
for field = requiredNearest
    assert(isfield(N, field{1}), 'Nearest output lacks %s.', field{1});
end
assert(size(D.configurationStimuli, 1) == 192 && ...
    size(D.complementaryConfigurations, 1) == 96, ...
    'Expected 192 target-balanced configurations and 96 complementary pairs.');
assert(size(N.distanceYellowPx, 2) == 384 && ...
    isequal(size(N.distanceYellowPx), size(N.distancePurplePx)), ...
    'Nearest-distance arrays must have 384 matched stimulus columns.');
end

function foldIndex = makeFoldIndex(nPairs, opt)
oldState = rng;
cleanup = onCleanup(@() rng(oldState));
rng(opt.RandomSeed, 'twister');
foldIndex = zeros(nPairs, opt.NumRepeats);
for repeat = 1:opt.NumRepeats
    permutation = randperm(nPairs);
    labels = mod((0:nPairs-1)', opt.NumFolds) + 1;
    foldIndex(permutation, repeat) = labels;
end
end

function data = buildSiteData(site, D, N)
directionRow = find(double(D.siteIndexLocal(:)) == site, 1);
nearestRow = find(double(N.siteIndexLocal(:)) == site, 1);
assert(~isempty(directionRow) && ~isempty(nearestRow), ...
    'Site %d is absent from one source file.', site);

pairA = double(D.complementaryConfigurations(:, 1));
pairB = double(D.complementaryConfigurations(:, 2));
configurationStimuli = double(D.configurationStimuli);
configurationResponse = squeeze(double( ...
    D.configurationResponse(directionRow, :, 3)))';
configurationVariance = squeeze(double( ...
    D.configurationVariance(directionRow, :, 3)))';
data.response = configurationResponse(pairA) - configurationResponse(pairB);
data.variance = configurationVariance(pairA) + configurationVariance(pairB);

dYellow = double(N.distanceYellowPx(nearestRow, :))';
dPurple = double(N.distancePurplePx(nearestRow, :))';
rawStimulus = dPurple - dYellow;
denominator = dPurple + dYellow;
relativeStimulus = zeros(size(rawStimulus));
defined = isfinite(denominator) & denominator > 0;
relativeStimulus(defined) = rawStimulus(defined) ./ denominator(defined);
relativeStimulus(~isfinite(rawStimulus) | ~isfinite(denominator)) = NaN;
assert(all(abs(relativeStimulus(isfinite(relativeStimulus))) <= 1 + 1e-12), ...
    'Relative color proximity lies outside [-1,1].');

rawConfiguration = configurationMean(rawStimulus, configurationStimuli);
relativeConfiguration = configurationMean(relativeStimulus, configurationStimuli);
data.raw = rawConfiguration(pairA) - rawConfiguration(pairB);
data.relative = relativeConfiguration(pairA) - relativeConfiguration(pairB);
theta = double(D.configurationThetaDeg(pairA));
data.direction = [cosd(theta), sind(theta)];
data.bothZeroFraction = mean(denominator == 0, 'omitnan');
end

function configurationValue = configurationMean(stimulusValue, configurationStimuli)
configurationValue = 0.5 * (stimulusValue(configurationStimuli(:, 1)) + ...
    stimulusValue(configurationStimuli(:, 2)));
end

function [cvByModel, valid] = crossValidatedModels( ...
        response, variance, models, foldIndex, opt)
response = double(response(:));
variance = double(variance(:));
allPredictors = [];
for model = 1:numel(models)
    allPredictors = [allPredictors, double(models{model})]; %#ok<AGROW>
end
valid = isfinite(response) & isfinite(variance) & variance >= 0 & ...
    all(isfinite(allPredictors), 2);
assert(nnz(valid) >= opt.MinPairs, 'Only %d complete pairs.', nnz(valid));

positiveVariance = variance(valid & variance > 0);
if isempty(positiveVariance)
    varianceFloor = 1e-6;
else
    varianceFloor = max(median(positiveVariance) * ...
        opt.VarianceFloorFraction, 1e-6);
end
weight = 1 ./ max(variance, varianceFloor);
nModels = numel(models);
nRepeats = size(foldIndex, 2);
cvByModel = nan(nModels, nRepeats);

for repeat = 1:nRepeats
    sseNull = 0;
    sse = zeros(nModels, 1);
    for fold = 1:opt.NumFolds
        test = valid & foldIndex(:, repeat) == fold;
        train = valid & foldIndex(:, repeat) ~= fold;
        assert(any(test) && any(train), 'Empty train or test fold.');
        nullMean = sum(weight(train) .* response(train)) / sum(weight(train));
        nullResidual = response(test) - nullMean;
        sseNull = sseNull + sum(weight(test) .* nullResidual.^2);

        for model = 1:nModels
            xTrain = double(models{model}(train, :));
            xTest = double(models{model}(test, :));
            [xTrain, xTest] = weightedStandardize( ...
                xTrain, xTest, weight(train));
            designTrain = [ones(nnz(train), 1), xTrain];
            designTest = [ones(nnz(test), 1), xTest];
            sqrtWeight = sqrt(weight(train));
            coefficient = pinv(designTrain .* sqrtWeight) * ...
                (response(train) .* sqrtWeight);
            residual = response(test) - designTest * coefficient;
            sse(model) = sse(model) + sum(weight(test) .* residual.^2);
        end
    end
    assert(isfinite(sseNull) && sseNull > 0, ...
        'Cross-validation null error is invalid.');
    cvByModel(:, repeat) = 1 - sse / sseNull;
end
end

function [trainZ, testZ] = weightedStandardize(trainX, testX, weight)
mu = sum(trainX .* weight, 1) ./ sum(weight);
centered = trainX - mu;
scale = sqrt(sum(centered.^2 .* weight, 1) ./ sum(weight));
keep = isfinite(scale) & scale > 1e-10;
assert(any(keep), 'Training predictors have no variance.');
trainZ = centered(:, keep) ./ scale(keep);
testZ = (testX(:, keep) - mu(keep)) ./ scale(keep);
end

function idx = modelIndex(modelNames)
idx = struct();
idx.raw = find(strcmp(modelNames, 'Raw'));
idx.relative = find(strcmp(modelNames, 'Relative'));
idx.rawRelative = find(strcmp(modelNames, 'Raw+Relative'));
idx.direction = find(strcmp(modelNames, 'Direction'));
idx.directionRaw = find(strcmp(modelNames, 'Direction+Raw'));
idx.directionRelative = find(strcmp(modelNames, 'Direction+Relative'));
idx.full = find(strcmp(modelNames, 'Direction+Raw+Relative'));
end

function T = buildSummary(OUT, idx)
cv = OUT.cvRSquaredByModel;
measure = ["Raw distance"; "Relative distance"];
medianStandaloneR2Pct = 100 * [median(cv(:, idx.raw), 'omitnan'); ...
    median(cv(:, idx.relative), 'omitnan')];
meanStandaloneR2Pct = 100 * [mean(cv(:, idx.raw), 'omitnan'); ...
    mean(cv(:, idx.relative), 'omitnan')];
positiveStandaloneSites = [nnz(cv(:, idx.raw) > 0); ...
    nnz(cv(:, idx.relative) > 0)];
medianPositiveStandaloneR2Pct = 100 * ...
    [median(cv(cv(:, idx.raw) > 0, idx.raw), 'omitnan'); ...
    median(cv(cv(:, idx.relative) > 0, idx.relative), 'omitnan')];
meanPositiveStandaloneR2Pct = 100 * ...
    [mean(cv(cv(:, idx.raw) > 0, idx.raw), 'omitnan'); ...
    mean(cv(cv(:, idx.relative) > 0, idx.relative), 'omitnan')];
medianIncrementBeyondDirectionPct = 100 * ...
    [median(OUT.incrementRawBeyondDirection, 'omitnan'); ...
    median(OUT.incrementRelativeBeyondDirection, 'omitnan')];
meanIncrementBeyondDirectionPct = 100 * ...
    [mean(OUT.incrementRawBeyondDirection, 'omitnan'); ...
    mean(OUT.incrementRelativeBeyondDirection, 'omitnan')];
positiveIncrementSites = [nnz(OUT.incrementRawBeyondDirection > 0); ...
    nnz(OUT.incrementRelativeBeyondDirection > 0)];
medianUniqueInFullPct = 100 * ...
    [median(OUT.uniqueRawBeyondDirectionRelative, 'omitnan'); ...
    median(OUT.uniqueRelativeBeyondDirectionRaw, 'omitnan')];
T = table(measure, medianStandaloneR2Pct, meanStandaloneR2Pct, ...
    positiveStandaloneSites, medianPositiveStandaloneR2Pct, ...
    meanPositiveStandaloneR2Pct, medianIncrementBeyondDirectionPct, ...
    meanIncrementBeyondDirectionPct, positiveIncrementSites, ...
    medianUniqueInFullPct);
end

function T = buildSiteTable(OUT, idx)
cv = OUT.cvRSquaredByModel;
T = table(OUT.siteIndexLocal, OUT.siteIndexGlobal, ...
    100 * cv(:, idx.raw), 100 * cv(:, idx.relative), ...
    100 * cv(:, idx.rawRelative), 100 * cv(:, idx.direction), ...
    100 * OUT.incrementRawBeyondDirection, ...
    100 * OUT.incrementRelativeBeyondDirection, ...
    100 * OUT.uniqueRawBeyondDirectionRelative, ...
    100 * OUT.uniqueRelativeBeyondDirectionRaw, ...
    OUT.predictorCorrelation, OUT.nValidPairs, ...
    'VariableNames', {'SiteLocal','SiteGlobal','RawR2Pct','RelativeR2Pct', ...
    'RawRelativeR2Pct','DirectionR2Pct','RawIncrementPct', ...
    'RelativeIncrementPct','RawUniquePct','RelativeUniquePct', ...
    'PredictorCorrelation','NPairs'});
end

function fig = makeFigure(OUT, idx)
cv = 100 * OUT.cvRSquaredByModel;
raw = cv(:, idx.raw);
relative = cv(:, idx.relative);
fig = figure('Color', 'w', 'Position', [70 70 1500 900]);

subplot(2, 2, 1);
scatter(raw, relative, 30, [0.25 0.52 0.70], 'filled', ...
    'MarkerFaceAlpha', 0.55, 'MarkerEdgeAlpha', 0.2);
hold on;
limits = sharedLimits(raw, relative);
plot(limits, limits, ':', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.4);
xline(0, ':', 'Color', [0.65 0.65 0.65]);
yline(0, ':', 'Color', [0.65 0.65 0.65]);
xlim(limits);
ylim(limits);
axis square;
xlabel('Raw distance CV R^2 (%)');
ylabel('Relative distance CV R^2 (%)');
title(sprintf('Standalone prediction: relative better in %d/%d sites', ...
    nnz(relative > raw), numel(raw)));
formatAxes(gca);

subplot(2, 2, 2);
plotPairedDistributions([raw relative cv(:, idx.rawRelative)], ...
    {'Raw','Relative','Both'}, [0.78 0.39 0.14; 0.22 0.58 0.43; 0.42 0.34 0.65]);
ylabel('Cross-validated R^2 (%)');
title('Standalone proximity models');
formatAxes(gca);

subplot(2, 2, 3);
increments = 100 * [OUT.incrementRawBeyondDirection, ...
    OUT.incrementRelativeBeyondDirection];
plotPairedDistributions(increments, {'Raw','Relative'}, ...
    [0.78 0.39 0.14; 0.22 0.58 0.43]);
yline(0, ':', 'Color', [0.5 0.5 0.5]);
ylabel('Incremental CV R^2 (%)');
title('Added beyond color direction');
formatAxes(gca);

subplot(2, 2, 4);
histogram(OUT.predictorCorrelation, 18, ...
    'FaceColor', [0.38 0.45 0.58], 'EdgeColor', 'none');
xline(median(OUT.predictorCorrelation, 'omitnan'), '-', ...
    'Color', [0.80 0.15 0.12], 'LineWidth', 2);
xlabel('Correlation: raw versus relative predictor');
ylabel('Sites');
xlim([-1 1]);
title(sprintf('Median predictor r = %.3f', ...
    median(OUT.predictorCorrelation, 'omitnan')));
formatAxes(gca);

sgtitle(sprintf(['IT nearest-curve color proximity, 300-500 ms | ' ...
    '%dx%d-fold cross-validation | N=%d sites'], ...
    OUT.options.NumRepeats, OUT.options.NumFolds, ...
    numel(OUT.siteIndexLocal)), 'FontWeight', 'bold');
end

function plotPairedDistributions(values, labels, colors)
nSites = size(values, 1);
nGroups = size(values, 2);
for site = 1:nSites
    plot(1:nGroups, values(site, :), '-', ...
        'Color', [0.80 0.80 0.80], 'LineWidth', 0.4);
    hold on;
end
for group = 1:nGroups
    jitter = linspace(-0.08, 0.08, nSites)';
    scatter(group + jitter, values(:, group), 14, colors(group, :), ...
        'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.1);
    medianValue = median(values(:, group), 'omitnan');
    plot(group + [-0.22 0.22], [medianValue medianValue], '-', ...
        'Color', colors(group, :), 'LineWidth', 3);
end
xlim([0.5 nGroups + 0.5]);
set(gca, 'XTick', 1:nGroups, 'XTickLabel', labels);
end

function limits = sharedLimits(x, y)
values = [x(:); y(:)];
values = values(isfinite(values));
limits = [min(values), max(values)];
padding = max(0.5, 0.05 * diff(limits));
limits = limits + [-padding padding];
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 11, 'Layer', 'top');
end

function printSummary(OUT, idx)
cv = OUT.cvRSquaredByModel;
fprintf('\nIT color-proximity comparison, 300-500 ms\n');
fprintf('  Sites: %d; pairs per site: %d-%d.\n', ...
    numel(OUT.siteIndexLocal), min(OUT.nValidPairs), max(OUT.nValidPairs));
fprintf(['  Raw distance: median CV R2 %.2f%%, mean %.2f%%, ' ...
    '%d/%d sites positive.\n'], ...
    100 * median(cv(:, idx.raw), 'omitnan'), ...
    100 * mean(cv(:, idx.raw), 'omitnan'), nnz(cv(:, idx.raw) > 0), ...
    size(cv, 1));
fprintf(['  Relative distance: median CV R2 %.2f%%, mean %.2f%%, ' ...
    '%d/%d sites positive.\n'], ...
    100 * median(cv(:, idx.relative), 'omitnan'), ...
    100 * mean(cv(:, idx.relative), 'omitnan'), ...
    nnz(cv(:, idx.relative) > 0), size(cv, 1));
fprintf(['  Among positive sites: raw median %.2f%%; ' ...
    'relative median %.2f%%.\n'], ...
    100 * median(cv(cv(:, idx.raw) > 0, idx.raw), 'omitnan'), ...
    100 * median(cv(cv(:, idx.relative) > 0, idx.relative), 'omitnan'));
fprintf(['  Raw+relative: median CV R2 %.2f%%, mean %.2f%%, ' ...
    '%d/%d sites positive.\n'], ...
    100 * median(cv(:, idx.rawRelative), 'omitnan'), ...
    100 * mean(cv(:, idx.rawRelative), 'omitnan'), ...
    nnz(cv(:, idx.rawRelative) > 0), size(cv, 1));
fprintf('  Relative minus raw: median %.2f percentage points; better in %d/%d sites.\n', ...
    100 * median(OUT.relativeMinusRawCVRSquared, 'omitnan'), ...
    nnz(OUT.relativeMinusRawCVRSquared > 0), size(cv, 1));
fprintf(['  Added beyond direction: raw median %.2f%%; ' ...
    'relative median %.2f%%.\n'], ...
    100 * median(OUT.incrementRawBeyondDirection, 'omitnan'), ...
    100 * median(OUT.incrementRelativeBeyondDirection, 'omitnan'));
fprintf('  Median raw-relative predictor correlation: r = %.3f.\n', ...
    median(OUT.predictorCorrelation, 'omitnan'));
end
