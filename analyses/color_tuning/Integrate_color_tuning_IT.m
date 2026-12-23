function OUT = Integrate_color_tuning_IT(varargin)
%INTEGRATE_COLOR_TUNING_IT Compare two IT color-tuning mechanisms.
%
% The analysis uses the same 96 target-balanced complementary color pairs
% for two predictor blocks:
%   1) local nearest-curve color contrast at the RF center;
%   2) purple-to-yellow direction (cosine and sine).
%
% Repeated cross-validation evaluates every subset of the two blocks.
% Unique and Shapley contributions quantify each block after accounting for
% overlap with the other predictors. A hard RF-center color predictor is
% evaluated as a sensitivity analysis.

p = inputParser;
p.addParameter('NumFolds', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('RandomSeed', 130926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinPairs', 80, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 8 && x == floor(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
directionFile = fullfile(cfg.resultsDir, ...
    'Color_direction_tuning_IT_respSNR0p7_N.mat');
nearestFile = fullfile(cfg.resultsDir, ...
    'Color_tuning_IT_nearest_curve_respSNR0p7_N.mat');
geometryFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
requiredFiles = {directionFile, nearestFile, geometryFile};
for file = requiredFiles
    assert(isfile(file{1}), 'Missing %s.', file{1});
end

D = load(directionFile, 'OUT');
N = load(nearestFile, 'OUT');
G = load(geometryFile, 'Tall_IT', 'RFrange');
D = D.OUT;
N = N.OUT;

validateSourceData(D, N, G);
foldIndex = makeFoldIndex(size(D.complementaryConfigurations, 1), opt);

directionSites = double(D.siteIndexLocal(:));
nearestSites = double(N.siteIndexLocal(:));
matchedSites = intersect(directionSites, nearestSites, 'stable');

fprintf('\nIntegrated IT color tuning (late 300-500 ms)\n');
fprintf('  Matched local-plus-direction population: %d sites.\n', numel(matchedSites));

primaryBlocks = {'nearest','direction'};
primaryLabels = {'Nearest curve','Color direction'};
primary = runPopulation(matchedSites, primaryBlocks, primaryLabels, ...
    D, N, G, foldIndex, opt);

hardBlocks = {'hard','direction'};
hardLabels = {'Hard RF center','Color direction'};
hardSensitivity = runPopulation(matchedSites, hardBlocks, hardLabels, ...
    D, N, G, foldIndex, opt);

OUT = struct();
OUT.description = ['Cross-validated variance partition of local nearest-curve ' ...
    'and relational color-direction tuning in IT.'];
OUT.monkey = 'Mr Nilson';
OUT.window = 'late 300-500 ms';
OUT.responseDefinition = ['Target-balanced response difference between 96 ' ...
    'complementary color-direction configurations, in spontaneous-SD units.'];
OUT.localDefinition = 'RF-center distance to nearest yellow versus purple curve.';
OUT.directionDefinition = ['Cosine and sine of the axis from purple to yellow; ' ...
    '0 deg right and 90 deg up.'];
OUT.cvDefinition = ['Weighted repeated K-fold prediction across complementary ' ...
    'stimulus pairs; test responses are never used for fitting or scaling.'];
OUT.dominanceDefinition = ['Largest mean Shapley contribution among sites with ' ...
    'positive full-model cross-validated R-squared.'];
OUT.options = opt;
OUT.foldIndex = foldIndex;
OUT.primary = primary;
OUT.hardCenterSensitivity = hardSensitivity;
OUT.sourceFiles = struct('direction', directionFile, 'nearest', nearestFile, ...
    'geometry', geometryFile);

stem = 'Integrated_color_tuning_IT_nearest_direction_300to500ms_N';
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.summaryTable = makeSummaryTable(primary);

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

printSummary('Primary matched analysis', primary);
printSummary('Hard-center sensitivity', hardSensitivity);
end

function validateSourceData(D, N, G)
assert(numel(D.configurationThetaDeg) == 192 && ...
    size(D.complementaryConfigurations, 1) == 96, ...
    'Expected 192 configurations and 96 complementary pairs.');
assert(size(D.configurationStimuli, 1) == 192 && ...
    size(D.configurationStimuli, 2) == 2, ...
    'Expected two target assignments per color configuration.');
globalSites = double(G.RFrange(:));
assert(isequal(double(N.siteIndexGlobal(:)), ...
    globalSites(N.siteIndexLocal(:))), ...
    'Nearest-curve and Tall_IT site mappings differ.');
pairA = D.complementaryConfigurations(:, 1);
pairB = D.complementaryConfigurations(:, 2);
angleError = abs(abs(angleDifference( ...
    D.configurationThetaDeg(pairA), D.configurationThetaDeg(pairB))) - 180);
assert(max(angleError) < 1e-9, ...
    'Complementary color configurations are not exactly 180 deg apart.');
end

function foldIndex = makeFoldIndex(nPairs, opt)
assert(opt.NumFolds <= nPairs, 'NumFolds exceeds the number of pairs.');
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

function R = runPopulation(sites, blockNames, blockLabels, ...
        D, N, G, foldIndex, opt)
nSites = numel(sites);
nBlocks = numel(blockNames);
nSubsets = 2^nBlocks;
nRepeats = size(foldIndex, 2);
cvBySubset = nan(nSites, nSubsets, nRepeats);
shapley = nan(nSites, nBlocks, nRepeats);
uniqueContribution = nan(nSites, nBlocks, nRepeats);
nPairs = zeros(nSites, 1);
predictorCorrelation = cell(nSites, 1);

for row = 1:nSites
    site = sites(row);
    data = buildSiteData(site, D, N, G);
    blocks = cell(1, nBlocks);
    for block = 1:nBlocks
        blocks{block} = data.(blockNames{block});
    end
    [values, valid, correlation] = crossValidatedSubsetValues( ...
        data.response, data.variance, blocks, foldIndex, opt);
    assert(nnz(valid) >= opt.MinPairs, ...
        'Site %d has only %d complete pairs.', site, nnz(valid));
    cvBySubset(row, :, :) = reshape(values, [1 nSubsets nRepeats]);
    nPairs(row) = nnz(valid);
    predictorCorrelation{row} = correlation;
    for repeat = 1:nRepeats
        valueRepeat = values(:, repeat);
        shapley(row, :, repeat) = computeShapley(valueRepeat, nBlocks);
        fullValue = valueRepeat(end);
        for block = 1:nBlocks
            withoutMask = (nSubsets - 1) - 2^(block - 1);
            uniqueContribution(row, block, repeat) = ...
                fullValue - valueRepeat(withoutMask + 1);
        end
    end
end

shapleyMean = mean(shapley, 3, 'omitnan');
uniqueMean = mean(uniqueContribution, 3, 'omitnan');
cvMean = mean(cvBySubset, 3, 'omitnan');
fullCV = cvMean(:, end);
dominantBlock = zeros(nSites, 1);
positiveFull = isfinite(fullCV) & fullCV > 0;
[~, dominantBlock(positiveFull)] = max(shapleyMean(positiveFull, :), [], 2);

shapleyError = abs(sum(shapley, 2) - cvBySubset(:, end, :));
assert(max(shapleyError(:), [], 'omitnan') < 1e-10, ...
    'Shapley contributions do not sum to full-model CV R-squared.');

R = struct();
R.siteIndexLocal = sites(:);
R.siteIndexGlobal = double(G.RFrange(sites(:)));
R.blockNames = blockNames;
R.blockLabels = blockLabels;
R.subsetLabels = subsetLabels(blockLabels);
R.cvRSquaredBySubsetRepeat = cvBySubset;
R.cvRSquaredBySubset = cvMean;
R.fullCVRSquared = fullCV;
R.shapleyByRepeat = shapley;
R.shapley = shapleyMean;
R.uniqueContributionByRepeat = uniqueContribution;
R.uniqueContribution = uniqueMean;
R.dominantBlock = dominantBlock;
R.positiveFullModel = positiveFull;
R.nPairs = nPairs;
R.predictorCorrelation = predictorCorrelation;
R.medianShapley = median(shapleyMean, 1, 'omitnan');
R.meanShapley = mean(shapleyMean, 1, 'omitnan');
R.medianUnique = median(uniqueMean, 1, 'omitnan');
R.meanUnique = mean(uniqueMean, 1, 'omitnan');
R.dominantCount = arrayfun(@(b) nnz(dominantBlock == b), 1:nBlocks);
R.medianSubsetCVRSquared = median(cvMean, 1, 'omitnan');
end

function data = buildSiteData(site, D, N, G)
directionRow = find(double(D.siteIndexLocal(:)) == site, 1);
assert(~isempty(directionRow), 'Site %d is absent from direction output.', site);
pairA = D.complementaryConfigurations(:, 1);
pairB = D.complementaryConfigurations(:, 2);
configurationStimuli = D.configurationStimuli;

configurationResponse = squeeze(double( ...
    D.configurationResponse(directionRow, :, 3)))';
configurationVariance = squeeze(double( ...
    D.configurationVariance(directionRow, :, 3)))';
data.response = configurationResponse(pairA) - configurationResponse(pairB);
data.variance = configurationVariance(pairA) + configurationVariance(pairB);
theta = double(D.configurationThetaDeg(pairA));
data.direction = [cosd(theta), sind(theta)];

nearestRow = find(double(N.siteIndexLocal(:)) == site, 1);
if isempty(nearestRow)
    data.nearest = nan(numel(pairA), 1);
else
    stimulusContrast = double(N.distancePurplePx(nearestRow, :) - ...
        N.distanceYellowPx(nearestRow, :))';
    configurationContrast = configurationMean(stimulusContrast, ...
        configurationStimuli);
    data.nearest = configurationContrast(pairA) - ...
        configurationContrast(pairB);
end

hardStimulus = zeros(384, 1);
for stimulus = 1:384
    color = string(G.Tall_IT(stimulus).T.center_color(site));
    if color == "yellowArm"
        hardStimulus(stimulus) = 1;
    elseif color == "purple"
        hardStimulus(stimulus) = -1;
    end
end
hardConfiguration = configurationMean(hardStimulus, configurationStimuli);
data.hard = hardConfiguration(pairA) - hardConfiguration(pairB);
end

function configurationValue = configurationMean(stimulusValue, configurationStimuli)
configurationValue = 0.5 * (stimulusValue(configurationStimuli(:, 1)) + ...
    stimulusValue(configurationStimuli(:, 2)));
end

function [values, valid, predictorCorrelation] = ...
        crossValidatedSubsetValues(response, variance, blocks, foldIndex, opt)
nBlocks = numel(blocks);
nSubsets = 2^nBlocks;
nRepeats = size(foldIndex, 2);
allPredictors = [];
for block = 1:nBlocks
    allPredictors = [allPredictors, double(blocks{block})]; %#ok<AGROW>
end
response = double(response(:));
variance = double(variance(:));
valid = isfinite(response) & isfinite(variance) & variance >= 0 & ...
    all(isfinite(allPredictors), 2);
assert(nnz(valid) >= opt.MinPairs, 'Too few complete color pairs.');

positiveVariance = variance(valid & variance > 0);
if isempty(positiveVariance)
    varianceFloor = 1e-6;
else
    varianceFloor = max(median(positiveVariance) * 1e-3, 1e-6);
end
weight = 1 ./ max(variance, varianceFloor);
predictorCorrelation = corr(allPredictors(valid, :), 'Rows', 'complete');
if isscalar(predictorCorrelation)
    predictorCorrelation = 1;
end

values = zeros(nSubsets, nRepeats);
columnRanges = blockColumnRanges(blocks);
for repeat = 1:nRepeats
    sse = zeros(nSubsets, 1);
    sseNull = 0;
    for fold = 1:opt.NumFolds
        test = valid & foldIndex(:, repeat) == fold;
        train = valid & foldIndex(:, repeat) ~= fold;
        assert(any(test) && any(train), 'Empty train or test fold.');
        nullMean = sum(weight(train) .* response(train)) / sum(weight(train));
        nullResidual = response(test) - nullMean;
        foldNull = sum(weight(test) .* nullResidual.^2);
        sseNull = sseNull + foldNull;
        sse(1) = sse(1) + foldNull;

        for mask = 1:nSubsets-1
            columns = columnsForMask(mask, columnRanges);
            xTrain = allPredictors(train, columns);
            xTest = allPredictors(test, columns);
            [xTrain, xTest] = weightedStandardize( ...
                xTrain, xTest, weight(train));
            designTrain = [ones(nnz(train), 1), xTrain];
            designTest = [ones(nnz(test), 1), xTest];
            sqrtWeight = sqrt(weight(train));
            coefficient = pinv(designTrain .* sqrtWeight) * ...
                (response(train) .* sqrtWeight);
            residual = response(test) - designTest * coefficient;
            sse(mask + 1) = sse(mask + 1) + ...
                sum(weight(test) .* residual.^2);
        end
    end
    assert(isfinite(sseNull) && sseNull > 0, ...
        'Cross-validation null error is invalid.');
    values(:, repeat) = 1 - sse / sseNull;
    values(1, repeat) = 0;
end
end

function ranges = blockColumnRanges(blocks)
ranges = cell(size(blocks));
first = 1;
for block = 1:numel(blocks)
    last = first + size(blocks{block}, 2) - 1;
    ranges{block} = first:last;
    first = last + 1;
end
end

function columns = columnsForMask(mask, ranges)
columns = [];
for block = 1:numel(ranges)
    if bitget(mask, block)
        columns = [columns, ranges{block}]; %#ok<AGROW>
    end
end
end

function [trainZ, testZ] = weightedStandardize(trainX, testX, weight)
mu = sum(trainX .* weight, 1) ./ sum(weight);
centered = trainX - mu;
scale = sqrt(sum(centered.^2 .* weight, 1) ./ sum(weight));
keep = isfinite(scale) & scale > 1e-10;
trainZ = centered(:, keep) ./ scale(keep);
testZ = (testX(:, keep) - mu(keep)) ./ scale(keep);
end

function contribution = computeShapley(values, nBlocks)
contribution = zeros(1, nBlocks);
fullMask = 2^nBlocks - 1;
for block = 1:nBlocks
    blockBit = 2^(block - 1);
    for mask = 0:fullMask
        if bitand(mask, blockBit) ~= 0
            continue;
        end
        subsetSize = sum(bitget(mask, 1:nBlocks));
        coefficient = factorial(subsetSize) * ...
            factorial(nBlocks - subsetSize - 1) / factorial(nBlocks);
        contribution(block) = contribution(block) + coefficient * ...
            (values(bitor(mask, blockBit) + 1) - values(mask + 1));
    end
end
end

function labels = subsetLabels(blockLabels)
nBlocks = numel(blockLabels);
labels = strings(2^nBlocks, 1);
labels(1) = "Intercept";
for mask = 1:2^nBlocks-1
    included = blockLabels(logical(bitget(mask, 1:nBlocks)));
    labels(mask + 1) = strjoin(string(included), ' + ');
end
end

function tableOut = makeSummaryTable(R)
nBlocks = numel(R.blockLabels);
tableOut = table(string(R.blockLabels(:)), ...
    100 * R.medianShapley(:), 100 * R.meanShapley(:), ...
    100 * R.medianUnique(:), 100 * R.meanUnique(:), ...
    R.dominantCount(:), repmat(nnz(R.positiveFullModel), nBlocks, 1), ...
    'VariableNames', {'Mechanism','MedianShapleyR2Pct','MeanShapleyR2Pct', ...
    'MedianUniqueR2Pct','MeanUniqueR2Pct','DominantSites', ...
    'PositiveFullModelSites'});
end

function fig = makeFigure(OUT)
P = OUT.primary;
H = OUT.hardCenterSensitivity;
colors = [0.88 0.56 0.12; 0.52 0.31 0.67];
fig = figure('Color', 'w', 'Position', [80 80 1500 900], ...
    'Name', 'Integrated IT color tuning', 'NumberTitle', 'off');
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
drawContributionDistribution(P.shapley, P.blockLabels, colors);
ylabel('Shapley contribution to CV R^2 (%)');
title(sprintf('Matched sites: shared variance allocation (N=%d)', ...
    numel(P.siteIndexLocal)));

nexttile;
b = bar(P.dominantCount, 'FaceColor', 'flat');
b.CData = colors;
set(gca, 'XTick', 1:numel(P.blockLabels), 'XTickLabel', P.blockLabels);
ylabel('Sites');
title(sprintf('Largest contribution | positive full model: %d/%d', ...
    nnz(P.positiveFullModel), numel(P.positiveFullModel)));
formatAxes(gca);

nexttile;
nonempty = 2:numel(P.subsetLabels);
values = 100 * P.medianSubsetCVRSquared(nonempty);
bar(values, 'FaceColor', [0.42 0.48 0.54]);
set(gca, 'XTick', 1:numel(nonempty), ...
    'XTickLabel', shortSubsetLabels(P.subsetLabels(nonempty)));
xtickangle(25);
yline(0, 'k:');
ylabel('Median cross-validated R^2 (%)');
title('Local, direction, and combined models');
formatAxes(gca);

nexttile;
drawContributionDistribution(H.shapley, H.blockLabels, ...
    [0.42 0.48 0.54; colors(2, :)]);
ylabel('Shapley contribution to CV R^2 (%)');
title(sprintf('Hard-center sensitivity analysis (N=%d)', ...
    numel(H.siteIndexLocal)));

sgtitle(sprintf('Nilson IT integrated color tuning | %s | %dx%d-fold CV', ...
    OUT.window, OUT.options.NumRepeats, OUT.options.NumFolds), ...
    'FontWeight', 'bold');
end

function drawContributionDistribution(values, labels, colors)
hold on;
nBlocks = size(values, 2);
for block = 1:nBlocks
    x = block + 0.24 * deterministicJitter(size(values, 1), block);
    scatter(x, 100 * values(:, block), 16, colors(block, :), ...
        'filled', 'MarkerFaceAlpha', 0.35);
    medianValue = 100 * median(values(:, block), 'omitnan');
    plot(block + [-0.28 0.28], [medianValue medianValue], 'k-', ...
        'LineWidth', 2.5);
end
yline(0, 'k:');
xlim([0.5 nBlocks + 0.5]);
set(gca, 'XTick', 1:nBlocks, 'XTickLabel', labels);
formatAxes(gca);
end

function jitter = deterministicJitter(n, offset)
index = (1:n)';
jitter = mod(index * (sqrt(5) - 1) / 2 + offset / 7, 1) - 0.5;
end

function labels = shortSubsetLabels(labelsIn)
labels = string(labelsIn);
labels = replace(labels, 'Nearest curve', 'Near');
labels = replace(labels, 'Color direction', 'Dir');
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 10, 'Layer', 'top');
end

function printSummary(titleText, R)
fprintf('\n%s\n', titleText);
fprintf('  Sites: %d; positive full-model CV R^2: %d.\n', ...
    numel(R.siteIndexLocal), nnz(R.positiveFullModel));
for block = 1:numel(R.blockLabels)
    fprintf(['  %s: median Shapley %.2f%%; median unique %.2f%%; ' ...
        'largest contribution for %d sites.\n'], R.blockLabels{block}, ...
        100 * R.medianShapley(block), 100 * R.medianUnique(block), ...
        R.dominantCount(block));
end
fprintf('  Median full-model CV R^2: %.2f%%.\n', ...
    100 * median(R.fullCVRSquared, 'omitnan'));
end

function difference = angleDifference(a, b)
difference = mod(a - b + 180, 360) - 180;
end
