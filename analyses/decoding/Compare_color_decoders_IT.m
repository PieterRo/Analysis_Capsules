function OUT = Compare_color_decoders_IT(varargin)
%COMPARE_COLOR_DECODERS_IT Compare three IT color-geometry models.
%
% The same trials, responsive sites, quartet centering, cross-validation
% folds, and elastic-net grid are used for:
%   1) binary RF-center-on-curve assignment;
%   2) continuous nearest-yellow-versus-purple curve distance;
%   3) Gaussian-weighted yellow-versus-purple occupancy.
%
% A fourth, secondary model uses Gaussian occupancy with every responsive
% IT site, including sites without an RF.m center.

p = inputParser;
p.addParameter('ResponseWindow', [300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && ...
    all(isfinite(x)) && x(1) < x(2));
p.addParameter('Days', [1 2], ...
    @(x) isnumeric(x) && isvector(x) && ~isempty(x));
p.addParameter('OnlyCorrect', true, @(x) islogical(x) && isscalar(x));
p.addParameter('ResponseSNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('ResponseTopKQuartets', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('AlphaGrid', [0.1 0.25 0.5 0.75 1], ...
    @(x) isnumeric(x) && isvector(x) && all(isfinite(x)) && ...
    all(x > 0) && all(x <= 1));
p.addParameter('NumLambda', 24, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 10 && x == floor(x));
p.addParameter('LambdaRatio', 1e-3, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('NumFolds', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('RandomSeed', 140926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('CoefficientTolerance', 1e-8, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('ChunkTrials', 100, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
opt.AlphaGrid = unique(double(opt.AlphaGrid(:)'));

assert(exist('lassoglm', 'file') == 2, ...
    'Compare_color_decoders_IT requires lassoglm.');

cfg = config();
geometryFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
responseFile = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
nearestFile = fullfile(cfg.resultsDir, ...
    nearestResultName(opt.ResponseSNRThreshold));
gaussianFile = fullfile(cfg.matDir, 'GaussianOccupancy_Tuning_IT_N.mat');
gaussianLibraryFile = fullfile(cfg.matDir, ...
    'GaussianOccupancy_Library_IT_N.mat');

assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);
if ~isfile(nearestFile)
    fprintf('Nearest-curve tuning result missing; building it first.\n');
    Color_tuning_IT_nearest_curve( ...
        'ResponseSNRThreshold', opt.ResponseSNRThreshold, ...
        'ResponseTopKQuartets', opt.ResponseTopKQuartets, ...
        'MakeFigure', false, 'SaveOutputs', true);
end
assert(isfile(gaussianFile), ...
    'Missing %s. Run GaussianOccupancy_Tuning_IT first.', gaussianFile);
assert(isfile(gaussianLibraryFile), ...
    'Missing %s. Run GaussianOccupancy_Tuning_IT first.', gaussianLibraryFile);

G = load(geometryFile, 'Tall_IT', 'RFrange');
S = load(responseFile, 'R');
N = load(nearestFile, 'OUT');
Q = load(gaussianFile, 'OUT');
L = load(gaussianLibraryFile, 'overlapYellow', 'overlapPurple');

assert(isequal(double(G.RFrange(:)), double(Q.OUT.RFrange(:))), ...
    'Gaussian and Tall_IT site mappings differ.');
assert(isequal(double(N.OUT.siteIndexGlobal(:)), ...
    double(G.RFrange(N.OUT.siteIndexLocal(:))')), ...
    'Nearest-curve and Tall_IT site mappings differ.');

globalSites = double(G.RFrange(:));
nAllSites = numel(globalSites);
nStimuli = numel(G.Tall_IT);
nQuartets = nStimuli / 4;
snr = compute_snr_per_color_region(S.R, G.Tall_IT, globalSites);
baseline = double(snr.muSpont(:));
noiseSD = double(snr.sdSpont(:));
validNoise = isfinite(baseline) & isfinite(noiseSD) & noiseSD > 0;
[visualResponseScore, visuallyResponsive] = computeVisualResponseSelection( ...
    S.R, globalSites, baseline, noiseSD, opt.ResponseTopKQuartets, ...
    opt.ResponseSNRThreshold, nQuartets);

centerSites = double(N.OUT.siteIndexLocal(:));
allResponsiveSites = find(validNoise & visuallyResponsive);

[trial, normalizedAll, responseComplete] = readTrialResponses( ...
    cfg, globalSites, baseline, noiseSD, opt);
centerSites = centerSites(responseComplete(centerSites));
allResponsiveSites = allResponsiveSites(responseComplete(allResponsiveSites));
assert(~isempty(centerSites), 'No RF-center sites have complete trial responses.');
assert(~isempty(allResponsiveSites), 'No responsive IT sites have complete trial responses.');

foldIndex = zeros(numel(trial.classLabel), opt.NumRepeats);
for repeat = 1:opt.NumRepeats
    foldIndex(:, repeat) = balancedFoldIndex( ...
        trial.quartet, trial.classLabel, opt.NumFolds, ...
        opt.RandomSeed + repeat);
end

targetColorByStimulus = -ones(nStimuli, 1);
targetColorByStimulus(mod((1:nStimuli)' - 1, 8) >= 4) = 1;

hardAlignment = buildHardAlignment( ...
    G.Tall_IT, centerSites, targetColorByStimulus);
nearestAlignment = buildNearestAlignment( ...
    N.OUT, centerSites, targetColorByStimulus);
[occupancyAlignmentCenter, occupancyQCcenter] = buildOccupancyAlignment( ...
    Q.OUT, L, centerSites, targetColorByStimulus);
[occupancyAlignmentAll, occupancyQCall] = buildOccupancyAlignment( ...
    Q.OUT, L, allResponsiveSites, targetColorByStimulus);

hardAvailability = hardAlignment ~= 0;
fprintf('\nIT color-decoder comparison: %d trials, %d quartets.\n', ...
    numel(trial.classLabel), nQuartets);
fprintf('  Fair-comparison population: %d responsive RF-center sites.\n', ...
    numel(centerSites));
fprintf(['  Hard RF-center availability: median %.1f sites/stimulus, ' ...
    'range %d-%d.\n'], median(sum(hardAvailability, 2)), ...
    min(sum(hardAvailability, 2)), max(sum(hardAvailability, 2)));
fprintf('  Secondary occupancy population: %d responsive sites.\n', ...
    numel(allResponsiveSites));

Dcenter = makeData(trial, normalizedAll(:, centerSites), ...
    centerSites, globalSites(centerSites));
Dall = makeData(trial, normalizedAll(:, allResponsiveSites), ...
    allResponsiveSites, globalSites(allResponsiveSites));

OUT = struct();
OUT.description = ['Matched cross-validated comparison of binary RF-center, ' ...
    'nearest-curve distance, and Gaussian occupancy IT color decoders.'];
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = opt.ResponseWindow;
OUT.days = opt.Days;
OUT.onlyCorrect = opt.OnlyCorrect;
OUT.responseSNRThreshold = opt.ResponseSNRThreshold;
OUT.responseTopKQuartets = opt.ResponseTopKQuartets;
OUT.responseCentering = 'training-fold quartet means';
OUT.classDefinition = ['Yellow target (stimulus positions 5:8 per block) ' ...
    'is +1; purple target (positions 1:4) is -1.'];
OUT.commonFolds = true;
OUT.alphaGrid = opt.AlphaGrid;
OUT.numLambda = opt.NumLambda;
OUT.lambdaRatio = opt.LambdaRatio;
OUT.numFolds = opt.NumFolds;
OUT.numRepeats = opt.NumRepeats;
OUT.randomSeed = opt.RandomSeed;
OUT.selectionRule = ['Sparsest alpha/lambda combination within one standard ' ...
    'error of the highest mean cross-validated accuracy.'];
OUT.nAllITSites = nAllSites;
OUT.nResponsiveSites = numel(allResponsiveSites);
OUT.nMatchedCenterSites = numel(centerSites);
OUT.matchedSiteIndexLocal = centerSites;
OUT.matchedSiteIndexGlobal = globalSites(centerSites);
OUT.allResponsiveSiteIndexLocal = allResponsiveSites;
OUT.allResponsiveSiteIndexGlobal = globalSites(allResponsiveSites);
OUT.visualResponseScoreAllSites = visualResponseScore;
OUT.foldIndex = foldIndex;
OUT.geometryFiles = struct('nearest', nearestFile, ...
    'gaussian', gaussianFile, 'gaussianLibrary', gaussianLibraryFile);
OUT.gaussianSpatialModel = ['The early-window color-blind total-occupancy ' ...
    'Gaussian RF is held fixed for late-window color decoding.'];
OUT.occupancyQCmatched = occupancyQCcenter;
OUT.occupancyQCall = occupancyQCall;

OUT.hardCenter = crossValidateModel(Dcenter, hardAlignment, ...
    'Hard RF center', foldIndex, opt);
OUT.nearestCurve = crossValidateModel(Dcenter, nearestAlignment, ...
    'Nearest curve', foldIndex, opt);
OUT.occupancyMatched = crossValidateModel(Dcenter, ...
    occupancyAlignmentCenter, 'Gaussian occupancy (matched)', foldIndex, opt);
OUT.occupancyAll = crossValidateModel(Dall, occupancyAlignmentAll, ...
    'Gaussian occupancy (all responsive)', foldIndex, opt);

OUT.hardCenter.availabilityByStimulus = hardAvailability;
OUT.hardCenter.nAvailableSitesByStimulus = sum(hardAvailability, 2);
OUT.hardCenter.medianAvailableSitesPerStimulus = ...
    median(OUT.hardCenter.nAvailableSitesByStimulus);

stem = sprintf('Color_decoder_comparison_IT_%gto%gms_respSNR%.2g_N', ...
    opt.ResponseWindow(1), opt.ResponseWindow(2), opt.ResponseSNRThreshold);
stem = strrep(stem, '.', 'p');
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r180');
    end
    fprintf('Saved %s\n', OUT.resultFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end
printSummary(OUT);
end

function D = makeData(trial, normalizedResponse, localSites, globalSites)
D = trial;
D.normalizedResponse = normalizedResponse;
D.siteIndexLocal = localSites(:);
D.siteIndexGlobal = globalSites(:);
assert(all(isfinite(normalizedResponse(:))), ...
    'Selected normalized trial responses contain non-finite values.');
end

function alignment = buildHardAlignment(TallIT, localSites, targetColor)
nStimuli = numel(TallIT);
nSites = numel(localSites);
colorRole = zeros(nStimuli, nSites);
assignmentRole = zeros(nStimuli, nSites);
for stimulus = 1:nStimuli
    T = TallIT(stimulus).T;
    color = string(T.center_color(localSites));
    assignment = string(T.assignment(localSites));
    colorRole(stimulus, color == "yellowArm") = 1;
    colorRole(stimulus, color == "purple") = -1;
    assignmentRole(stimulus, assignment == "target") = 1;
    assignmentRole(stimulus, assignment == "distractor") = -1;
end
alignment = colorRole .* targetColor;
compare = colorRole ~= 0 & assignmentRole ~= 0;
assert(all(alignment(compare) == assignmentRole(compare)), ...
    'Hard color alignment is inconsistent with target/distractor assignment.');
validateComplementAlignment(alignment, 'Hard RF center');
end

function alignment = buildNearestAlignment(nearest, localSites, targetColor)
[present, location] = ismember(localSites(:), nearest.siteIndexLocal(:));
assert(all(present), 'A matched site is absent from nearest-curve output.');
dY = double(nearest.distanceYellowPx(location, :))';
dP = double(nearest.distancePurplePx(location, :))';
colorContrast = dP - dY;
alignment = normalizeAlignment(colorContrast .* targetColor);
validateComplementAlignment(alignment, 'Nearest curve');
end

function [alignment, QC] = buildOccupancyAlignment( ...
        gaussian, library, localSites, targetColor)
fit = gaussian.FitSpatialEarly;
bestIdx = [fit(localSites).bestGaussianIdx]';
status = string({fit(localSites).status})';
assert(all(status == "ok" & isfinite(bestIdx)), ...
    'Every selected site must have a valid early Gaussian spatial fit.');

nStimuli = size(library.overlapYellow, 1);
nSites = numel(localSites);
colorContrast = nan(nStimuli, nSites);
for site = 1:nSites
    colorContrast(:, site) = ...
        double(library.overlapYellow(:, bestIdx(site))) - ...
        double(library.overlapPurple(:, bestIdx(site)));
end
alignment = normalizeAlignment(colorContrast .* targetColor);
validateComplementAlignment(alignment, 'Gaussian occupancy');

QC = struct();
QC.spatialFitWindow = 'early';
QC.spatialFitUsesColorBlindTotalOccupancy = true;
QC.nSites = nSites;
QC.sigmaPxMedian = median([fit(localSites).sigmaPx]);
QC.sigmaPxRange = [min([fit(localSites).sigmaPx]), ...
    max([fit(localSites).sigmaPx])];
end

function alignment = normalizeAlignment(alignment)
scale = sqrt(mean(alignment.^2, 1, 'omitnan'));
valid = isfinite(scale) & scale > eps;
assert(all(valid), 'At least one alignment predictor is constant or invalid.');
alignment = alignment ./ scale;
end

function validateComplementAlignment(alignment, label)
nStimuli = size(alignment, 1);
pairsA = find(mod((1:nStimuli) - 1, 8) < 4)';
pairsB = pairsA + 4;
errorValue = abs(alignment(pairsA, :) - alignment(pairsB, :));
maxError = max(errorValue(:), [], 'omitnan');
assert(maxError < 1e-9, ...
    '%s target-aligned geometry differs across color swaps (%.3g).', ...
    label, maxError);
end

function R = crossValidateModel(D, alignmentByStimulus, label, foldIndex, opt)
nTrials = numel(D.classLabel);
nSites = size(D.normalizedResponse, 2);
assert(isequal(size(alignmentByStimulus, 2), nSites), ...
    '%s alignment/site dimensions differ.', label);
alignmentByTrial = alignmentByStimulus(D.stimulus, :);

fprintf('\n%s elastic-net cross-validation: %d trials, %d sites.\n', ...
    label, nTrials, nSites);
fullX = makeFoldFeatures(D, alignmentByTrial, true(nTrials, 1));
assert(all(isfinite(fullX(:))), '%s full feature matrix contains NaNs.', label);

nAlpha = numel(opt.AlphaGrid);
nLambda = opt.NumLambda;
lambdaFraction = logspace(log10(opt.LambdaRatio), 0, nLambda);
lambdaGrid = zeros(nAlpha, nLambda);
fullWeights = classBalancingWeights(D.classLabel);
for alphaIdx = 1:nAlpha
    [~, pilot] = lassoglm(fullX, D.classLabel == 1, 'binomial', ...
        'Alpha', opt.AlphaGrid(alphaIdx), 'NumLambda', nLambda, ...
        'LambdaRatio', opt.LambdaRatio, 'Standardize', true, ...
        'Weights', fullWeights, 'CV', 'resubstitution');
    lambdaGrid(alphaIdx, :) = max(pilot.Lambda) * lambdaFraction;
end

scoreByTrial = nan(nTrials, nLambda, nAlpha, opt.NumRepeats);
nNonzeroByFold = nan(nAlpha, nLambda, opt.NumRepeats, opt.NumFolds);
for repeat = 1:opt.NumRepeats
    fprintf('  repeat %d/%d\n', repeat, opt.NumRepeats);
    for fold = 1:opt.NumFolds
        isTest = foldIndex(:, repeat) == fold;
        isTrain = ~isTest;
        X = makeFoldFeatures(D, alignmentByTrial, isTrain);
        trainWeights = classBalancingWeights(D.classLabel(isTrain));
        for alphaIdx = 1:nAlpha
            [B, stats] = lassoglm(X(isTrain, :), ...
                D.classLabel(isTrain) == 1, 'binomial', ...
                'Alpha', opt.AlphaGrid(alphaIdx), ...
                'Lambda', lambdaGrid(alphaIdx, :), ...
                'Standardize', true, 'Weights', trainWeights, ...
                'CV', 'resubstitution');
            scoreByTrial(isTest, :, alphaIdx, repeat) = ...
                X(isTest, :) * B + stats.Intercept;
            nNonzeroByFold(alphaIdx, :, repeat, fold) = ...
                countNonzero(B, opt.CoefficientTolerance);
        end
        fprintf('    fold %d/%d complete\n', fold, opt.NumFolds);
    end
end

accuracyByFold = nan(nAlpha, nLambda, opt.NumRepeats, opt.NumFolds);
accuracyByRepeat = nan(nAlpha, nLambda, opt.NumRepeats);
for repeat = 1:opt.NumRepeats
    for alphaIdx = 1:nAlpha
        scores = scoreByTrial(:, :, alphaIdx, repeat);
        accuracyByRepeat(alphaIdx, :, repeat) = ...
            mean(signClass(scores) == D.classLabel, 1);
        for fold = 1:opt.NumFolds
            use = foldIndex(:, repeat) == fold;
            accuracyByFold(alphaIdx, :, repeat, fold) = ...
                mean(signClass(scores(use, :)) == D.classLabel(use), 1);
        end
    end
end

meanAccuracy = mean(accuracyByRepeat, 3);
foldSamples = reshape(accuracyByFold, nAlpha, nLambda, []);
accuracySE = std(foldSamples, 0, 3) / sqrt(size(foldSamples, 3));
meanNonzero = mean(mean(nNonzeroByFold, 4), 3);
[alphaIdx, lambdaIdx, bestAccuracy, oneSEthreshold] = ...
    selectHyperparameters(meanAccuracy, accuracySE, meanNonzero);

selectedScores = squeeze(scoreByTrial(:, lambdaIdx, alphaIdx, :));
if opt.NumRepeats == 1
    selectedScores = selectedScores(:);
end
crossValidatedScore = mean(selectedScores, 2);
selectedAlpha = opt.AlphaGrid(alphaIdx);
selectedLambda = lambdaGrid(alphaIdx, lambdaIdx);
[finalB, finalStats] = lassoglm(fullX, D.classLabel == 1, 'binomial', ...
    'Alpha', selectedAlpha, 'Lambda', selectedLambda, ...
    'Standardize', true, 'Weights', fullWeights, 'CV', 'resubstitution');
finalScore = fullX * finalB + finalStats.Intercept;

[bestAlphaIdx, bestLambdaIdx] = find(meanAccuracy == bestAccuracy, 1);
R = struct();
R.label = label;
R.trialIndex = D.trialIndex;
R.stimulus = D.stimulus;
R.quartet = D.quartet;
R.classLabel = D.classLabel;
R.siteIndexLocal = D.siteIndexLocal;
R.siteIndexGlobal = D.siteIndexGlobal;
R.alignmentByStimulus = alignmentByStimulus;
R.foldIndex = foldIndex;
R.alphaGrid = opt.AlphaGrid;
R.lambdaGrid = lambdaGrid;
R.lambdaFraction = lambdaFraction;
R.meanAccuracy = meanAccuracy;
R.accuracySE = accuracySE;
R.accuracyByFold = accuracyByFold;
R.accuracyByRepeat = accuracyByRepeat;
R.meanNonzero = meanNonzero;
R.nNonzeroByFold = nNonzeroByFold;
R.bestMeanAccuracy = bestAccuracy;
R.bestAlpha = opt.AlphaGrid(bestAlphaIdx);
R.bestLambda = lambdaGrid(bestAlphaIdx, bestLambdaIdx);
R.bestMeanNonzero = meanNonzero(bestAlphaIdx, bestLambdaIdx);
R.oneSEThreshold = oneSEthreshold;
R.selectedAlphaIndex = alphaIdx;
R.selectedLambdaIndex = lambdaIdx;
R.selectedAlpha = selectedAlpha;
R.selectedLambda = selectedLambda;
R.selectedLambdaFraction = lambdaFraction(lambdaIdx);
R.selectedMeanAccuracy = meanAccuracy(alphaIdx, lambdaIdx);
R.selectedAccuracySE = accuracySE(alphaIdx, lambdaIdx);
R.selectedMeanNonzero = meanNonzero(alphaIdx, lambdaIdx);
R.selectedAccuracyByFold = squeeze( ...
    accuracyByFold(alphaIdx, lambdaIdx, :, :));
R.crossValidatedClassScoreByRepeat = selectedScores;
R.crossValidatedClassScore = crossValidatedScore;
R.crossValidatedAccuracyOfMeanScore = mean( ...
    signClass(crossValidatedScore) == D.classLabel);
R.finalCoefficient = finalB;
R.finalIntercept = finalStats.Intercept;
R.finalNonzero = countNonzero(finalB, opt.CoefficientTolerance);
R.finalClassScore = finalScore;
R.finalInSampleAccuracy = mean(signClass(finalScore) == D.classLabel);
R.fullDataFeatureMatrix = fullX;

fprintf(['  selected alpha %.3g, lambda %.4g: CV %.2f%% +/- %.2f%%, ' ...
    'mean %.1f sites; best grid accuracy %.2f%%.\n'], ...
    R.selectedAlpha, R.selectedLambda, 100 * R.selectedMeanAccuracy, ...
    100 * R.selectedAccuracySE, R.selectedMeanNonzero, ...
    100 * R.bestMeanAccuracy);
end

function X = makeFoldFeatures(D, alignmentByTrial, trainingMask)
nQuartets = max(D.quartet);
nSites = size(D.normalizedResponse, 2);
trainingMean = nan(nQuartets, nSites);
for quartet = 1:nQuartets
    use = trainingMask & D.quartet == quartet;
    assert(any(use), 'Training fold lacks quartet %d.', quartet);
    trainingMean(quartet, :) = mean(D.normalizedResponse(use, :), 1);
end
centered = D.normalizedResponse - trainingMean(D.quartet, :);
X = centered .* alignmentByTrial;
X(~isfinite(X)) = 0;
end

function [trial, normalizedAll, responseComplete] = readTrialResponses( ...
        cfg, globalSites, baseline, noiseSD, opt)
dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
m1 = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
m2 = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
ALLMAT = double(m2.ALLMAT);
tb = double(m2.tb);
tb = tb(:)';
[~, nAllTrials, nTimes] = size(m1, 'normMUA');
assert(size(ALLMAT, 1) == nAllTrials && numel(tb) == nTimes, ...
    'Trial metadata and normMUA dimensions differ.');

stimulusAll = double(ALLMAT(:, 1));
include = ismember(ALLMAT(:, 11), opt.Days(:));
if opt.OnlyCorrect
    include = include & ALLMAT(:, 9) == 1;
end
include = include & isfinite(stimulusAll) & stimulusAll >= 1 & ...
    stimulusAll <= 384 & stimulusAll == floor(stimulusAll);
timeSamples = find(tb >= opt.ResponseWindow(1) & tb <= opt.ResponseWindow(2));
assert(~isempty(timeSamples), 'Response window does not overlap tb.');

trialIndex = find(include);
nTrials = numel(trialIndex);
nSites = numel(globalSites);
normalizedAllTrials = nan(nAllTrials, nSites);
fprintf('Reading %d IT trials in chunks of %d.\n', nTrials, opt.ChunkTrials);
for firstTrial = 1:opt.ChunkTrials:nAllTrials
    lastTrial = min(nAllTrials, firstTrial + opt.ChunkTrials - 1);
    range = firstTrial:lastTrial;
    selected = include(range);
    if ~any(selected)
        continue;
    end
    raw = double(m1.normMUA(globalSites, range, timeSamples));
    response = reshape(mean(raw, 3, 'omitnan'), nSites, numel(range));
    normalized = (response - baseline) ./ noiseSD;
    normalizedAllTrials(range(selected), :) = normalized(:, selected)';
end
normalizedAll = normalizedAllTrials(trialIndex, :);
responseComplete = all(isfinite(normalizedAll), 1)';

stimulus = stimulusAll(trialIndex);
position = mod(stimulus - 1, 8) + 1;
classLabel = -ones(nTrials, 1);
classLabel(position >= 5) = 1;
quartet = stimulusToQuartet(stimulus);
validateTrialBalance(quartet, classLabel, 96);

trial = struct();
trial.trialIndex = trialIndex;
trial.stimulus = stimulus;
trial.quartet = quartet;
trial.classLabel = classLabel;
trial.responseWindowSampled = [tb(timeSamples(1)), tb(timeSamples(end))];
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [80 80 1450 850], ...
    'Name', 'IT color-decoder comparison', 'NumberTitle', 'off');
models = {OUT.hardCenter, OUT.nearestCurve, OUT.occupancyMatched};
labels = {'RF center on curve','Nearest curve','Gaussian occupancy'};
colors = [0.45 0.45 0.45; 0.90 0.58 0.12; 0.24 0.55 0.72];

subplot(2, 2, 1);
accuracy = 100 * cellfun(@(x) x.selectedMeanAccuracy, models);
accuracySE = 100 * cellfun(@(x) x.selectedAccuracySE, models);
b = bar(accuracy, 'FaceColor', 'flat');
b.CData = colors;
hold on;
errorbar(1:3, accuracy, accuracySE, '.k', 'LineWidth', 1.4);
yline(50, 'k:');
set(gca, 'XTickLabel', labels);
ylabel('Cross-validated accuracy (%)');
ylim([45 100]);
title(sprintf('Matched population: N=%d sites', OUT.nMatchedCenterSites));
formatAxes(gca);

subplot(2, 2, 2);
bestAccuracy = 100 * cellfun(@(x) x.bestMeanAccuracy, models);
b = bar(bestAccuracy, 'FaceColor', 'flat');
b.CData = colors;
hold on;
yline(50, 'k:');
set(gca, 'XTickLabel', labels);
ylabel('Highest grid accuracy (%)');
ylim([45 100]);
title('Maximum before one-SE sparsity selection');
formatAxes(gca);

subplot(2, 2, 3);
nSites = cellfun(@(x) x.selectedMeanNonzero, models);
b = bar(nSites, 'FaceColor', 'flat');
b.CData = colors;
set(gca, 'XTickLabel', labels);
ylabel('Mean nonzero sites');
title('Selected elastic-net models');
formatAxes(gca);

subplot(2, 2, 4);
occAccuracy = 100 * [OUT.occupancyMatched.selectedMeanAccuracy, ...
    OUT.occupancyAll.selectedMeanAccuracy];
occSE = 100 * [OUT.occupancyMatched.selectedAccuracySE, ...
    OUT.occupancyAll.selectedAccuracySE];
b = bar(occAccuracy, 'FaceColor', 'flat');
b.CData = [colors(3, :); 0.28 0.68 0.42];
hold on;
errorbar(1:2, occAccuracy, occSE, '.k', 'LineWidth', 1.4);
yline(50, 'k:');
set(gca, 'XTickLabel', {sprintf('Matched N=%d', OUT.nMatchedCenterSites), ...
    sprintf('All responsive N=%d', OUT.nResponsiveSites)});
ylabel('Cross-validated accuracy (%)');
ylim([45 100]);
title('Gaussian occupancy population');
formatAxes(gca);

sgtitle(sprintf(['Nilson IT color decoding, %g-%g ms | shared %dx%d-fold ' ...
    'quartet-balanced CV'], OUT.responseWindow(1), OUT.responseWindow(2), ...
    OUT.numRepeats, OUT.numFolds), 'FontWeight', 'bold');
end

function printSummary(OUT)
fprintf('\nIT color decoder comparison summary\n');
models = {'hardCenter','nearestCurve','occupancyMatched','occupancyAll'};
for i = 1:numel(models)
    R = OUT.(models{i});
    fprintf(['  %s: selected CV %.2f%% +/- %.2f%%; best %.2f%%; ' ...
        'mean nonzero %.1f; final nonzero %d.\n'], R.label, ...
        100 * R.selectedMeanAccuracy, 100 * R.selectedAccuracySE, ...
        100 * R.bestMeanAccuracy, R.selectedMeanNonzero, R.finalNonzero);
end
fprintf('  Matched selected-accuracy differences (percentage points):\n');
fprintf('    nearest - hard: %.2f\n', 100 * (...
    OUT.nearestCurve.selectedMeanAccuracy - OUT.hardCenter.selectedMeanAccuracy));
fprintf('    occupancy - hard: %.2f\n', 100 * (...
    OUT.occupancyMatched.selectedMeanAccuracy - OUT.hardCenter.selectedMeanAccuracy));
fprintf('    occupancy - nearest: %.2f\n', 100 * (...
    OUT.occupancyMatched.selectedMeanAccuracy - OUT.nearestCurve.selectedMeanAccuracy));
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 10, 'Layer', 'top');
end

function name = nearestResultName(threshold)
stem = sprintf('Color_tuning_IT_nearest_curve_respSNR%.2g_N', threshold);
stem = strrep(stem, '.', 'p');
name = [stem '.mat'];
end

function quartet = stimulusToQuartet(stimulus)
block = floor((stimulus - 1) / 8);
withinBlock = mod(stimulus - 1, 8) + 1;
quartet = 2 * block + 1 + ...
    (withinBlock >= 3 & withinBlock <= 4 | ...
    withinBlock >= 7 & withinBlock <= 8);
end

function validateTrialBalance(quartet, classLabel, nQuartets)
assert(isequal(unique(quartet(:))', 1:nQuartets), ...
    'Trials must cover all %d quartets.', nQuartets);
for q = 1:nQuartets
    for classValue = [-1 1]
        assert(nnz(quartet == q & classLabel == classValue) >= 2, ...
            'Quartet %d class %d has fewer than two trials.', q, classValue);
    end
end
end

function foldIndex = balancedFoldIndex(quartet, classLabel, nFolds, seed)
rng(seed, 'twister');
foldIndex = zeros(numel(classLabel), 1);
for quartetValue = unique(quartet(:))'
    for classValue = [-1 1]
        trials = find(quartet == quartetValue & classLabel == classValue);
        trials = trials(randperm(numel(trials)));
        foldOrder = randperm(nFolds);
        labels = repmat(foldOrder, 1, ceil(numel(trials) / nFolds));
        foldIndex(trials) = labels(1:numel(trials));
    end
end
assert(all(foldIndex > 0), 'Some trials lack a fold assignment.');
for fold = 1:nFolds
    train = foldIndex ~= fold;
    for q = unique(quartet(:))'
        assert(all(ismember([-1 1], unique(classLabel(train & quartet == q))')), ...
            'Training fold %d lacks one class for quartet %d.', fold, q);
    end
end
end

function weights = classBalancingWeights(classLabel)
n = numel(classLabel);
nPositive = nnz(classLabel == 1);
nNegative = nnz(classLabel == -1);
weights = zeros(n, 1);
weights(classLabel == 1) = n / (2 * nPositive);
weights(classLabel == -1) = n / (2 * nNegative);
end

function [alphaIdx, lambdaIdx, bestAccuracy, threshold] = ...
        selectHyperparameters(meanAccuracy, accuracySE, meanNonzero)
[bestAccuracy, bestIndex] = max(meanAccuracy(:));
threshold = bestAccuracy - accuracySE(bestIndex);
candidate = isfinite(meanAccuracy) & meanAccuracy >= threshold & ...
    meanNonzero > 0;
assert(any(candidate(:)), 'No model satisfies the one-SE rule.');
fewestSites = min(meanNonzero(candidate));
candidate = candidate & abs(meanNonzero - fewestSites) < 1e-12;
candidateIndex = find(candidate);
[~, bestCandidate] = max(meanAccuracy(candidateIndex));
[alphaIdx, lambdaIdx] = ind2sub(size(meanAccuracy), ...
    candidateIndex(bestCandidate));
end

function n = countNonzero(B, tolerance)
scale = max(abs(B), [], 1);
threshold = tolerance .* max(scale, 1);
n = sum(abs(B) > threshold, 1);
end

function predicted = signClass(score)
predicted = ones(size(score));
predicted(score < 0) = -1;
end

function [score, responsive] = computeVisualResponseSelection( ...
        R, globalSites, baseline, noiseSD, topK, threshold, nQuartets)
nSites = numel(globalSites);
quartetEarly = nan(nSites, nQuartets);
quartetLate = nan(nSites, nQuartets);
nTrials = double(R.nTrials);
for site = 1:nSites
    globalSite = globalSites(site);
    if isvector(nTrials)
        nTrialSite = double(nTrials(:));
    else
        nTrialSite = double(nTrials(globalSite, :))';
    end
    early = squeeze(double(R.meanAct(globalSite, :, 2)))';
    late = squeeze(double(R.meanAct(globalSite, :, 3)))';
    for quartet = 1:nQuartets
        members = quartetMembers(quartet);
        quartetEarly(site, quartet) = weightedStimulusMean( ...
            early(members), nTrialSite(members));
        quartetLate(site, quartet) = weightedStimulusMean( ...
            late(members), nTrialSite(members));
    end
end
quartetEarly = (quartetEarly - baseline) ./ noiseSD;
quartetLate = (quartetLate - baseline) ./ noiseSD;
score = max([topKAbsoluteMean(quartetEarly, topK), ...
    topKAbsoluteMean(quartetLate, topK)], [], 2, 'omitnan');
responsive = isfinite(score) & score > threshold;
end

function members = quartetMembers(quartet)
block = floor((quartet - 1) / 2);
if mod(quartet, 2) == 1
    offsets = [1 2 5 6];
else
    offsets = [3 4 7 8];
end
members = 8 * block + offsets;
end

function mu = weightedStimulusMean(response, nTrials)
valid = isfinite(response) & isfinite(nTrials) & nTrials > 0;
if any(valid)
    mu = sum(response(valid) .* nTrials(valid)) / sum(nTrials(valid));
else
    mu = NaN;
end
end

function value = topKAbsoluteMean(responseByQuartet, topK)
nSites = size(responseByQuartet, 1);
value = nan(nSites, 1);
for site = 1:nSites
    x = abs(responseByQuartet(site, :));
    x = sort(x(isfinite(x)), 'descend');
    if ~isempty(x)
        value(site) = mean(x(1:min(topK, numel(x))));
    end
end
end
