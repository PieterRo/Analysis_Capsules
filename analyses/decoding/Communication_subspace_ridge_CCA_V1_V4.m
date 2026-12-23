function OUT = Communication_subspace_ridge_CCA_V1_V4(varargin)
%COMMUNICATION_SUBSPACE_RIDGE_CCA_V1_V4 Shared V1-V4 noise dimensions.
%
% Fits ridge-regularized CCA to fixed-site V1 and V4 population responses.
% Exact-stimulus means, site means, and site scales are estimated from the
% training data in every fold. RF-on-curve masks and decoder sign flips are
% deliberately not applied. Ridge is selected inside each outer fold.

p = inputParser;
p.addParameter('AreaPair', {'V1','V4'}, ...
    @(x) iscell(x) && numel(x) == 2 && ...
    ismember(x{1}, {'V1','V4'}) && ismember(x{2}, {'V4','IT'}));
p.addParameter('ResponseWindow', [300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && ...
    all(isfinite(x)) && x(1) < x(2));
p.addParameter('RidgeGrid', logspace(-3, 2, 9), ...
    @(x) isnumeric(x) && isvector(x) && all(isfinite(x)) && all(x > 0));
p.addParameter('NumOuterFolds', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumInnerFolds', 3, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('MinStimulusRepetitions', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('MaxComponents', 30, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('NumPermutations', 100, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
p.addParameter('RandomSeed', 140926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ChunkTrials', 100, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) ischar(x) || (isstring(x) && isscalar(x)));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
opt.RidgeGrid = unique(double(opt.RidgeGrid(:)'));
opt.ResponseWindow = double(opt.ResponseWindow);
areaNames = opt.AreaPair;
assert(~strcmp(areaNames{1}, areaNames{2}), 'Areas must differ.');
itSelection = lower(string(opt.ITSelection));
assert(ismember(itSelection, ["functional", "visual"]), ...
    'ITSelection must be ''functional'' or ''visual''.');

cfg = config();
sourceFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
assert(isfile(sourceFile), 'Missing feature source %s.', sourceFile);
source = load(sourceFile, 'OUT');
area = struct();
area.V1 = source.OUT.V1;
area.V4 = source.OUT.V4;
itSourceFile = '';
if strcmp(areaNames{2}, 'IT')
    [area.IT, itSourceFile] = loadITResponseSource(cfg, itSelection);
end
firstName = areaNames{1};
secondName = areaNames{2};
firstSource = area.(firstName);
secondSource = area.(secondName);

[trialIndex, firstRow, secondRow] = intersect( ...
    firstSource.trialIndex(:), secondSource.trialIndex(:));
stimulus = double(firstSource.stimulus(firstRow));
quartet = double(firstSource.quartet(firstRow));
assert(isequal(stimulus, double(secondSource.stimulus(secondRow))), ...
    '%s and %s stimulus labels differ on shared trials.', firstName, secondName);
assert(isequal(quartet, double(secondSource.quartet(secondRow))), ...
    '%s and %s quartet labels differ on shared trials.', firstName, secondName);

[responseFirst, sampledFirst, firstResponseSource] = ...
    areaResponses(firstSource, cfg, opt);
[responseSecond, sampledSecond, secondResponseSource] = ...
    areaResponses(secondSource, cfg, opt);
assert(isequal(sampledFirst, sampledSecond), ...
    'The two areas use different sampled response windows.');
responseWindowSampled = sampledFirst;
responseSource = sprintf('%s: %s; %s: %s', firstName, ...
    firstResponseSource, secondName, secondResponseSource);
X = responseFirst(firstRow, :);
Y = responseSecond(secondRow, :);
assert(all(isfinite(X(:))) && all(isfinite(Y(:))), ...
    'Fixed-site response matrices must be finite.');

[stimulusValues, ~, stimulusGroup] = unique(stimulus, 'sorted');
repetitions = accumarray(stimulusGroup, 1);
keepStimulus = repetitions >= opt.MinStimulusRepetitions;
keepTrial = keepStimulus(stimulusGroup);
excludedStimulus = stimulusValues(~keepStimulus);
trialIndex = trialIndex(keepTrial);
stimulus = stimulus(keepTrial);
quartet = quartet(keepTrial);
X = X(keepTrial, :);
Y = Y(keepTrial, :);

nTrials = size(X, 1);
nComponents = min([opt.MaxComponents, size(X, 2), size(Y, 2)]);
assert(nTrials > size(X, 2) && nTrials > size(Y, 2), ...
    'CCA requires more retained trials than sites in this implementation.');
fprintf(['Ridge CCA %s-%s: %d trials, %d stimuli, %d quartets, ' ...
    '%d %s sites, %d %s sites.\n'], firstName, secondName, ...
    nTrials, numel(unique(stimulus)), ...
    numel(unique(quartet)), size(X, 2), firstName, size(Y, 2), secondName);

outerFold = stimulusBalancedFolds(stimulus, opt.NumOuterFolds, ...
    opt.RandomSeed);
outerSelectedRidge = nan(opt.NumOuterFolds, 1);
outerV1Score = nan(nTrials, nComponents);
outerV4Score = nan(nTrials, nComponents);
foldData = cell(opt.NumOuterFolds, 1);

for outer = 1:opt.NumOuterFolds
    isTest = outerFold == outer;
    isTrain = ~isTest;
    innerFold = stimulusBalancedFolds(stimulus(isTrain), ...
        opt.NumInnerFolds, opt.RandomSeed + 100 * outer);
    innerCorrelation = nan(numel(opt.RidgeGrid), opt.NumInnerFolds);

    for inner = 1:opt.NumInnerFolds
        outerTrainRows = find(isTrain);
        isInnerTest = innerFold == inner;
        innerTestRows = outerTrainRows(isInnerTest);
        innerTrainRows = outerTrainRows(~isInnerTest);
        D = prepareFold(X, Y, stimulus, innerTrainRows, innerTestRows);
        for ridgeIdx = 1:numel(opt.RidgeGrid)
            [A, B] = fitRidgeCCA(D.XTrain, D.YTrain, ...
                opt.RidgeGrid(ridgeIdx), 1);
            innerCorrelation(ridgeIdx, inner) = safeCorrelation( ...
                D.XTest * A, D.YTest * B);
        end
    end

    meanInner = mean(innerCorrelation, 2, 'omitnan');
    seInner = std(innerCorrelation, 0, 2, 'omitnan') ./ ...
        sqrt(sum(isfinite(innerCorrelation), 2));
    selectedIdx = selectOneSERidge(meanInner, seInner, opt.RidgeGrid);
    outerSelectedRidge(outer) = opt.RidgeGrid(selectedIdx);

    D = prepareFold(X, Y, stimulus, find(isTrain), find(isTest));
    [A, B] = fitRidgeCCA(D.XTrain, D.YTrain, ...
        outerSelectedRidge(outer), nComponents);
    [scoreX, scoreY] = standardizedCanonicalScores( ...
        D.XTrain, D.YTrain, D.XTest, D.YTest, A, B);
    outerV1Score(isTest, :) = scoreX;
    outerV4Score(isTest, :) = scoreY;
    D.ridge = outerSelectedRidge(outer);
    foldData{outer} = D;
    fprintf('  outer fold %d/%d: ridge %.4g, first-component r %.4f\n', ...
        outer, opt.NumOuterFolds, outerSelectedRidge(outer), ...
        safeCorrelation(scoreX(:, 1), scoreY(:, 1)));
end

assert(all(isfinite(outerV1Score(:))) && all(isfinite(outerV4Score(:))), ...
    'Cross-validated canonical scores contain non-finite values.');
crossValidatedCorrelation = componentCorrelations( ...
    outerV1Score, outerV4Score);

[tuningMean, tuningSE, tuningByFold] = tuneRidgeOnFullData( ...
    X, Y, stimulus, outerFold, opt.RidgeGrid);
finalRidgeIndex = selectOneSERidge(tuningMean, tuningSE, opt.RidgeGrid);
finalRidge = opt.RidgeGrid(finalRidgeIndex);

[XResidual, ~] = residualizeByTrainingStimulus( ...
    X, stimulus, true(nTrials, 1), true(nTrials, 1));
[YResidual, ~] = residualizeByTrainingStimulus( ...
    Y, stimulus, true(nTrials, 1), true(nTrials, 1));
[XStandardized, xMean, xScale] = standardizeTraining(XResidual);
[YStandardized, yMean, yScale] = standardizeTraining(YResidual);
[finalAStandardized, finalBStandardized, singularValue] = ...
    fitRidgeCCA(XStandardized, YStandardized, finalRidge, nComponents);
finalAResponseUnits = finalAStandardized ./ xScale(:);
finalBResponseUnits = finalBStandardized ./ yScale(:);

nullCorrelation = permutationNull(foldData, nTrials, nComponents, ...
    opt.NumPermutations, opt.RandomSeed + 50000);
if isempty(nullCorrelation)
    null95 = nan(nComponents, 1);
    permutationP = nan(nComponents, 1);
else
    null95 = prctile(nullCorrelation, 95, 2);
    permutationP = (1 + sum(nullCorrelation >= ...
        crossValidatedCorrelation, 2)) ./ (opt.NumPermutations + 1);
end
isAboveNull95 = crossValidatedCorrelation > null95;
nSelectedComponents = firstContiguousTrue(isAboveNull95);

if nSelectedComponents > 0
    [communicationBasisV1, ~] = qr( ...
        finalAResponseUnits(:, 1:nSelectedComponents), 0);
    [communicationBasisV4, ~] = qr( ...
        finalBResponseUnits(:, 1:nSelectedComponents), 0);
else
    communicationBasisV1 = zeros(size(X, 2), 0);
    communicationBasisV4 = zeros(size(Y, 2), 0);
end

component = (1:nComponents)';
componentTable = table(component, crossValidatedCorrelation, null95, ...
    permutationP, isAboveNull95, 'VariableNames', ...
    {'Component','CrossValidatedR','Shuffled95','PermutationP','AboveShuffled95'});

OUT = struct();
OUT.description = ['Nested cross-validated ridge CCA of two areas'' ' ...
    'trial-to-trial population residuals around exact-stimulus means.'];
OUT.monkey = 'Mr Nilson';
OUT.areaPair = areaNames;
OUT.responseWindow = opt.ResponseWindow;
OUT.responseWindowSampled = responseWindowSampled;
OUT.sourceFile = sourceFile;
OUT.itSourceFile = itSourceFile;
OUT.ITSelection = char(itSelection);
OUT.responseSource = responseSource;
OUT.siteSelection = ['Fixed response-qualified sites from saved decoders; ' ...
    'RF masks, sign flips, and IT alignment values are not used.'];
OUT.residualization = ['Within every cross-validation split, each exact ' ...
    'stimulus mean is estimated from training repetitions only and applied ' ...
    'to training and held-out responses.'];
OUT.crossValidation = ['Nested stimulus-balanced folds; inner folds select ' ...
    'ridge by the one-standard-error rule and outer folds evaluate it.'];
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.excludedStimulusLowRepetition = excludedStimulus;
OUT.minStimulusRepetitions = opt.MinStimulusRepetitions;
OUT.numTrials = nTrials;
OUT.numStimuli = numel(unique(stimulus));
OUT.numQuartets = numel(unique(quartet));
OUT.(['numSites' firstName]) = size(X, 2);
OUT.(['numSites' secondName]) = size(Y, 2);
OUT.(['siteIndexGlobal' firstName]) = firstSource.siteIndexGlobal;
OUT.(['siteIndexGlobal' secondName]) = secondSource.siteIndexGlobal;
OUT.ridgeGrid = opt.RidgeGrid;
OUT.outerFold = outerFold;
OUT.outerSelectedRidge = outerSelectedRidge;
OUT.(['crossValidatedScore' firstName]) = outerV1Score;
OUT.(['crossValidatedScore' secondName]) = outerV4Score;
OUT.crossValidatedCorrelation = crossValidatedCorrelation;
OUT.tuningCorrelationByFold = tuningByFold;
OUT.tuningMeanCorrelation = tuningMean;
OUT.tuningSE = tuningSE;
OUT.finalRidge = finalRidge;
OUT.(['finalCanonicalCoefficientStandardized' firstName]) = finalAStandardized;
OUT.(['finalCanonicalCoefficientStandardized' secondName]) = finalBStandardized;
OUT.(['finalCanonicalCoefficientResponseUnits' firstName]) = finalAResponseUnits;
OUT.(['finalCanonicalCoefficientResponseUnits' secondName]) = finalBResponseUnits;
OUT.finalRegularizedCanonicalCorrelation = singularValue;
OUT.(['fullDataResidual' firstName]) = XResidual;
OUT.(['fullDataResidual' secondName]) = YResidual;
OUT.(['fullDataStandardizationMean' firstName]) = xMean;
OUT.(['fullDataStandardizationMean' secondName]) = yMean;
OUT.(['fullDataStandardizationScale' firstName]) = xScale;
OUT.(['fullDataStandardizationScale' secondName]) = yScale;
OUT.nullCorrelation = nullCorrelation;
OUT.componentTable = componentTable;
OUT.numComponentsAboveShuffled95Contiguous = nSelectedComponents;
OUT.(['communicationBasisResponseUnits' firstName]) = communicationBasisV1;
OUT.(['communicationBasisResponseUnits' secondName]) = communicationBasisV4;
OUT.basisNote = ['QR-orthonormalized ridge-CCA readout coefficients in ' ...
    'normalized-response coordinates for the contiguous components that ' ...
    'exceed the pointwise shuffled 95th percentile.'];

stem = resultStem(opt.ResponseWindow, areaNames, itSelection);
resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
figureFile = fullfile(cfg.resultsDir, [stem '.png']);
summaryFile = fullfile(cfg.resultsDir, [stem '_components.csv']);
OUT.resultFile = resultFile;
OUT.figureFile = figureFile;
OUT.summaryFile = summaryFile;

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT);
end
if opt.SaveOutputs
    save(resultFile, 'OUT', '-v7.3');
    writetable(componentTable, summaryFile);
    if ~isempty(fig)
        print(fig, figureFile, '-dpng', '-r180');
    end
    fprintf('Saved %s\n', resultFile);
    fprintf('Saved %s\n', summaryFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', figureFile);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end

fprintf('\nCross-validated %s-%s ridge CCA\n', firstName, secondName);
fprintf('  final full-data ridge: %.4g\n', finalRidge);
for idx = 1:nComponents
    fprintf('  component %2d: held-out r = % .4f, null95 = % .4f, p_perm = %.4g\n', ...
        idx, crossValidatedCorrelation(idx), null95(idx), permutationP(idx));
end
fprintf('  contiguous components above shuffled 95%%: %d\n', ...
    nSelectedComponents);
end

function [source, decoderFile] = loadITResponseSource(cfg, itSelection)
if itSelection == "functional"
    decoderName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_N.mat'];
else
    decoderName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat'];
end
decoderFile = fullfile(cfg.resultsDir, decoderName);
assert(isfile(decoderFile), 'Missing IT attention decoder %s.', decoderFile);
saved = load(decoderFile, 'OUT');
decoder = saved.OUT.IT;
geometry = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange');
summary = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
allIT = double(geometry.RFrange(:));
assert(isequal(allIT, (769:1024)'), 'Unexpected IT channel range.');
if exist('compute_snr_per_color_region', 'file') ~= 2
    addpath(fullfile(cfg.repoRoot, 'core', 'snr'));
end
snr = compute_snr_per_color_region(summary.R, geometry.Tall_IT, allIT);
localSites = double(decoder.siteIndexGlobal(:)) - 768;
assert(isequal(allIT(localSites), double(decoder.siteIndexGlobal(:))), ...
    'IT decoder sites do not match the RF geometry range.');
source = struct();
source.region = 'IT';
source.trialIndex = decoder.trialIndex;
source.stimulus = decoder.stimulus;
source.quartet = decoder.quartet;
source.siteIndexGlobal = decoder.siteIndexGlobal;
source.siteIndexLocal = localSites;
source.baseline = double(snr.muSpont(:));
source.responseScale = double(snr.sdSpont(:));
assert(all(isfinite(source.responseScale(localSites)) & ...
    source.responseScale(localSites) > 0), ...
    'IT decoder sites lack finite spontaneous normalization.');
end

function [response, sampledWindow, responseSource] = ...
        areaResponses(source, cfg, opt)
if ~strcmp(source.region, 'IT') && isequal(opt.ResponseWindow, [300 500])
    response = double(source.normalizedResponse);
    sampledWindow = double(source.responseWindowSampled);
    responseSource = 'saved normalizedResponse';
else
    [response, sampledWindow] = readNormalizedResponses( ...
        source, cfg, opt.ResponseWindow, opt.ChunkTrials);
    responseSource = 'normMUA reread at requested window';
end
end

function [normalizedResponse, sampledWindow] = readNormalizedResponses( ...
        source, cfg, responseWindow, chunkTrials)
dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
m1 = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
m2 = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
tb = double(m2.tb);
tb = tb(:)';
timeSamples = find(tb >= responseWindow(1) & tb <= responseWindow(2));
assert(~isempty(timeSamples), ...
    'Response window %g-%g ms does not overlap tb.', ...
    responseWindow(1), responseWindow(2));
sampledWindow = [tb(timeSamples(1)) tb(timeSamples(end))];

trialIndex = double(source.trialIndex(:));
globalSites = double(source.siteIndexGlobal(:));
localSites = double(source.siteIndexLocal(:));
switch source.region
    case 'V1'
        regionSites = 1:512;
    case 'V4'
        regionSites = 513:768;
    case 'IT'
        regionSites = 769:1024;
    otherwise
        error('Unknown region %s.', source.region);
end
assert(isequal(globalSites, regionSites(localSites)'), ...
    '%s local/global site mapping is inconsistent.', source.region);
baseline = double(source.baseline(localSites));
responseScale = double(source.responseScale(localSites));
assert(all(isfinite(responseScale) & responseScale > 0), ...
    '%s has invalid response scales.', source.region);

[~, nAllTrials, ~] = size(m1, 'normMUA');
rowByGlobalTrial = zeros(nAllTrials, 1);
rowByGlobalTrial(trialIndex) = 1:numel(trialIndex);
normalizedResponse = nan(numel(trialIndex), numel(globalSites));
for firstTrial = 1:chunkTrials:nAllTrials
    lastTrial = min(nAllTrials, firstTrial + chunkTrials - 1);
    globalRange = firstTrial:lastTrial;
    selected = rowByGlobalTrial(globalRange) > 0;
    if ~any(selected)
        continue;
    end
    rows = rowByGlobalTrial(globalRange(selected));
    raw = double(m1.normMUA(regionSites, globalRange, timeSamples));
    trialResponse = reshape(mean(raw, 3, 'omitnan'), ...
        numel(regionSites), numel(globalRange));
    trialResponse = trialResponse(localSites, :);
    normalized = (trialResponse(:, selected) - baseline) ./ responseScale;
    normalizedResponse(rows, :) = normalized';
end
assert(all(isfinite(normalizedResponse(:))), ...
    '%s normalized responses contain non-finite values.', source.region);
end

function stem = resultStem(responseWindow, areaPair, itSelection)
stem = sprintf('Communication_subspace_ridge_CCA_%s_%s_stimulusResidual', ...
    areaPair{1}, areaPair{2});
if ~isequal(responseWindow, [300 500])
    stem = sprintf('%s_%gto%gms', stem, responseWindow(1), responseWindow(2));
end
if any(strcmp(areaPair, 'IT')) && itSelection == "functional"
    stem = [stem '_ITfunctional'];
end
stem = [stem '_N'];
end

function D = prepareFold(X, Y, stimulus, trainRows, testRows)
nTrials = size(X, 1);
trainMask = false(nTrials, 1);
testMask = false(nTrials, 1);
trainMask(trainRows) = true;
testMask(testRows) = true;
assert(~any(trainMask & testMask), 'Training and test rows overlap.');
[XTrainResidual, XTestResidual] = residualizeByTrainingStimulus( ...
    X, stimulus, trainMask, testMask);
[YTrainResidual, YTestResidual] = residualizeByTrainingStimulus( ...
    Y, stimulus, trainMask, testMask);
[XTrain, ~, xScale, XTest] = standardizeTraining( ...
    XTrainResidual, XTestResidual);
[YTrain, ~, yScale, YTest] = standardizeTraining( ...
    YTrainResidual, YTestResidual);
assert(all(xScale > 0) && all(yScale > 0), ...
    'A training fold contains a constant site.');
D = struct('XTrain', XTrain, 'YTrain', YTrain, ...
    'XTest', XTest, 'YTest', YTest, ...
    'trainRows', trainRows(:), 'testRows', testRows(:));
end

function [trainResidual, applyResidual] = residualizeByTrainingStimulus( ...
        response, stimulus, trainMask, applyMask)
trainRows = find(trainMask);
applyRows = find(applyMask);
trainResidual = nan(numel(trainRows), size(response, 2));
applyResidual = nan(numel(applyRows), size(response, 2));
trainStimulus = stimulus(trainRows);
applyStimulus = stimulus(applyRows);
for value = unique(stimulus(applyMask | trainMask))'
    localTrain = trainStimulus == value;
    localApply = applyStimulus == value;
    assert(any(localTrain), ...
        'Stimulus %d occurs in the test set but not the training set.', value);
    stimulusMean = mean(response(trainRows(localTrain), :), 1);
    trainResidual(localTrain, :) = ...
        response(trainRows(localTrain), :) - stimulusMean;
    applyResidual(localApply, :) = ...
        response(applyRows(localApply), :) - stimulusMean;
end
assert(all(isfinite(trainResidual(:))) && all(isfinite(applyResidual(:))), ...
    'Exact-stimulus residualization produced non-finite values.');
end

function [trainZ, trainMean, trainScale, applyZ] = ...
        standardizeTraining(trainResponse, applyResponse)
if nargin < 2
    applyResponse = [];
end
trainMean = mean(trainResponse, 1);
trainScale = std(trainResponse, 0, 1);
trainScale(~isfinite(trainScale) | trainScale <= eps) = 1;
trainZ = (trainResponse - trainMean) ./ trainScale;
if isempty(applyResponse)
    applyZ = [];
else
    applyZ = (applyResponse - trainMean) ./ trainScale;
end
end

function [A, B, singularValue] = fitRidgeCCA(X, Y, ridge, nComponents)
n = size(X, 1);
assert(size(Y, 1) == n, 'CCA areas have different trial counts.');
Sxx = (X' * X) / max(n - 1, 1) + ridge * eye(size(X, 2));
Syy = (Y' * Y) / max(n - 1, 1) + ridge * eye(size(Y, 2));
Sxy = (X' * Y) / max(n - 1, 1);
invSqrtX = inverseSquareRoot(Sxx);
invSqrtY = inverseSquareRoot(Syy);
[left, singularMatrix, right] = svd( ...
    invSqrtX * Sxy * invSqrtY, 'econ');
nComponents = min([nComponents, size(left, 2), size(right, 2)]);
A = invSqrtX * left(:, 1:nComponents);
B = invSqrtY * right(:, 1:nComponents);
singularValue = diag(singularMatrix);
singularValue = singularValue(1:nComponents);
end

function M = inverseSquareRoot(S)
S = (S + S') / 2;
[V, D] = eig(S);
eigenvalue = diag(D);
floorValue = max(max(eigenvalue) * 1e-12, eps);
eigenvalue = max(eigenvalue, floorValue);
M = V * diag(1 ./ sqrt(eigenvalue)) * V';
M = (M + M') / 2;
end

function [testScoreX, testScoreY] = standardizedCanonicalScores( ...
        XTrain, YTrain, XTest, YTest, A, B)
trainScoreX = XTrain * A;
trainScoreY = YTrain * B;
scaleX = std(trainScoreX, 0, 1);
scaleY = std(trainScoreY, 0, 1);
scaleX(scaleX <= eps | ~isfinite(scaleX)) = 1;
scaleY(scaleY <= eps | ~isfinite(scaleY)) = 1;
testScoreX = (XTest * A) ./ scaleX;
testScoreY = (YTest * B) ./ scaleY;
end

function fold = stimulusBalancedFolds(stimulus, nFolds, seed)
previousState = rng;
cleanup = onCleanup(@() rng(previousState));
rng(seed, 'twister');
fold = zeros(numel(stimulus), 1);
for value = unique(stimulus(:))'
    rows = find(stimulus == value);
    rows = rows(randperm(numel(rows)));
    offset = randi(nFolds) - 1;
    fold(rows) = mod((0:numel(rows) - 1)' + offset, nFolds) + 1;
end
assert(all(fold >= 1 & fold <= nFolds), 'Invalid fold assignment.');
end

function selectedIdx = selectOneSERidge(meanCorrelation, se, ridgeGrid)
[bestCorrelation, bestIdx] = max(meanCorrelation);
assert(isfinite(bestCorrelation), 'No finite ridge-CV correlation.');
threshold = bestCorrelation - se(bestIdx);
candidate = find(meanCorrelation >= threshold);
[~, mostRegularized] = max(ridgeGrid(candidate));
selectedIdx = candidate(mostRegularized);
end

function [meanCorrelation, seCorrelation, byFold] = tuneRidgeOnFullData( ...
        X, Y, stimulus, fold, ridgeGrid)
nFolds = max(fold);
byFold = nan(numel(ridgeGrid), nFolds);
for foldIdx = 1:nFolds
    isTest = fold == foldIdx;
    D = prepareFold(X, Y, stimulus, find(~isTest), find(isTest));
    for ridgeIdx = 1:numel(ridgeGrid)
        [A, B] = fitRidgeCCA(D.XTrain, D.YTrain, ridgeGrid(ridgeIdx), 1);
        byFold(ridgeIdx, foldIdx) = safeCorrelation( ...
            D.XTest * A, D.YTest * B);
    end
end
meanCorrelation = mean(byFold, 2, 'omitnan');
seCorrelation = std(byFold, 0, 2, 'omitnan') ./ ...
    sqrt(sum(isfinite(byFold), 2));
end

function nullCorrelation = permutationNull( ...
        foldData, nTrials, nComponents, nPermutations, seed)
if nPermutations == 0
    nullCorrelation = zeros(nComponents, 0);
    return;
end
previousState = rng;
cleanup = onCleanup(@() rng(previousState));
rng(seed, 'twister');
nullCorrelation = nan(nComponents, nPermutations);
for permutation = 1:nPermutations
    scoreX = nan(nTrials, nComponents);
    scoreY = nan(nTrials, nComponents);
    for foldIdx = 1:numel(foldData)
        D = foldData{foldIdx};
        shuffledTrainY = D.YTrain(randperm(size(D.YTrain, 1)), :);
        shuffledTestY = D.YTest(randperm(size(D.YTest, 1)), :);
        [A, B] = fitRidgeCCA(D.XTrain, shuffledTrainY, ...
            D.ridge, nComponents);
        [foldX, foldY] = standardizedCanonicalScores( ...
            D.XTrain, shuffledTrainY, D.XTest, shuffledTestY, A, B);
        scoreX(D.testRows, :) = foldX;
        scoreY(D.testRows, :) = foldY;
    end
    nullCorrelation(:, permutation) = componentCorrelations(scoreX, scoreY);
end
end

function r = componentCorrelations(X, Y)
r = nan(size(X, 2), 1);
for component = 1:size(X, 2)
    r(component) = safeCorrelation(X(:, component), Y(:, component));
end
end

function r = safeCorrelation(x, y)
if std(x) <= eps || std(y) <= eps
    r = NaN;
else
    r = corr(x(:), y(:), 'Type', 'Pearson');
end
end

function n = firstContiguousTrue(value)
firstFalse = find(~value, 1, 'first');
if isempty(firstFalse)
    n = numel(value);
else
    n = firstFalse - 1;
end
end

function fig = makeFigure(OUT)
firstName = OUT.areaPair{1};
secondName = OUT.areaPair{2};
fig = figure('Color', 'w', 'Position', [80 80 1380 860]);

subplot(2, 2, 1);
errorbar(OUT.ridgeGrid, OUT.tuningMeanCorrelation, OUT.tuningSE, ...
    '-o', 'Color', [0.20 0.43 0.62], 'MarkerFaceColor', [0.20 0.43 0.62], ...
    'LineWidth', 1.5, 'MarkerSize', 5);
hold on;
plot(OUT.finalRidge, OUT.tuningMeanCorrelation( ...
    OUT.ridgeGrid == OUT.finalRidge), 'p', 'Color', [0.80 0.20 0.16], ...
    'MarkerFaceColor', [0.80 0.20 0.16], 'MarkerSize', 12);
set(gca, 'XScale', 'log');
xlabel('Ridge regularization');
ylabel('Held-out first-component r');
title('Regularization selection');
formatAxes(gca);

subplot(2, 2, 2);
component = (1:numel(OUT.crossValidatedCorrelation))';
plot(component, OUT.crossValidatedCorrelation, '-o', ...
    'Color', [0.13 0.50 0.38], 'MarkerFaceColor', [0.13 0.50 0.38], ...
    'LineWidth', 1.7);
hold on;
plot(component, OUT.componentTable.Shuffled95, '--', ...
    'Color', [0.45 0.45 0.45], 'LineWidth', 1.4);
yline(0, ':', 'Color', [0.65 0.65 0.65]);
xlabel('Canonical component');
ylabel(sprintf('Held-out %s-%s r', firstName, secondName));
legend({'Observed', 'Shuffled 95th percentile'}, 'Location', 'northeast');
title(sprintf('Shared residual dimensions (selected: %d)', ...
    OUT.numComponentsAboveShuffled95Contiguous));
formatAxes(gca);

subplot(2, 2, 3);
scatter(OUT.(['crossValidatedScore' firstName])(:, 1), ...
    OUT.(['crossValidatedScore' secondName])(:, 1), ...
    13, [0.25 0.55 0.75], ...
    'filled', 'MarkerFaceAlpha', 0.25, 'MarkerEdgeAlpha', 0.08);
hold on;
xline(0, ':', 'Color', [0.65 0.65 0.65]);
yline(0, ':', 'Color', [0.65 0.65 0.65]);
xlabel(sprintf('%s canonical score (held out)', firstName));
ylabel(sprintf('%s canonical score (held out)', secondName));
title(sprintf('First component: r = %.3f, p_{perm} = %.3g', ...
    OUT.crossValidatedCorrelation(1), OUT.componentTable.PermutationP(1)));
formatAxes(gca);

subplot(2, 2, 4);
v1Weight = OUT.(['finalCanonicalCoefficientResponseUnits' firstName])(:, 1);
v4Weight = OUT.(['finalCanonicalCoefficientResponseUnits' secondName])(:, 1);
v1Weight = v1Weight ./ norm(v1Weight);
v4Weight = v4Weight ./ norm(v4Weight);
plot(OUT.(['siteIndexGlobal' firstName]), v1Weight, '-', ...
    'Color', [0.16 0.45 0.72], 'LineWidth', 1.2);
hold on;
plot(OUT.(['siteIndexGlobal' secondName]), v4Weight, '-', ...
    'Color', [0.76 0.28 0.20], 'LineWidth', 1.2);
yline(0, ':', 'Color', [0.65 0.65 0.65]);
xlabel('Global recording site');
ylabel('Unit-norm CCA coefficient');
legend({firstName, secondName}, 'Location', 'best');
title('First canonical readout vectors');
formatAxes(gca);

sgtitle(sprintf(['Nilson %s-%s communication subspace, %g-%g ms: ' ...
    'exact-stimulus residuals, nested ridge CCA (N = %d)'], ...
    firstName, secondName, OUT.responseWindow(1), ...
    OUT.responseWindow(2), OUT.numTrials), ...
    'FontWeight', 'bold');
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 11, 'Layer', 'top');
end
