function OUT = Decoder_direction_communication_prediction_V1_V4(varargin)
%DECODER_DIRECTION_COMMUNICATION_PREDICTION_V1_V4 Fixed-readout prediction.
% Measures how source decoder directions affect held-out prediction of the
% other area's late CCA scores, using exact-stimulus response residuals.

p = inputParser;
p.addParameter('AreaPair', {'V1','V4'}, @(x) iscell(x) && ...
    (isequal(x, {'V1','V4'}) || isequal(x, {'V1','IT'}) || ...
    isequal(x, {'V4','IT'})));
p.addParameter('NumComponents', 10, @(x) isnumeric(x) && isscalar(x) && ...
    x >= 1 && x == floor(x));
p.addParameter('NumSitePermutations', 200, @(x) isnumeric(x) && ...
    isscalar(x) && x >= 0 && x == floor(x));
p.addParameter('RandomSeed', 140928, @(x) isnumeric(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
areaNames = opt.AreaPair;
firstName = areaNames{1};
secondName = areaNames{2};

cfg = config();
ccaFile = fullfile(cfg.resultsDir, ...
    sprintf('Communication_subspace_ridge_CCA_%s_%s_stimulusResidual_N.mat', ...
    firstName, secondName));
if strcmp(secondName, 'IT')
    overlapName = sprintf('Decoder_overlap_%s_IT_CCA300to500ms_N.mat', ...
        firstName);
else
    overlapName = 'Attention_color_decoder_overlap_CCA_V1_V4_stimulusResidual_N.mat';
end
overlapFile = fullfile(cfg.resultsDir, overlapName);
sourceFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
assert(isfile(ccaFile) && isfile(overlapFile) && isfile(sourceFile), ...
    'A required CCA, decoder-overlap, or response-source file is missing.');
C = load(ccaFile, 'OUT');
O = load(overlapFile, 'OUT');
S = load(sourceFile, 'OUT');
cca = C.OUT;
overlap = O.OUT;
source = S.OUT;
assert(isfile(overlap.attentionFile) && isfile(overlap.colorFile), ...
    'A fixed decoder file referenced by the overlap result is missing.');
savedAttention = load(overlap.attentionFile, 'OUT');
savedColor = load(overlap.colorFile, 'OUT');
if strcmp(secondName, 'IT')
    assert(isfile(overlap.itAttentionFile) && ...
        isfile(overlap.itColorFile), 'A fixed IT decoder file is missing.');
    savedITAttention = load(overlap.itAttentionFile, 'OUT');
    savedITColor = load(overlap.itColorFile, 'OUT');
    assert(isequal(double(savedITAttention.OUT.responseWindow), [300 500]) && ...
        isequal(double(savedITColor.OUT.responseWindow), [300 500]), ...
        'Fixed IT decoders use a different response window.');
end
assert(isequal(double(cca.responseWindow), [300 500]) && ...
    isequal(double(overlap.responseWindow), [300 500]) && ...
    isequal(double(savedAttention.OUT.responseWindow), [300 500]) && ...
    isequal(double(savedColor.OUT.responseWindow), [300 500]), ...
    'CCA and fixed decoders must use the late 300-500 ms window.');
if isfield(cca, 'areaPair')
    assert(isequal(cca.areaPair, areaNames) && ...
        isequal(overlap.areaPair, areaNames), ...
        'Saved CCA and decoder-overlap area pairs differ from the request.');
else
    assert(isequal(areaNames, {'V1','V4'}), ...
        'Legacy CCA results without areaPair are V1-V4 only.');
end
assert(opt.NumComponents <= cca.numComponentsAboveShuffled95Contiguous, ...
    'Requested components extend beyond the contiguous above-null CCA span.');
assert(isequal(double(overlap.quartet(:)), ...
    unique(double(cca.quartet(:)), 'sorted')), ...
    'Decoder and CCA quartet sets differ.');

trialIndex = double(cca.trialIndex(:));
stimulus = double(cca.stimulus(:));
quartet = double(cca.quartet(:));
nTrials = numel(trialIndex);
response = struct();
vector = struct();
for name = areaNames
    region = name{1};
    if strcmp(region, 'IT')
        itDecoder = savedITAttention.OUT.IT;
        [found, row] = ismember(trialIndex, ...
            double(itDecoder.trialIndex(:)));
        assert(all(found) && ...
            isequal(stimulus, double(itDecoder.stimulus(row))) && ...
            isequal(quartet, double(itDecoder.quartet(row))), ...
            'IT trial identities or labels differ from CCA.');
        response.IT = readITNormalizedResponses( ...
            cfg, trialIndex, cca.responseWindowSampled, ...
            double(itDecoder.siteIndexGlobal(:)));
        sourceSites = double(itDecoder.siteIndexGlobal(:));
    else
        [found, row] = ismember( ...
            trialIndex, double(source.(region).trialIndex(:)));
        assert(all(found), '%s response source lacks CCA trials.', region);
        assert(isequal(stimulus, double(source.(region).stimulus(row))) && ...
            isequal(quartet, double(source.(region).quartet(row))), ...
            '%s labels differ between response source and CCA.', region);
        response.(region) = double(source.(region).normalizedResponse(row, :));
        sourceSites = double(source.(region).siteIndexGlobal(:));
    end
    assert(isequal(sourceSites, ...
        double(cca.(['siteIndexGlobal' region])(:))) && ...
        isequal(double(overlap.(region).siteIndexGlobal(:)), ...
        double(cca.(['siteIndexGlobal' region])(:))), ...
        '%s site identities or order differ.', region);
    vector.(region).attention = ...
        double(overlap.(region).attentionVectorResponseUnits);
    vector.(region).color = ...
        double(overlap.(region).colorVectorResponseUnits);
    assert(size(response.(region), 1) == nTrials && ...
        size(vector.(region).attention, 2) == size(response.(region), 2), ...
        '%s response and decoder dimensions differ.', region);
end
assert(all(isfinite(response.(firstName)(:))) && ...
    all(isfinite(response.(secondName)(:))), ...
    'Matched population responses contain non-finite values.');
[found, quartetRow] = ismember(quartet, double(overlap.quartet(:)));
assert(all(found), 'A trial has no fixed decoder vector.');

modelNames = {'Full','NoAttention','NoColor','NoBoth', ...
    'OnlyAttention','OnlyColor','OnlyBoth'};
directionNames = {sprintf('%sto%s', firstName, secondName), ...
    sprintf('%sto%s', secondName, firstName)};
directionSource = {firstName, secondName};
directionTarget = {secondName, firstName};
nModels = numel(modelNames);
nFolds = max(double(cca.outerFold(:)));
assert(nFolds == 4 && numel(cca.outerSelectedRidge) == nFolds, ...
    'Expected the saved four-fold CCA split and training-selected ridges.');
errors = struct();
baseline = struct();
componentError = struct();
componentBaseline = struct();
nullError = struct();
siteOrder = struct();
heldOutCCAFirst = nan(nTrials, 1);
heldOutCCASecond = nan(nTrials, 1);
previousState = rng;
cleanup = onCleanup(@() rng(previousState));
rng(opt.RandomSeed, 'twister');
for direction = 1:2
    label = directionNames{direction};
    nSites = size(response.(directionSource{direction}), 2);
    orders = zeros(opt.NumSitePermutations, nSites);
    for permutation = 1:opt.NumSitePermutations
        orders(permutation, :) = randperm(nSites);
    end
    siteOrder.(label) = orders;
    errors.(label) = nan(nTrials, nModels);
    baseline.(label) = nan(nTrials, 1);
    componentError.(label) = nan(nTrials, opt.NumComponents, nModels);
    componentBaseline.(label) = nan(nTrials, opt.NumComponents);
    nullError.(label) = zeros(opt.NumSitePermutations, 3);
end

for fold = 1:nFolds
    trainRows = find(double(cca.outerFold(:)) ~= fold);
    testRows = find(double(cca.outerFold(:)) == fold);
    [xTrain, xTest, xScale] = prepareArea( ...
        response.(firstName), stimulus, trainRows, testRows);
    [yTrain, yTest, yScale] = prepareArea( ...
        response.(secondName), stimulus, trainRows, testRows);
    ridge = double(cca.outerSelectedRidge(fold));
    [A, B] = fitFoldCCA(xTrain, yTrain, ridge, opt.NumComponents);
    A = A ./ safeScale(xTrain * A);
    B = B ./ safeScale(yTrain * B);
    heldOutCCAFirst(testRows) = xTest * A(:, 1);
    heldOutCCASecond(testRows) = yTest * B(:, 1);
    foldResponse = struct();
    foldResponse.(firstName) = struct('train', xTrain, 'test', xTest, ...
        'scale', xScale, 'ccaAxis', A);
    foldResponse.(secondName) = struct('train', yTrain, 'test', yTest, ...
        'scale', yScale, 'ccaAxis', B);

    for direction = 1:2
        label = directionNames{direction};
        src = directionSource{direction};
        dst = directionTarget{direction};
        X = foldResponse.(src);
        Y = foldResponse.(dst);
        targetTrain = Y.train * Y.ccaAxis;
        targetTest = Y.test * Y.ccaAxis;
        attention = vector.(src).attention .* X.scale;
        color = vector.(src).color .* X.scale;
        [realError, targetBaseline, perComponentError, ...
            perComponentBaseline] = evaluateModels( ...
            X.train, X.test, X.ccaAxis, targetTrain, targetTest, ...
            quartetRow(trainRows), quartetRow(testRows), attention, color);
        errors.(label)(testRows, :) = realError;
        baseline.(label)(testRows) = targetBaseline;
        componentError.(label)(testRows, :, :) = perComponentError;
        componentBaseline.(label)(testRows, :) = perComponentBaseline;

        for permutation = 1:opt.NumSitePermutations
            order = siteOrder.(label)(permutation, :);
            shuffled = evaluateRemoval( ...
                X.train, X.test, X.ccaAxis, targetTrain, targetTest, ...
                quartetRow(trainRows), quartetRow(testRows), ...
                attention(:, order), color(:, order));
            nullError.(label)(permutation, :) = ...
                nullError.(label)(permutation, :) + shuffled;
        end
        fprintf('Fold %d/%d %s: %d train, %d held-out trials.\n', ...
            fold, nFolds, label, numel(trainRows), numel(testRows));
    end
end
assert(all(isfinite(heldOutCCAFirst)) && ...
    all(isfinite(heldOutCCASecond)), ...
    'A held-out CCA score was not assigned.');
reproducedCCAR = corr(heldOutCCAFirst, heldOutCCASecond);
assert(abs(reproducedCCAR - cca.crossValidatedCorrelation(1)) < 1e-6, ...
    'The training-fold CCA does not reproduce the saved first component.');

OUT = struct();
OUT.description = ['Fixed quartet-dependent decoder directions tested for ' ...
    'their contribution to held-out cross-area prediction of late CCA scores.'];
OUT.monkey = 'Mr Nilson';
OUT.areaPair = areaNames;
OUT.responseWindow = [300 500];
OUT.numComponents = opt.NumComponents;
OUT.numTrials = nTrials;
OUT.numStimuli = numel(unique(stimulus));
OUT.numQuartets = numel(unique(quartet));
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.outerFold = cca.outerFold;
OUT.reproducedCCAHeldOutFirstComponentR = reproducedCCAR;
OUT.ccaFile = ccaFile;
OUT.decoderOverlapFile = overlapFile;
OUT.sourceFile = sourceFile;
OUT.modelNames = modelNames;
OUT.numSitePermutations = opt.NumSitePermutations;
OUT.randomSeed = opt.RandomSeed;
OUT.method = ['Per outer fold, exact-stimulus means and site scales are ' ...
    'fit on training trials; CCA is refit using its saved training-selected ' ...
    'ridge. Target CCA scores are predicted by near-unregularized linear ' ...
    'regression from source CCA scores after quartet-specific decoder ' ...
    'projections (1e-8 relative numerical penalty).'];
OUT.interpretation = ['Decoder weights are fixed from the full original ' ...
    'dataset. This evaluates conditional cross-area predictive information, ' ...
    'not an independent generalization test or causal communication.'];
summaryRows = cell(2, 1);
for direction = 1:2
    label = directionNames{direction};
    sse = sum(errors.(label), 1);
    sst = sum(baseline.(label));
    rSquared = 1 - sse ./ sst;
    fullGain = sst - sse(1);
    componentSSE = reshape(sum(componentError.(label), 1), ...
        opt.NumComponents, nModels);
    componentSST = sum(componentBaseline.(label), 1)';
    componentRSquared = 1 - componentSSE ./ componentSST;
    assert(all(isfinite(componentRSquared(:))) && isfinite(fullGain), ...
        '%s prediction metrics contain non-finite values.', label);
    absoluteDropPct = 100 * (sse(2:4) - sse(1)) ./ sst;
    nullAbsoluteDropPct = 100 * (nullError.(label) - sse(1)) ./ sst;
    if opt.NumSitePermutations > 0
        permutationPAbsolute = ...
            (1 + sum(nullAbsoluteDropPct >= absoluteDropPct, 1)) ./ ...
            (opt.NumSitePermutations + 1);
    else
        permutationPAbsolute = nan(1, 3);
    end
    loss = nan(1, nModels);
    capture = nan(1, nModels);
    if fullGain > 0
        loss(2:4) = 100 * (sse(2:4) - sse(1)) ./ fullGain;
        capture(5:7) = 100 * (sst - sse(5:7)) ./ fullGain;
        nullLoss = 100 * (nullError.(label) - sse(1)) ./ fullGain;
    else
        nullLoss = nan(opt.NumSitePermutations, 3);
        fprintf(['%s full predictor has nonpositive held-out gain; ' ...
            'relative percentages are undefined.\n'], label);
    end
    if opt.NumSitePermutations > 0 && fullGain > 0
        permutationP = (1 + sum(nullLoss >= loss(2:4), 1)) ./ ...
            (opt.NumSitePermutations + 1);
    else
        permutationP = nan(1, 3);
    end
    D = struct();
    D.sourceArea = directionSource{direction};
    D.targetArea = directionTarget{direction};
    D.numSourceSites = size(response.(D.sourceArea), 2);
    D.numTargetSites = size(response.(D.targetArea), 2);
    D.baselineSSE = sst;
    D.modelSSE = sse;
    D.modelRSquared = rSquared;
    D.componentRSquared = componentRSquared;
    D.fullPredictiveGain = fullGain;
    D.absoluteDropInRSquaredPercentagePoints = absoluteDropPct;
    D.lossOfFullGainPct = loss;
    D.captureOfFullGainPct = capture;
    D.sitePermutationAbsoluteDropPercentagePoints = nullAbsoluteDropPct;
    D.sitePermutationPAbsoluteDrop = permutationPAbsolute;
    D.sitePermutationLossPct = nullLoss;
    D.sitePermutationP = permutationP;
    D.trialSquaredError = errors.(label);
    D.trialBaselineSquaredError = baseline.(label);
    D.trialComponentSquaredError = componentError.(label);
    D.trialComponentBaselineSquaredError = componentBaseline.(label);
    OUT.(label) = D;
    absoluteDropByModel = nan(1, nModels);
    absoluteDropByModel(2:4) = absoluteDropPct;
    summaryRows{direction} = table( ...
        repmat(string(label), nModels, 1), string(modelNames(:)), ...
        rSquared(:), absoluteDropByModel(:), loss(:), capture(:), ...
        'VariableNames', {'Direction','Model','HeldOutRSquared', ...
        'DropInR2PercentagePoints','LossOfFullGainPct', ...
        'CaptureOfFullGainPct'});
end
OUT.summaryTable = vertcat(summaryRows{:});

stem = sprintf(['Decoder_direction_communication_prediction_' ...
    '%s_%s_CCA300to500ms_K%d_N'], ...
    firstName, secondName, opt.NumComponents);
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
if opt.MakeFigure
    fig = makeFigure(OUT);
else
    fig = [];
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(OUT.summaryTable, OUT.summaryFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r180');
    end
    fprintf('Saved %s\nSaved %s\n', OUT.resultFile, OUT.summaryFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end
disp(OUT.summaryTable);
for direction = 1:2
    label = directionNames{direction};
    fprintf('%s site-permutation p: no attention %.3g, no color %.3g, no both %.3g\n', ...
        label, OUT.(label).sitePermutationP);
end
end

function response = readITNormalizedResponses( ...
        cfg, trialIndex, expectedSampledWindow, globalSites)
geometry = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange');
summary = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
allIT = double(geometry.RFrange(:));
assert(isequal(allIT, (769:1024)'), 'Unexpected IT channel range.');
if exist('compute_snr_per_color_region', 'file') ~= 2
    addpath(fullfile(cfg.repoRoot, 'core', 'snr'));
end
snr = compute_snr_per_color_region(summary.R, geometry.Tall_IT, allIT);
localSites = globalSites - 768;
assert(isequal(allIT(localSites), globalSites), ...
    'IT local/global site mapping is inconsistent.');
baseline = double(snr.muSpont(localSites));
responseScale = double(snr.sdSpont(localSites));
assert(all(isfinite(responseScale) & responseScale > 0), ...
    'IT decoder sites lack finite spontaneous normalization.');

dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
m1 = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
m2 = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
tb = double(m2.tb);
tb = tb(:)';
timeSamples = find(tb >= 300 & tb <= 500);
assert(~isempty(timeSamples) && ...
    isequal([tb(timeSamples(1)) tb(timeSamples(end))], ...
    double(expectedSampledWindow)), ...
    'IT sampled response window differs from the saved CCA.');
[~, nAllTrials, ~] = size(m1, 'normMUA');
assert(all(trialIndex >= 1 & trialIndex <= nAllTrials), ...
    'An IT CCA trial index is outside normMUA.');
rowByGlobalTrial = zeros(nAllTrials, 1);
rowByGlobalTrial(trialIndex) = 1:numel(trialIndex);
response = nan(numel(trialIndex), numel(globalSites));
regionSites = 769:1024;
chunkTrials = 100;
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
    response(rows, :) = normalized';
end
assert(all(isfinite(response(:))), ...
    'IT normalized responses contain non-finite values.');
end

function [trainZ, testZ, siteScale] = prepareArea( ...
        response, stimulus, trainRows, testRows)
trainResidual = nan(numel(trainRows), size(response, 2));
testResidual = nan(numel(testRows), size(response, 2));
for value = unique(stimulus([trainRows; testRows]))'
    isTrain = stimulus(trainRows) == value;
    isTest = stimulus(testRows) == value;
    assert(any(isTrain), 'Stimulus %d has no training repetitions.', value);
    stimulusMean = mean(response(trainRows(isTrain), :), 1);
    trainResidual(isTrain, :) = response(trainRows(isTrain), :) - stimulusMean;
    testResidual(isTest, :) = response(testRows(isTest), :) - stimulusMean;
end
siteMean = mean(trainResidual, 1);
siteScale = std(trainResidual, 0, 1);
siteScale(~isfinite(siteScale) | siteScale <= eps) = 1;
trainZ = (trainResidual - siteMean) ./ siteScale;
testZ = (testResidual - siteMean) ./ siteScale;
assert(all(isfinite(trainZ(:))) && all(isfinite(testZ(:))), ...
    'Prepared population responses contain non-finite values.');
end

function [A, B] = fitFoldCCA(X, Y, ridge, k)
n = size(X, 1);
Sxx = (X' * X) / (n - 1) + ridge * eye(size(X, 2));
Syy = (Y' * Y) / (n - 1) + ridge * eye(size(Y, 2));
Sxy = (X' * Y) / (n - 1);
[left, ~, right] = svd( ...
    inverseSquareRoot(Sxx) * Sxy * inverseSquareRoot(Syy), 'econ');
A = inverseSquareRoot(Sxx) * left(:, 1:k);
B = inverseSquareRoot(Syy) * right(:, 1:k);
end

function M = inverseSquareRoot(S)
S = (S + S') / 2;
[V, D] = eig(S);
eigenvalue = diag(D);
floorValue = max(max(eigenvalue) * 1e-12, eps);
M = V * diag(1 ./ sqrt(max(eigenvalue, floorValue))) * V';
M = (M + M') / 2;
end

function scale = safeScale(score)
scale = std(score, 0, 1);
scale(~isfinite(scale) | scale <= eps) = 1;
end

function [squaredError, baseline, componentSquaredError, ...
        componentBaseline] = evaluateModels( ...
        Xtrain, Xtest, A, targetTrain, targetTest, ...
        quartetTrain, quartetTest, attention, color)
fullTrain = Xtrain * A;
fullTest = Xtest * A;
[aTrain, cTrain, jointTrain] = projectionScores( ...
    Xtrain, quartetTrain, attention, color, A);
[aTest, cTest, jointTest] = projectionScores( ...
    Xtest, quartetTest, attention, color, A);
trainFeature = {fullTrain, fullTrain - aTrain, ...
    fullTrain - cTrain, fullTrain - jointTrain, ...
    aTrain, cTrain, jointTrain};
testFeature = {fullTest, fullTest - aTest, ...
    fullTest - cTest, fullTest - jointTest, ...
    aTest, cTest, jointTest};
squaredError = nan(size(Xtest, 1), numel(trainFeature));
componentSquaredError = nan( ...
    size(Xtest, 1), size(targetTest, 2), numel(trainFeature));
for model = 1:numel(trainFeature)
    prediction = predictLinear( ...
        trainFeature{model}, targetTrain, testFeature{model});
    componentSquaredError(:, :, model) = (targetTest - prediction) .^ 2;
    squaredError(:, model) = ...
        sum(componentSquaredError(:, :, model), 2);
end
componentBaseline = targetTest .^ 2;
baseline = sum(componentBaseline, 2);
end

function totalError = evaluateRemoval( ...
        Xtrain, Xtest, A, targetTrain, targetTest, ...
        quartetTrain, quartetTest, attention, color)
fullTrain = Xtrain * A;
fullTest = Xtest * A;
[aTrain, cTrain, jointTrain] = projectionScores( ...
    Xtrain, quartetTrain, attention, color, A);
[aTest, cTest, jointTest] = projectionScores( ...
    Xtest, quartetTest, attention, color, A);
removedTrain = {fullTrain - aTrain, fullTrain - cTrain, ...
    fullTrain - jointTrain};
removedTest = {fullTest - aTest, fullTest - cTest, ...
    fullTest - jointTest};
totalError = zeros(1, 3);
for model = 1:3
    prediction = predictLinear( ...
        removedTrain{model}, targetTrain, removedTest{model});
    totalError(model) = sum((targetTest(:) - prediction(:)) .^ 2);
end
end

function [attentionScore, colorScore, jointScore] = projectionScores( ...
        X, quartetRow, attention, color, A)
n = size(X, 1);
k = size(A, 2);
attentionScore = zeros(n, k);
colorScore = zeros(n, k);
jointScore = zeros(n, k);
for value = unique(quartetRow(:))'
    rows = quartetRow == value;
    wa = attention(value, :)';
    wc = color(value, :)';
    assert(norm(wa) > 0 && norm(wc) > 0, ...
        'Quartet %d has a zero fixed decoder direction.', value);
    ua = wa / norm(wa);
    uc = wc / norm(wc);
    second = uc - ua * (ua' * uc);
    if norm(second) > 1e-10
        U = [ua second / norm(second)];
    else
        U = ua;
    end
    attentionScore(rows, :) = (X(rows, :) * ua) * (ua' * A);
    colorScore(rows, :) = (X(rows, :) * uc) * (uc' * A);
    jointScore(rows, :) = (X(rows, :) * U) * (U' * A);
end
end

function prediction = predictLinear(sourceTrain, targetTrain, sourceTest)
designTrain = [ones(size(sourceTrain, 1), 1) sourceTrain];
designTest = [ones(size(sourceTest, 1), 1) sourceTest];
gram = designTrain' * designTrain;
penalty = 1e-8 * max(trace(gram), 1) / size(gram, 1);
gram(2:end, 2:end) = gram(2:end, 2:end) + ...
    penalty * eye(size(gram, 1) - 1);
coefficient = gram \ (designTrain' * targetTrain);
prediction = designTest * coefficient;
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [80 80 1450 780], ...
    'Visible', 'off');
labels = {'Full','No A','No C','No A/C','Only A','Only C','Only A/C'};
directions = {sprintf('%sto%s', OUT.areaPair{1}, OUT.areaPair{2}), ...
    sprintf('%sto%s', OUT.areaPair{2}, OUT.areaPair{1})};
for direction = 1:2
    D = OUT.(directions{direction});
    subplot(2, 2, direction);
    bar(D.modelRSquared, 'FaceColor', [0.25 0.48 0.62]);
    hold on;
    yline(0, ':', 'Color', [0.45 0.45 0.45]);
    ylabel('Held-out multivariate R^2');
    title(sprintf('%s -> %s: fixed CCA target', ...
        D.sourceArea, D.targetArea));
    set(gca, 'XTick', 1:7, 'XTickLabel', labels);
    xtickangle(30);
    grid on;

    subplot(2, 2, direction + 2);
    if D.fullPredictiveGain > 0
        observed = D.lossOfFullGainPct(2:4);
        shuffled = D.sitePermutationLossPct;
        ylabel('Loss of full predictive gain (%)');
    else
        observed = D.absoluteDropInRSquaredPercentagePoints;
        shuffled = D.sitePermutationAbsoluteDropPercentagePoints;
        ylabel('Drop in held-out R^2 (percentage points)');
    end
    bar(observed, 'FaceColor', [0.76 0.29 0.22]);
    hold on;
    if OUT.numSitePermutations > 0
        plot(1:3, median(shuffled, 1), 'ko', ...
            'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerSize', 7);
    end
    yline(0, ':', 'Color', [0.45 0.45 0.45]);
    title(sprintf('%s -> %s: real bars, shuffled site dots', ...
        D.sourceArea, D.targetArea));
    set(gca, 'XTick', 1:3, 'XTickLabel', {'No A','No C','No A/C'});
    grid on;
end
sgtitle(sprintf(['Nilson %s-%s late communication prediction: ' ...
    '%d fixed CCA dimensions, %d matched trials'], ...
    OUT.areaPair{1}, OUT.areaPair{2}, OUT.numComponents, OUT.numTrials), ...
    'FontWeight', 'bold');
end
