function OUT = Communication_subspace_ridge_GCCA_V1_V4_IT_N(varargin)
%COMMUNICATION_SUBSPACE_RIDGE_GCCA_V1_V4_IT_N Three-area residual GCCA.
%
% Fits ridge MAXVAR-GCCA to exact-stimulus residual activity shared across
% V1, V4, and functionally included IT sites. Nested cross-validation uses
% the weakest of the three pairwise held-out correlations to select ridge.
% Fixed attention and color decoders are then projected into the first K
% full-data GCCA dimensions in each area.

p = inputParser;
p.addParameter('ResponseWindow', [300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && x(1) < x(2));
p.addParameter('NumDimensions', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('MaxComponents', 30, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('RidgeGrid', logspace(-3, 2, 9), ...
    @(x) isnumeric(x) && isvector(x) && all(isfinite(x)) && all(x > 0));
p.addParameter('NumOuterFolds', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumInnerFolds', 3, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumGCCAPermutations', 100, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
p.addParameter('NumDecoderPermutations', 2000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
p.addParameter('RandomSeed', 220926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
opt.RidgeGrid = unique(double(opt.RidgeGrid(:)'));
opt.ResponseWindow = double(opt.ResponseWindow);
assert(isequal(opt.ResponseWindow, [300 500]), ...
    'This saved-residual implementation currently supports 300-500 ms only.');

cfg = config();
pairV1V4File = fullfile(cfg.resultsDir, ...
    'Communication_subspace_ridge_CCA_V1_V4_stimulusResidual_N.mat');
pairV1ITFile = fullfile(cfg.resultsDir, ...
    ['Communication_subspace_ridge_CCA_V1_IT_stimulusResidual_' ...
    'ITfunctional_N.mat']);
decoderV1V4File = fullfile(cfg.resultsDir, ...
    'Attention_color_decoder_overlap_CCA_V1_V4_stimulusResidual_N.mat');
decoderV1ITFile = fullfile(cfg.resultsDir, ...
    'Decoder_overlap_V1_IT_CCA300to500ms_ITfunctional_N.mat');
requiredFiles = {pairV1V4File, pairV1ITFile, ...
    decoderV1V4File, decoderV1ITFile};
for fileIdx = 1:numel(requiredFiles)
    assert(isfile(requiredFiles{fileIdx}), 'Missing input %s.', ...
        requiredFiles{fileIdx});
end

P14 = load(pairV1V4File, 'OUT');
P1I = load(pairV1ITFile, 'OUT');
D14 = load(decoderV1V4File, 'OUT');
D1I = load(decoderV1ITFile, 'OUT');
P14 = P14.OUT;
P1I = P1I.OUT;
D14 = D14.OUT;
D1I = D1I.OUT;

[trialIndex, row14, row1I] = intersect(double(P14.trialIndex(:)), ...
    double(P1I.trialIndex(:)), 'stable');
assert(numel(trialIndex) == 1563, ...
    'Expected 1563 trials common to all three areas, found %d.', ...
    numel(trialIndex));
stimulus = double(P14.stimulus(row14));
quartetByTrial = double(P14.quartet(row14));
assert(isequal(stimulus, double(P1I.stimulus(row1I))) && ...
    isequal(quartetByTrial, double(P1I.quartet(row1I))), ...
    'Stimulus or quartet labels differ on common trials.');

areaNames = {'V1','V4','IT'};
response = cell(1, 3);
response{1} = double(P14.fullDataResidualV1(row14, :));
response{2} = double(P14.fullDataResidualV4(row14, :));
response{3} = double(P1I.fullDataResidualIT(row1I, :));
siteIndex = {double(P14.siteIndexGlobalV1(:)), ...
    double(P14.siteIndexGlobalV4(:)), double(P1I.siteIndexGlobalIT(:))};
for areaIdx = 1:3
    assert(all(isfinite(response{areaIdx}(:))), ...
        '%s responses contain non-finite values.', areaNames{areaIdx});
    assert(size(response{areaIdx}, 2) == numel(siteIndex{areaIdx}), ...
        '%s response width and site count differ.', areaNames{areaIdx});
end

nTrials = numel(trialIndex);
nComponents = min([opt.MaxComponents, cellfun(@(x) size(x, 2), response)]);
assert(opt.NumDimensions <= nComponents, ...
    'NumDimensions exceeds the number of GCCA components.');
fprintf(['Ridge GCCA V1-V4-IT: %d trials, %d stimuli, %d quartets; ' ...
    '%d V1, %d V4, %d IT sites.\n'], nTrials, numel(unique(stimulus)), ...
    numel(unique(quartetByTrial)), size(response{1}, 2), ...
    size(response{2}, 2), size(response{3}, 2));

outerFold = stimulusBalancedFolds(stimulus, opt.NumOuterFolds, ...
    opt.RandomSeed);
outerSelectedRidge = nan(opt.NumOuterFolds, 1);
outerScore = cell(1, 3);
for areaIdx = 1:3
    outerScore{areaIdx} = nan(nTrials, nComponents);
end
foldData = cell(opt.NumOuterFolds, 1);
directionalSSE = zeros(3, 3);
directionalSST = zeros(3, 3);
directionalFoldR2 = nan(opt.NumOuterFolds, 3, 3);

for outer = 1:opt.NumOuterFolds
    isTest = outerFold == outer;
    isTrain = ~isTest;
    trainRows = find(isTrain);
    innerFold = stimulusBalancedFolds(stimulus(isTrain), ...
        opt.NumInnerFolds, opt.RandomSeed + 100 * outer);
    innerMinimumCorrelation = nan(numel(opt.RidgeGrid), opt.NumInnerFolds);
    for inner = 1:opt.NumInnerFolds
        innerTestRows = trainRows(innerFold == inner);
        innerTrainRows = trainRows(innerFold ~= inner);
        D = prepareFold(response, stimulus, innerTrainRows, innerTestRows);
        for ridgeIdx = 1:numel(opt.RidgeGrid)
            coefficient = fitRidgeGCCA(D.train, ...
                opt.RidgeGrid(ridgeIdx), 1);
            score = standardizedScores(D.train, D.test, coefficient);
            pairwise = pairwiseCorrelations(score);
            innerMinimumCorrelation(ridgeIdx, inner) = min(pairwise(1, :));
        end
    end
    meanInner = mean(innerMinimumCorrelation, 2, 'omitnan');
    seInner = std(innerMinimumCorrelation, 0, 2, 'omitnan') ./ ...
        sqrt(sum(isfinite(innerMinimumCorrelation), 2));
    selectedIdx = selectOneSERidge(meanInner, seInner, opt.RidgeGrid);
    outerSelectedRidge(outer) = opt.RidgeGrid(selectedIdx);

    D = prepareFold(response, stimulus, find(isTrain), find(isTest));
    coefficient = fitRidgeGCCA(D.train, ...
        outerSelectedRidge(outer), nComponents);
    foldScore = standardizedScores(D.train, D.test, coefficient);
    for areaIdx = 1:3
        outerScore{areaIdx}(isTest, :) = foldScore{areaIdx};
    end
    for sourceIdx = 1:3
        trainSourceScore = D.train{sourceIdx} * ...
            coefficient{sourceIdx}(:, 1:opt.NumDimensions);
        testSourceScore = D.test{sourceIdx} * ...
            coefficient{sourceIdx}(:, 1:opt.NumDimensions);
        trainDesign = [ones(size(trainSourceScore, 1), 1), trainSourceScore];
        testDesign = [ones(size(testSourceScore, 1), 1), testSourceScore];
        for targetIdx = 1:3
            if sourceIdx == targetIdx
                continue;
            end
            predictionCoefficient = trainDesign \ D.train{targetIdx};
            prediction = testDesign * predictionCoefficient;
            errorValue = D.test{targetIdx} - prediction;
            sse = sum(errorValue(:).^2);
            sst = sum(D.test{targetIdx}(:).^2);
            directionalSSE(targetIdx, sourceIdx) = ...
                directionalSSE(targetIdx, sourceIdx) + sse;
            directionalSST(targetIdx, sourceIdx) = ...
                directionalSST(targetIdx, sourceIdx) + sst;
            directionalFoldR2(outer, targetIdx, sourceIdx) = 1 - sse / sst;
        end
    end
    D.ridge = outerSelectedRidge(outer);
    foldData{outer} = D;
    firstPair = pairwiseCorrelations(foldScore);
    fprintf(['  outer fold %d/%d: ridge %.4g, first-component ' ...
        'r = [%.3f %.3f %.3f], min %.3f\n'], outer, ...
        opt.NumOuterFolds, outerSelectedRidge(outer), firstPair(1, 1), ...
        firstPair(1, 2), firstPair(1, 3), min(firstPair(1, :)));
end

for areaIdx = 1:3
    assert(all(isfinite(outerScore{areaIdx}(:))), ...
        'Held-out %s scores contain non-finite values.', areaNames{areaIdx});
end
crossValidatedPairwiseCorrelation = pairwiseCorrelations(outerScore);
crossValidatedMeanCorrelation = mean(crossValidatedPairwiseCorrelation, 2);
crossValidatedMinimumCorrelation = min( ...
    crossValidatedPairwiseCorrelation, [], 2);
directionalR2 = 1 - directionalSSE ./ directionalSST;
directionalR2(eye(3) == 1) = nan;

[tuningMean, tuningSE, tuningByFold] = tuneRidgeOnFullData( ...
    response, stimulus, outerFold, opt.RidgeGrid);
finalRidgeIndex = selectOneSERidge(tuningMean, tuningSE, opt.RidgeGrid);
finalRidge = opt.RidgeGrid(finalRidgeIndex);

fullResidual = cell(1, 3);
fullStandardized = cell(1, 3);
fullMean = cell(1, 3);
fullScale = cell(1, 3);
for areaIdx = 1:3
    [fullResidual{areaIdx}, ~] = residualizeByTrainingStimulus( ...
        response{areaIdx}, stimulus, true(nTrials, 1), true(nTrials, 1));
    [fullStandardized{areaIdx}, fullMean{areaIdx}, ...
        fullScale{areaIdx}] = standardizeTraining(fullResidual{areaIdx});
end
[finalCoefficientStandardized, finalEigenvalue] = fitRidgeGCCA( ...
    fullStandardized, finalRidge, nComponents);
finalCoefficientResponseUnits = cell(1, 3);
for areaIdx = 1:3
    finalCoefficientResponseUnits{areaIdx} = ...
        finalCoefficientStandardized{areaIdx} ./ fullScale{areaIdx}(:);
end

[nullPairwise, nullMinimum] = permutationNull(foldData, nTrials, ...
    nComponents, opt.NumGCCAPermutations, opt.RandomSeed + 50000);
if isempty(nullMinimum)
    nullMinimum95 = nan(nComponents, 1);
    permutationPMinimum = nan(nComponents, 1);
else
    nullMinimum95 = prctile(nullMinimum, 95, 2);
    permutationPMinimum = (1 + sum(nullMinimum >= ...
        crossValidatedMinimumCorrelation, 2)) ./ ...
        (opt.NumGCCAPermutations + 1);
end
isAboveNull95 = crossValidatedMinimumCorrelation > nullMinimum95;
nReliableComponents = firstContiguousTrue(isAboveNull95);

decoderSource = {D14.V1, D14.V4, D1I.IT};
decoderOverlap = struct();
for areaIdx = 1:3
    decoderOverlap.(areaNames{areaIdx}) = analyzeDecoderOverlap( ...
        areaNames{areaIdx}, decoderSource{areaIdx}, ...
        finalCoefficientStandardized{areaIdx}, fullScale{areaIdx}, ...
        siteIndex{areaIdx}, opt.NumDimensions, ...
        opt.NumDecoderPermutations, opt.RandomSeed + 1000 * areaIdx);
end

component = (1:nComponents)';
componentTable = table(component, ...
    crossValidatedPairwiseCorrelation(:, 1), ...
    crossValidatedPairwiseCorrelation(:, 2), ...
    crossValidatedPairwiseCorrelation(:, 3), ...
    crossValidatedMeanCorrelation, crossValidatedMinimumCorrelation, ...
    nullMinimum95, permutationPMinimum, isAboveNull95, ...
    'VariableNames', {'Component','V1V4R','V1ITR','V4ITR','MeanR', ...
    'MinimumR','ShuffledMinimum95','PermutationPMinimum', ...
    'AboveShuffledMinimum95'});
decoderTable = makeDecoderTable(decoderOverlap, areaNames);
directionalVarianceTable = makeDirectionalVarianceTable( ...
    directionalR2, directionalFoldR2, areaNames);

OUT = struct();
OUT.description = ['Nested cross-validated ridge MAXVAR-GCCA of V1, V4, ' ...
    'and functional-IT trial-to-trial residual population activity.'];
OUT.monkey = 'Mr Nilson';
OUT.areaNames = areaNames;
OUT.responseWindow = opt.ResponseWindow;
OUT.numDimensionsForDecoderOverlap = opt.NumDimensions;
OUT.method = ['Ridge MAXVAR-GCCA via SVD of concatenated ridge-whitened ' ...
    'area matrices.'];
OUT.ridgeSelection = ['One-standard-error rule applied to the weakest of ' ...
    'the three held-out first-component pairwise correlations.'];
OUT.validation = ['A component is called three-area reliable only when ' ...
    'its weakest held-out pairwise correlation exceeds the pointwise ' ...
    '95th percentile after independently permuting V4 and IT trial rows.'];
OUT.residualization = ['Exact-stimulus means, site means, and site scales ' ...
    'are estimated from training trials in every cross-validation split.'];
OUT.decoderOverlapDefinition = ['Squared projection of a quartet-specific ' ...
    'decoder vector onto the first K orthonormal GCCA coefficient vectors, ' ...
    'divided by total decoder squared length in GCCA-standardized units.'];
OUT.directionalVarianceDefinition = ['Cross-validated fraction of all ' ...
    'standardized target-area residual sum of squares predicted by a ' ...
    'linear regression from the first K source-area GCCA scores. GCCA ' ...
    'directions and regression coefficients are fitted on training trials; ' ...
    'only source-area activity is used to predict held-out target activity.'];
OUT.pairV1V4File = pairV1V4File;
OUT.pairV1ITFile = pairV1ITFile;
OUT.decoderV1V4File = decoderV1V4File;
OUT.decoderV1ITFile = decoderV1ITFile;
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartetByTrial;
OUT.numTrials = nTrials;
OUT.numStimuli = numel(unique(stimulus));
OUT.numQuartets = numel(unique(quartetByTrial));
OUT.ridgeGrid = opt.RidgeGrid;
OUT.outerFold = outerFold;
OUT.outerSelectedRidge = outerSelectedRidge;
OUT.tuningMinimumCorrelationByFold = tuningByFold;
OUT.tuningMeanMinimumCorrelation = tuningMean;
OUT.tuningSE = tuningSE;
OUT.finalRidge = finalRidge;
OUT.finalGCCAEigenvalue = finalEigenvalue;
OUT.crossValidatedPairwiseCorrelation = crossValidatedPairwiseCorrelation;
OUT.crossValidatedMeanCorrelation = crossValidatedMeanCorrelation;
OUT.crossValidatedMinimumCorrelation = crossValidatedMinimumCorrelation;
OUT.nullPairwiseCorrelation = nullPairwise;
OUT.nullMinimumCorrelation = nullMinimum;
OUT.componentTable = componentTable;
OUT.numReliableComponentsContiguous = nReliableComponents;
OUT.decoderOverlap = decoderOverlap;
OUT.decoderTable = decoderTable;
OUT.directionalPredictionR2 = directionalR2;
OUT.directionalFoldR2 = directionalFoldR2;
OUT.directionalVarianceTable = directionalVarianceTable;
OUT.numGCCAPermutations = opt.NumGCCAPermutations;
OUT.numDecoderPermutations = opt.NumDecoderPermutations;
OUT.randomSeed = opt.RandomSeed;
for areaIdx = 1:3
    name = areaNames{areaIdx};
    OUT.(['numSites' name]) = numel(siteIndex{areaIdx});
    OUT.(['siteIndexGlobal' name]) = siteIndex{areaIdx};
    OUT.(['crossValidatedScore' name]) = outerScore{areaIdx};
    OUT.(['fullDataResidual' name]) = fullResidual{areaIdx};
    OUT.(['fullDataStandardizationMean' name]) = fullMean{areaIdx};
    OUT.(['fullDataStandardizationScale' name]) = fullScale{areaIdx};
    OUT.(['finalGCCACoefficientStandardized' name]) = ...
        finalCoefficientStandardized{areaIdx};
    OUT.(['finalGCCACoefficientResponseUnits' name]) = ...
        finalCoefficientResponseUnits{areaIdx};
end

stem = sprintf('Communication_subspace_ridge_GCCA_V1_V4_IT_%dto%dms_K%d_N', ...
    opt.ResponseWindow(1), opt.ResponseWindow(2), opt.NumDimensions);
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.componentFile = fullfile(cfg.resultsDir, [stem '_components.csv']);
OUT.decoderFile = fullfile(cfg.resultsDir, [stem '_decoder_overlap.csv']);
OUT.directionalVarianceFile = fullfile(cfg.resultsDir, ...
    [stem '_directional_variance.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
OUT.directionalFigureFile = fullfile(cfg.resultsDir, ...
    [stem '_directional_variance.png']);
OUT.directionalFigurePdf = fullfile(cfg.resultsDir, ...
    [stem '_directional_variance.pdf']);

fig = [];
directionalFig = [];
if opt.MakeFigure
    fig = makeFigure(OUT);
    directionalFig = makeDirectionalFigure(OUT);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(componentTable, OUT.componentFile);
    writetable(decoderTable, OUT.decoderFile);
    writetable(directionalVarianceTable, OUT.directionalVarianceFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r220');
        set(fig, 'PaperUnits', 'inches', 'PaperOrientation', 'landscape', ...
            'PaperSize', [15 9], 'PaperPosition', [0 0 15 9]);
        print(fig, OUT.figurePdf, '-dpdf', '-painters');
    end
    if ~isempty(directionalFig)
        print(directionalFig, OUT.directionalFigureFile, '-dpng', '-r220');
        set(directionalFig, 'PaperUnits', 'inches', ...
            'PaperOrientation', 'landscape', 'PaperSize', [10 7], ...
            'PaperPosition', [0 0 10 7]);
        print(directionalFig, OUT.directionalFigurePdf, '-dpdf', '-painters');
    end
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s\n', OUT.componentFile);
    fprintf('Saved %s\n', OUT.decoderFile);
    fprintf('Saved %s\n', OUT.directionalVarianceFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
        fprintf('Saved %s\n', OUT.figurePdf);
    end
    if ~isempty(directionalFig)
        fprintf('Saved %s\n', OUT.directionalFigureFile);
        fprintf('Saved %s\n', OUT.directionalFigurePdf);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end
if ~isempty(directionalFig)
    OUT.directionalFigure = directionalFig;
end

fprintf('\nThree-area ridge GCCA\n');
fprintf('  final ridge: %.4g\n', finalRidge);
fprintf('  contiguous components with all three pairs above null: %d\n', ...
    nReliableComponents);
for areaIdx = 1:3
    R = decoderOverlap.(areaNames{areaIdx});
    fprintf(['  %s decoder overlap: attention %.4f, color %.4f, ' ...
        'paired p %.4g, site-shuffle difference p %.4g\n'], ...
        areaNames{areaIdx}, R.medianAttention, R.medianColor, ...
        R.signrankPAttentionGreaterColor, R.permutationPDifference);
end
fprintf('\nCross-validated directional population variance explained\n');
disp(directionalVarianceTable);
end

function D = prepareFold(response, stimulus, trainRows, testRows)
nTrials = size(response{1}, 1);
trainMask = false(nTrials, 1);
testMask = false(nTrials, 1);
trainMask(trainRows) = true;
testMask(testRows) = true;
D.train = cell(1, 3);
D.test = cell(1, 3);
for areaIdx = 1:3
    [trainResidual, testResidual] = residualizeByTrainingStimulus( ...
        response{areaIdx}, stimulus, trainMask, testMask);
    [D.train{areaIdx}, ~, scale, D.test{areaIdx}] = ...
        standardizeTraining(trainResidual, testResidual);
    assert(all(scale > 0), 'Training fold contains a constant site.');
end
D.trainRows = trainRows(:);
D.testRows = testRows(:);
end

function [coefficient, eigenvalue] = fitRidgeGCCA(response, ridge, nComponents)
[coefficient, eigenvalue] = fit_capsule_ridge_gcca(response, ridge, nComponents);
end

function score = standardizedScores(train, test, coefficient)
score = cell(1, 3);
for areaIdx = 1:3
    trainScore = train{areaIdx} * coefficient{areaIdx};
    scale = std(trainScore, 0, 1);
    scale(~isfinite(scale) | scale <= eps) = 1;
    score{areaIdx} = (test{areaIdx} * coefficient{areaIdx}) ./ scale;
end
end

function correlation = pairwiseCorrelations(score)
nComponents = size(score{1}, 2);
correlation = nan(nComponents, 3);
pair = [1 2; 1 3; 2 3];
for component = 1:nComponents
    for pairIdx = 1:3
        correlation(component, pairIdx) = safeCorrelation( ...
            score{pair(pairIdx, 1)}(:, component), ...
            score{pair(pairIdx, 2)}(:, component));
    end
end
end

function [meanMinimum, seMinimum, byFold] = tuneRidgeOnFullData( ...
        response, stimulus, fold, ridgeGrid)
nFolds = max(fold);
byFold = nan(numel(ridgeGrid), nFolds);
for foldIdx = 1:nFolds
    isTest = fold == foldIdx;
    D = prepareFold(response, stimulus, find(~isTest), find(isTest));
    for ridgeIdx = 1:numel(ridgeGrid)
        coefficient = fitRidgeGCCA(D.train, ridgeGrid(ridgeIdx), 1);
        score = standardizedScores(D.train, D.test, coefficient);
        pairwise = pairwiseCorrelations(score);
        byFold(ridgeIdx, foldIdx) = min(pairwise(1, :));
    end
end
meanMinimum = mean(byFold, 2, 'omitnan');
seMinimum = std(byFold, 0, 2, 'omitnan') ./ ...
    sqrt(sum(isfinite(byFold), 2));
end

function [nullPairwise, nullMinimum] = permutationNull( ...
        foldData, nTrials, nComponents, nPermutations, seed)
if nPermutations == 0
    nullPairwise = zeros(nComponents, 3, 0);
    nullMinimum = zeros(nComponents, 0);
    return;
end
previousState = rng;
cleanup = onCleanup(@() rng(previousState));
rng(seed, 'twister');
nullPairwise = nan(nComponents, 3, nPermutations);
nullMinimum = nan(nComponents, nPermutations);
for permutation = 1:nPermutations
    allScore = cell(1, 3);
    for areaIdx = 1:3
        allScore{areaIdx} = nan(nTrials, nComponents);
    end
    for foldIdx = 1:numel(foldData)
        D = foldData{foldIdx};
        shuffledTrain = D.train;
        shuffledTest = D.test;
        for areaIdx = 2:3
            shuffledTrain{areaIdx} = shuffledTrain{areaIdx}( ...
                randperm(size(shuffledTrain{areaIdx}, 1)), :);
            shuffledTest{areaIdx} = shuffledTest{areaIdx}( ...
                randperm(size(shuffledTest{areaIdx}, 1)), :);
        end
        coefficient = fitRidgeGCCA(shuffledTrain, D.ridge, nComponents);
        foldScore = standardizedScores(shuffledTrain, shuffledTest, coefficient);
        for areaIdx = 1:3
            allScore{areaIdx}(D.testRows, :) = foldScore{areaIdx};
        end
    end
    pairwise = pairwiseCorrelations(allScore);
    nullPairwise(:, :, permutation) = pairwise;
    nullMinimum(:, permutation) = min(pairwise, [], 2);
    if mod(permutation, 10) == 0 || permutation == nPermutations
        fprintf('  GCCA permutation %d/%d\n', permutation, nPermutations);
    end
end
end

function R = analyzeDecoderOverlap(name, decoder, coefficient, scale, ...
        siteIndex, nDimensions, nPermutations, seed)
assert(isequal(double(decoder.siteIndexGlobal(:)), siteIndex(:)), ...
    '%s decoder and GCCA site identities/order differ.', name);
[basis, ~] = qr(double(coefficient(:, 1:nDimensions)), 0);
attention = double(decoder.attentionVectorResponseUnits) .* scale(:)';
color = double(decoder.colorVectorResponseUnits) .* scale(:)';
attentionOverlap = projectionFraction(attention, basis);
colorOverlap = projectionFraction(color, basis);
valid = isfinite(attentionOverlap) & isfinite(colorOverlap);
assert(any(valid), 'No valid %s decoder vectors.', name);
[pairedP, ~, pairedStats] = signrank(attentionOverlap(valid), ...
    colorOverlap(valid), 'tail', 'right');

rng(seed, 'twister');
nullAttention = nan(nPermutations, 1);
nullColor = nan(nPermutations, 1);
nullDifference = nan(nPermutations, 1);
for permutation = 1:nPermutations
    order = randperm(numel(siteIndex));
    shuffledAttention = projectionFraction(attention(:, order), basis);
    shuffledColor = projectionFraction(color(:, order), basis);
    nullAttention(permutation) = median(shuffledAttention(valid));
    nullColor(permutation) = median(shuffledColor(valid));
    nullDifference(permutation) = median( ...
        shuffledAttention(valid) - shuffledColor(valid));
end

R = struct();
R.area = name;
R.quartet = double(decoder.quartet(:));
R.numSites = numel(siteIndex);
R.basis = basis;
R.attentionOverlap = attentionOverlap;
R.colorOverlap = colorOverlap;
R.valid = valid;
R.medianAttention = median(attentionOverlap(valid));
R.medianColor = median(colorOverlap(valid));
R.medianDifference = median(attentionOverlap(valid) - colorOverlap(valid));
R.signrankPAttentionGreaterColor = pairedP;
R.signrankStatistic = pairedStats.signedrank;
R.nullAttentionMedian = nullAttention;
R.nullColorMedian = nullColor;
R.nullDifferenceMedian = nullDifference;
R.permutationPAttention = permutationP(R.medianAttention, nullAttention);
R.permutationPColor = permutationP(R.medianColor, nullColor);
R.permutationPDifference = permutationP(R.medianDifference, nullDifference);
end

function value = projectionFraction(vector, basis)
denominator = sum(vector.^2, 2);
value = sum((vector * basis).^2, 2) ./ denominator;
value(denominator <= eps) = nan;
end

function tableOut = makeDecoderTable(overlap, areaNames)
area = areaNames(:);
medianAttention = nan(3, 1);
medianColor = nan(3, 1);
medianDifference = nan(3, 1);
pairedP = nan(3, 1);
siteShuffleDifferenceP = nan(3, 1);
for areaIdx = 1:3
    R = overlap.(areaNames{areaIdx});
    medianAttention(areaIdx) = R.medianAttention;
    medianColor(areaIdx) = R.medianColor;
    medianDifference(areaIdx) = R.medianDifference;
    pairedP(areaIdx) = R.signrankPAttentionGreaterColor;
    siteShuffleDifferenceP(areaIdx) = R.permutationPDifference;
end
tableOut = table(area, medianAttention, medianColor, medianDifference, ...
    pairedP, siteShuffleDifferenceP);
end

function tableOut = makeDirectionalVarianceTable(r2, foldR2, areaNames)
direction = [1 2; 2 1; 1 3; 3 1; 2 3; 3 2];
nDirection = size(direction, 1);
sourceArea = cell(nDirection, 1);
targetArea = cell(nDirection, 1);
pooledR2 = nan(nDirection, 1);
meanFoldR2 = nan(nDirection, 1);
semFoldR2 = nan(nDirection, 1);
for row = 1:nDirection
    sourceIdx = direction(row, 1);
    targetIdx = direction(row, 2);
    sourceArea{row} = areaNames{sourceIdx};
    targetArea{row} = areaNames{targetIdx};
    pooledR2(row) = r2(targetIdx, sourceIdx);
    value = foldR2(:, targetIdx, sourceIdx);
    meanFoldR2(row) = mean(value, 'omitnan');
    semFoldR2(row) = std(value, 0, 'omitnan') / sqrt(nnz(isfinite(value)));
end
tableOut = table(sourceArea, targetArea, pooledR2, meanFoldR2, semFoldR2);
end

function pValue = permutationP(observed, nullValue)
nullValue = nullValue(isfinite(nullValue));
if isempty(nullValue)
    pValue = nan;
else
    pValue = (1 + sum(nullValue >= observed)) / (numel(nullValue) + 1);
end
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
        'Stimulus %d occurs in test but not training trials.', value);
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
end

function selectedIdx = selectOneSERidge(meanValue, se, ridgeGrid)
[bestValue, bestIdx] = max(meanValue);
assert(isfinite(bestValue), 'No finite ridge-CV objective.');
threshold = bestValue - se(bestIdx);
candidate = find(meanValue >= threshold);
[~, mostRegularized] = max(ridgeGrid(candidate));
selectedIdx = candidate(mostRegularized);
end

function r = safeCorrelation(x, y)
if std(x) <= eps || std(y) <= eps
    r = nan;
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
attentionColor = [0.82 0.20 0.12];
colorColor = [0.93 0.62 0.08];
pairColor = [0.15 0.43 0.70; 0.16 0.58 0.36; 0.55 0.32 0.68];
areaNames = OUT.areaNames;

fig = figure('Color', 'w', 'Position', [60 60 1450 850]);
layout = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

nexttile(layout, 1, [1 2]);
component = (1:numel(OUT.crossValidatedMeanCorrelation))';
hold on;
for pairIdx = 1:3
    plot(component, OUT.crossValidatedPairwiseCorrelation(:, pairIdx), ...
        '-o', 'Color', pairColor(pairIdx, :), 'LineWidth', 1.7, ...
        'MarkerSize', 4, 'MarkerFaceColor', pairColor(pairIdx, :));
end
plot(component, OUT.crossValidatedMinimumCorrelation, '-k', 'LineWidth', 2.2);
plot(component, OUT.componentTable.ShuffledMinimum95, '--', ...
    'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
yline(0, ':', 'Color', [0.65 0.65 0.65]);
xlabel('GCCA component');
ylabel('Held-out correlation');
title(sprintf(['A  Held-out three-area agreement ' ...
    '(contiguous reliable components: %d)'], ...
    OUT.numReliableComponentsContiguous));
legend({'V1-V4','V1-IT','V4-IT','Weakest pair','Shuffled weakest-pair 95%'}, ...
    'Location', 'northeast', 'Box', 'off');
grid on;

nexttile(layout, 3);
firstScores = [OUT.crossValidatedScoreV1(:, 1), ...
    OUT.crossValidatedScoreV4(:, 1), OUT.crossValidatedScoreIT(:, 1)];
scoreCorrelation = corr(firstScores);
imagesc(scoreCorrelation, [-1 1]);
axis square;
set(gca, 'XTick', 1:3, 'XTickLabel', areaNames, ...
    'YTick', 1:3, 'YTickLabel', areaNames);
for row = 1:3
    for column = 1:3
        text(column, row, sprintf('%.2f', scoreCorrelation(row, column)), ...
            'HorizontalAlignment', 'center', 'FontWeight', 'bold', ...
            'Color', contrastColor(scoreCorrelation(row, column)));
    end
end
colormap(gca, parula(256));
colorbar;
title('B  First held-out GCCA component');

for areaIdx = 1:3
    nexttile(layout, 3 + areaIdx);
    R = OUT.decoderOverlap.(areaNames{areaIdx});
    pairedDistribution(gca, 100 * R.attentionOverlap, ...
        100 * R.colorOverlap, R.valid, attentionColor, colorColor);
    ylabel('Decoder overlap with GCCA space (%)');
    title(sprintf('%s: attention %.1f%%, color %.1f%%, p = %s', ...
        areaNames{areaIdx}, 100 * R.medianAttention, ...
        100 * R.medianColor, formatP(R.signrankPAttentionGreaterColor)));
end

set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
set(findall(fig, '-property', 'FontSize'), 'FontSize', 10.5);
axesHandles = findall(fig, 'Type', 'axes');
for axesIndex = 1:numel(axesHandles)
    if isprop(axesHandles(axesIndex), 'Toolbar') && ...
            ~isempty(axesHandles(axesIndex).Toolbar)
        axesHandles(axesIndex).Toolbar.Visible = 'off';
    end
end
sgtitle(layout, sprintf( ...
    'V1-V4-IT ridge GCCA, %d-%d ms: first %d dimensions and decoder overlap', ...
    OUT.responseWindow(1), OUT.responseWindow(2), ...
    OUT.numDimensionsForDecoderOverlap), ...
    'FontWeight', 'bold', 'FontSize', 15);
end

function fig = makeDirectionalFigure(OUT)
value = 100 * OUT.directionalPredictionR2;
finiteValue = value(isfinite(value));
colorMinimum = min(0, min(finiteValue));
colorMaximum = max(finiteValue);
if colorMaximum <= colorMinimum
    colorMaximum = colorMinimum + 1;
end

fig = figure('Color', 'w', 'Position', [100 100 900 650]);
ax = axes(fig);
imageHandle = imagesc(ax, value, [colorMinimum colorMaximum]);
set(imageHandle, 'AlphaData', isfinite(value));
set(ax, 'Color', [0.86 0.87 0.88], 'XTick', 1:3, ...
    'XTickLabel', OUT.areaNames, 'YTick', 1:3, ...
    'YTickLabel', OUT.areaNames, 'FontSize', 13, 'Layer', 'top');
axis(ax, 'square');
xlabel(ax, 'Source area');
ylabel(ax, 'Target area');
colormap(ax, parula(256));
c = colorbar(ax);
c.Label.String = 'Held-out total residual variance explained (%)';
for targetIdx = 1:3
    for sourceIdx = 1:3
        if sourceIdx == targetIdx
            label = '-';
            textColor = [0.2 0.2 0.2];
        else
            label = sprintf('%.2f%%', value(targetIdx, sourceIdx));
            normalized = (value(targetIdx, sourceIdx) - colorMinimum) / ...
                (colorMaximum - colorMinimum);
            if normalized > 0.62
                textColor = [1 1 1];
            else
                textColor = [0.08 0.08 0.08];
            end
        end
        text(ax, sourceIdx, targetIdx, label, ...
            'HorizontalAlignment', 'center', 'FontSize', 15, ...
            'FontWeight', 'bold', 'Color', textColor);
    end
end
title(ax, {sprintf(['Directional prediction with the first %d ' ...
    'three-area GCCA dimensions'], OUT.numDimensionsForDecoderOverlap), ...
    'Rows are predicted from columns; all values use held-out trials'}, ...
    'FontWeight', 'bold', 'FontSize', 15);
if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end
end

function pairedDistribution(ax, first, second, valid, firstColor, secondColor)
first = first(valid);
second = second(valid);
n = numel(first);
jitter = linspace(-0.11, 0.11, max(n, 1))';
hold(ax, 'on');
for row = 1:n
    plot(ax, [1 + jitter(row), 2 + jitter(row)], ...
        [first(row), second(row)], '-', 'Color', [0.86 0.86 0.86], ...
        'LineWidth', 0.5);
end
scatter(ax, 1 + jitter, first, 18, firstColor, 'filled', ...
    'MarkerFaceAlpha', 0.55);
scatter(ax, 2 + jitter, second, 18, secondColor, 'filled', ...
    'MarkerFaceAlpha', 0.55);
plot(ax, [0.72 1.28], repmat(median(first), 1, 2), '-', ...
    'Color', firstColor, 'LineWidth', 3);
plot(ax, [1.72 2.28], repmat(median(second), 1, 2), '-', ...
    'Color', secondColor, 'LineWidth', 3);
set(ax, 'XTick', [1 2], 'XTickLabel', {'Attention','Color'}, ...
    'XLim', [0.55 2.45]);
grid(ax, 'on');
end

function color = contrastColor(value)
if value > 0.55 || value < -0.55
    color = [1 1 1];
else
    color = [0.1 0.1 0.1];
end
end

function textValue = formatP(pValue)
if ~isfinite(pValue)
    textValue = 'n/a';
elseif pValue < 0.001
    textValue = '<0.001';
else
    textValue = sprintf('%.3f', pValue);
end
end
