function OUT = Fit_V1_V4_capsule_latent_noise_model_N(varargin)
%FIT_V1_V4_CAPSULE_LATENT_NOISE_MODEL_N Test a two-object noise model.
%
% Fits exact-stimulus residual activity with six nested Gaussian models:
% private site noise; one global factor; target/distractor factors gated by
% each site's RF role; and target/distractor plus global factors. A V1/V4
% site has one fixed capsule loading w_i. Its target loading is w_i or zero,
% and its distractor loading is rho_D*w_i or zero. The target source sets
% the loading scale; rho_D estimates the distractor/target source SD ratio.
% Two additional models allow independent target and distractor loadings for
% every site, with and without the global factor.

% Model fitting uses EM. Cross-validation estimates exact-stimulus means
% from training repetitions only. The models are scored by held-out Gaussian
% log likelihood, not by the pairwise correlation summaries used for the
% final diagnostic plot.

% Example:
%   OUT = Fit_V1_V4_capsule_latent_noise_model_N();


p = inputParser;
p.addParameter('NumOuterFolds', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('MinStimulusRepetitions', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('MinTrialsPerCondition', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 5 && x == floor(x));
p.addParameter('MaxIterations', 200, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 10 && x == floor(x));
p.addParameter('Tolerance', 1e-6, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('PrivateVarianceFloorFraction', 1e-4, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('RandomSeed', 200926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
sourceFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
assert(isfile(sourceFile), 'Missing response source %s.', sourceFile);
saved = load(sourceFile, 'OUT');
source = saved.OUT;

[trialIndex, v1Row, v4Row] = intersect( ...
    double(source.V1.trialIndex(:)), double(source.V4.trialIndex(:)));
stimulus = double(source.V1.stimulus(v1Row));
quartet = double(source.V1.quartet(v1Row));
assert(isequal(stimulus, double(source.V4.stimulus(v4Row))) && ...
    isequal(quartet, double(source.V4.quartet(v4Row))), ...
    'V1 and V4 trial labels disagree.');
assert(isequal(double(source.V1.responseWindowSampled), [300 499]) && ...
    isequal(double(source.V4.responseWindowSampled), [300 499]), ...
    'The response source does not use the expected 300-499 ms samples.');

v1Sites = double(source.V1.siteIndexGlobal(:));
v4Sites = double(source.V4.siteIndexGlobal(:));
v1Response = double(source.V1.normalizedResponse(v1Row, :));
v4Response = double(source.V4.normalizedResponse(v4Row, :));
response = [v1Response v4Response];
assert(all(isfinite(response(:))), 'A selected response is non-finite.');

geometryV1 = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'Tall_V1');
geometryV4 = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
roles = capsuleRoles(geometryV1.Tall_V1, geometryV4.Tall_V4, ...
    v1Sites, v4Sites);

[stimulusValues, ~, stimulusGroup] = unique(stimulus, 'sorted');
repetitions = accumarray(stimulusGroup, 1);
keepStimulus = repetitions >= opt.MinStimulusRepetitions;
keepTrial = keepStimulus(stimulusGroup);
excludedStimulus = stimulusValues(~keepStimulus);
trialIndex = trialIndex(keepTrial);
stimulus = stimulus(keepTrial);
quartet = quartet(keepTrial);
response = response(keepTrial, :);

nTrials = size(response, 1);
nV1 = numel(v1Sites);
nV4 = numel(v4Sites);
nSites = nV1 + nV4;
assert(nSites == size(response, 2), 'Response/site dimensions disagree.');
fprintf(['V1-V4 capsule latent model: %d trials, %d stimuli, %d quartets, ' ...
    '%d V1 sites, %d V4 sites.\n'], nTrials, numel(unique(stimulus)), ...
    numel(unique(quartet)), nV1, nV4);

modelNames = {'private', 'global', 'capsule', 'capsuleGlobal', ...
    'capsuleSeparate', 'capsuleSeparateGlobal'};
nModels = numel(modelNames);
outerFold = stimulusBalancedFolds(stimulus, opt.NumOuterFolds, ...
    opt.RandomSeed);
heldOutLogLikelihoodPerSite = nan(opt.NumOuterFolds, nModels);
heldOutLogLikelihoodPerTrial = nan(opt.NumOuterFolds, nModels);
foldModel = cell(opt.NumOuterFolds, nModels);
crossValidatedResidual = nan(size(response));
predictionShared = emptyPrediction(nV1, nV4);
predictionSeparate = emptyPrediction(nV1, nV4);
withinSharedV1 = emptyPrediction(nV1, nV1);
withinSeparateV1 = emptyPrediction(nV1, nV1);
withinSharedV4 = emptyPrediction(nV4, nV4);
withinSeparateV4 = emptyPrediction(nV4, nV4);

timer = tic;
for fold = 1:opt.NumOuterFolds
    isTest = outerFold == fold;
    isTrain = ~isTest;
    [trainResidual, testResidual] = residualizeByTrainingStimulus( ...
        response, stimulus, isTrain, isTest);
    crossValidatedResidual(isTest, :) = testResidual;
    trainStimulus = stimulus(isTrain);
    testStimulus = stimulus(isTest);
    fprintf('Outer fold %d/%d: %d train, %d held-out trials.\n', ...
        fold, opt.NumOuterFolds, nnz(isTrain), nnz(isTest));
    for modelIndex = 1:nModels
        modelName = modelNames{modelIndex};
        model = fitModel(trainResidual, trainStimulus, roles, ...
            modelName, opt, opt.RandomSeed + 1000 * fold + modelIndex);
        testLogLikelihood = modelLogLikelihood( ...
            testResidual, testStimulus, roles, model);
        heldOutLogLikelihoodPerTrial(fold, modelIndex) = ...
            testLogLikelihood / size(testResidual, 1);
        heldOutLogLikelihoodPerSite(fold, modelIndex) = ...
            testLogLikelihood / numel(testResidual);
        foldModel{fold, modelIndex} = model;
        fprintf(['  %-14s: iter %3d, train LL/site %.6f, ' ...
            'test LL/site %.6f\n'], modelName, model.numIterations, ...
            model.logLikelihood / numel(trainResidual), ...
            heldOutLogLikelihoodPerSite(fold, modelIndex));
    end
    sharedModel = foldModel{fold, strcmp(modelNames, 'capsuleGlobal')};
    predictionShared = addPredictedCorrelations( ...
        predictionShared, sharedModel, testStimulus, ...
        roles(1:nV1, :), roles(nV1 + 1:end, :));
    separateModel = foldModel{fold, ...
        strcmp(modelNames, 'capsuleSeparateGlobal')};
    predictionSeparate = addPredictedCorrelations( ...
        predictionSeparate, separateModel, ...
        testStimulus, roles(1:nV1, :), roles(nV1 + 1:end, :));
    withinSharedV1 = addPredictedWithinCorrelations(withinSharedV1, ...
        sharedModel, testStimulus, roles(1:nV1, :), 1:nV1);
    withinSeparateV1 = addPredictedWithinCorrelations(withinSeparateV1, ...
        separateModel, testStimulus, roles(1:nV1, :), 1:nV1);
    withinSharedV4 = addPredictedWithinCorrelations(withinSharedV4, ...
        sharedModel, testStimulus, roles(nV1 + 1:end, :), ...
        nV1 + (1:nV4));
    withinSeparateV4 = addPredictedWithinCorrelations(withinSeparateV4, ...
        separateModel, testStimulus, roles(nV1 + 1:end, :), ...
        nV1 + (1:nV4));
    elapsed = toc(timer);
    remaining = elapsed * (opt.NumOuterFolds / fold - 1);
    fprintf('Completed fold %d/%d; elapsed %.1f min, ETA %.1f min.\n', ...
        fold, opt.NumOuterFolds, elapsed / 60, remaining / 60);
end
assert(all(isfinite(crossValidatedResidual(:))), ...
    'Cross-validated residuals are incomplete.');

observed = observedPairCorrelations(crossValidatedResidual, stimulus, ...
    roles(1:nV1, :), roles(nV1 + 1:end, :), ...
    opt.MinTrialsPerCondition);
predictedShared = finishPrediction( ...
    predictionShared, opt.MinTrialsPerCondition);
predictedSeparate = finishPrediction( ...
    predictionSeparate, opt.MinTrialsPerCondition);
[conditionShared, pairShared] = summarizePredictions( ...
    observed, predictedShared, v1Sites, v4Sites);
[conditionSeparate, pairSeparate] = summarizePredictions( ...
    observed, predictedSeparate, v1Sites, v4Sites);
conditionShared.Model = repmat("Shared loading + global", ...
    height(conditionShared), 1);
conditionSeparate.Model = repmat("Separate loadings + global", ...
    height(conditionSeparate), 1);
conditionSummary = [conditionShared; conditionSeparate];
pairShared.Model = repmat("Shared loading + global", height(pairShared), 1);
pairSeparate.Model = repmat("Separate loadings + global", ...
    height(pairSeparate), 1);
pairPredictionTable = [pairShared; pairSeparate];

observedWithinV1 = observedWithinPairCorrelations( ...
    crossValidatedResidual(:, 1:nV1), stimulus, roles(1:nV1, :), ...
    opt.MinTrialsPerCondition);
observedWithinV4 = observedWithinPairCorrelations( ...
    crossValidatedResidual(:, nV1 + 1:end), stimulus, ...
    roles(nV1 + 1:end, :), opt.MinTrialsPerCondition);
predictedWithinSharedV1 = finishPrediction( ...
    withinSharedV1, opt.MinTrialsPerCondition);
predictedWithinSeparateV1 = finishPrediction( ...
    withinSeparateV1, opt.MinTrialsPerCondition);
predictedWithinSharedV4 = finishPrediction( ...
    withinSharedV4, opt.MinTrialsPerCondition);
predictedWithinSeparateV4 = finishPrediction( ...
    withinSeparateV4, opt.MinTrialsPerCondition);
[withinConditionSharedV1, withinPairSharedV1] = ...
    summarizeWithinPredictions(observedWithinV1, predictedWithinSharedV1, ...
    v1Sites, "V1-V1", "Shared loading + global");
[withinConditionSeparateV1, withinPairSeparateV1] = ...
    summarizeWithinPredictions(observedWithinV1, ...
    predictedWithinSeparateV1, v1Sites, "V1-V1", ...
    "Separate loadings + global");
[withinConditionSharedV4, withinPairSharedV4] = ...
    summarizeWithinPredictions(observedWithinV4, predictedWithinSharedV4, ...
    v4Sites, "V4-V4", "Shared loading + global");
[withinConditionSeparateV4, withinPairSeparateV4] = ...
    summarizeWithinPredictions(observedWithinV4, ...
    predictedWithinSeparateV4, v4Sites, "V4-V4", ...
    "Separate loadings + global");
withinConditionSummary = [withinConditionSharedV1; ...
    withinConditionSeparateV1; withinConditionSharedV4; ...
    withinConditionSeparateV4];
withinPairPredictionTable = [withinPairSharedV1; withinPairSeparateV1; ...
    withinPairSharedV4; withinPairSeparateV4];

fullResidual = residualizeFullData(response, stimulus);
fullModel = cell(nModels, 1);
fprintf('Fitting final full-data models.\n');
for modelIndex = 1:nModels
    fullModel{modelIndex} = fitModel(fullResidual, stimulus, roles, ...
        modelNames{modelIndex}, opt, opt.RandomSeed + 50000 + modelIndex);
    fprintf('  %-14s: iter %3d, LL/site %.6f\n', modelNames{modelIndex}, ...
        fullModel{modelIndex}.numIterations, ...
        fullModel{modelIndex}.logLikelihood / numel(fullResidual));
end
varianceShared = summarizeVariance(fullModel{strcmp( ...
    modelNames, 'capsuleGlobal')}, roles(:, stimulus), nV1);
varianceShared.Model = repmat("Shared loading + global", ...
    height(varianceShared), 1);
varianceSeparate = summarizeVariance(fullModel{strcmp( ...
    modelNames, 'capsuleSeparateGlobal')}, roles(:, stimulus), nV1);
varianceSeparate.Model = repmat("Separate loadings + global", ...
    height(varianceSeparate), 1);
varianceSummary = [varianceShared; varianceSeparate];

meanHeldOutLL = mean(heldOutLogLikelihoodPerSite, 1);
semHeldOutLL = std(heldOutLogLikelihoodPerSite, 0, 1) ./ ...
    sqrt(opt.NumOuterFolds);
deltaFromPrivate = heldOutLogLikelihoodPerSite - ...
    heldOutLogLikelihoodPerSite(:, 1);
modelSummary = table(string(modelNames(:)), meanHeldOutLL(:), ...
    semHeldOutLL(:), mean(deltaFromPrivate, 1)', ...
    std(deltaFromPrivate, 0, 1)' ./ sqrt(opt.NumOuterFolds), ...
    'VariableNames', {'Model', 'HeldOutLogLikelihoodPerSite', ...
    'HeldOutLogLikelihoodPerSiteSEM', 'DeltaFromPrivatePerSite', ...
    'DeltaFromPrivatePerSiteSEM'});

OUT = struct();
OUT.description = ['Cross-validated Gaussian latent-factor model of V1/V4 ' ...
    '300-500 ms exact-stimulus residual activity.'];
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.sampledWindow = [300 499];
OUT.sourceFile = sourceFile;
OUT.siteSelection = ['Response-qualified fixed V1/V4 site sets inherited ' ...
    'from the quartet-centered decoder source.'];
OUT.v1Sites = v1Sites;
OUT.v4Sites = v4Sites;
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.excludedStimulusLowRepetition = excludedStimulus;
OUT.roles = roles;
OUT.roleDefinition = ['+1 indicates RF on target, -1 RF on distractor, ' ...
    'and 0 background, overlap, or unassigned. The fitted model converts ' ...
    'these to separate binary target and distractor masks.'];
OUT.modelDefinition = ['x_i = w_i*I_T*z_T + rho_D*w_i*I_D*z_D + ' ...
    'g_i*z_G + epsilon_i. Terms absent from a named nested model are zero; ' ...
    'latent factors are independent standard Gaussians and epsilon has ' ...
    'site-specific diagonal variance.'];
OUT.residualization = ['In each outer fold, every exact-stimulus mean is ' ...
    'estimated from training repetitions and subtracted from training and ' ...
    'held-out responses.'];
OUT.crossValidation = ['Stimulus-balanced folds; all parameters are fitted ' ...
    'to training trials by EM and evaluated by held-out Gaussian likelihood.'];
OUT.modelNames = modelNames;
OUT.outerFold = outerFold;
OUT.heldOutLogLikelihoodPerTrial = heldOutLogLikelihoodPerTrial;
OUT.heldOutLogLikelihoodPerSite = heldOutLogLikelihoodPerSite;
OUT.modelSummary = modelSummary;
OUT.foldModel = foldModel;
OUT.fullModel = fullModel;
OUT.varianceSummary = varianceSummary;
OUT.crossValidatedResidual = crossValidatedResidual;
OUT.observedPairCorrelation = observed;
OUT.predictedPairCorrelationShared = predictedShared;
OUT.predictedPairCorrelationSeparate = predictedSeparate;
OUT.conditionSummary = conditionSummary;
OUT.pairPredictionTable = pairPredictionTable;
OUT.observedWithinPairCorrelationV1 = observedWithinV1;
OUT.observedWithinPairCorrelationV4 = observedWithinV4;
OUT.predictedWithinPairCorrelationSharedV1 = predictedWithinSharedV1;
OUT.predictedWithinPairCorrelationSeparateV1 = predictedWithinSeparateV1;
OUT.predictedWithinPairCorrelationSharedV4 = predictedWithinSharedV4;
OUT.predictedWithinPairCorrelationSeparateV4 = predictedWithinSeparateV4;
OUT.withinConditionSummary = withinConditionSummary;
OUT.withinPairPredictionTable = withinPairPredictionTable;
OUT.options = opt;

stem = ['V1_V4_capsule_latent_noise_model_shared_vs_separate_' ...
    '300to500ms_N'];
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.modelSummaryFile = fullfile(cfg.resultsDir, ...
    [stem '_model_comparison.csv']);
OUT.conditionSummaryFile = fullfile(cfg.resultsDir, ...
    [stem '_condition_predictions.csv']);
OUT.varianceSummaryFile = fullfile(cfg.resultsDir, ...
    [stem '_variance_fractions.csv']);
OUT.pairPredictionFile = fullfile(cfg.resultsDir, ...
    [stem '_pair_predictions.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.withinConditionSummaryFile = fullfile(cfg.resultsDir, ...
    [stem '_within_area_condition_predictions.csv']);
OUT.withinPairPredictionFile = fullfile(cfg.resultsDir, ...
    [stem '_within_area_pair_predictions.csv']);
OUT.withinFigureFile = fullfile(cfg.resultsDir, ...
    [stem '_within_area.png']);

fig = [];
withinFig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, opt);
    withinFig = makeWithinFigure(OUT, opt);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(modelSummary, OUT.modelSummaryFile);
    writetable(conditionSummary, OUT.conditionSummaryFile);
    writetable(varianceSummary, OUT.varianceSummaryFile);
    writetable(pairPredictionTable, OUT.pairPredictionFile);
    writetable(withinConditionSummary, OUT.withinConditionSummaryFile);
    writetable(withinPairPredictionTable, OUT.withinPairPredictionFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r220');
    end
    if ~isempty(withinFig)
        print(withinFig, OUT.withinFigureFile, '-dpng', '-r220');
    end
    fprintf(['Saved %s\nSaved %s\nSaved %s\nSaved %s\nSaved %s\n' ...
        'Saved %s\nSaved %s\n'], ...
        OUT.resultFile, OUT.modelSummaryFile, OUT.conditionSummaryFile, ...
        OUT.varianceSummaryFile, OUT.pairPredictionFile, ...
        OUT.withinConditionSummaryFile, OUT.withinPairPredictionFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', OUT.figureFile);
    end
    if ~isempty(withinFig)
        fprintf('Saved %s\n', OUT.withinFigureFile);
    end
end
if ~isempty(fig) && ~opt.Visible
    close(fig);
elseif ~isempty(fig)
    OUT.figure = fig;
end
if ~isempty(withinFig) && ~opt.Visible
    close(withinFig);
elseif ~isempty(withinFig)
    OUT.withinFigure = withinFig;
end

fprintf('\nHeld-out model comparison (log likelihood per site/trial):\n');
disp(modelSummary);
fprintf('Capsule-plus-global held-out condition predictions:\n');
disp(conditionSummary);
fprintf('Full-data fitted variance fractions:\n');
disp(varianceSummary);
fprintf('Within-area held-out condition predictions:\n');
disp(withinConditionSummary);
fprintf(['Full-data distractor/target source SD ratio: %.4f; ' ...
    'private variance fraction %.3f.\n'], ...
    fullModel{strcmp(modelNames, 'capsuleGlobal')}.distractorScale, ...
    mean(fullModel{strcmp(modelNames, 'capsuleGlobal')}.privateVariance) / ...
    mean(var(fullResidual, 0, 1)));
end

function roles = capsuleRoles(TallV1, TallV4, v1Sites, v4Sites)
nStimuli = numel(TallV1);
assert(numel(TallV4) == nStimuli, 'V1 and V4 geometry sizes differ.');
roles = zeros(numel(v1Sites) + numel(v4Sites), nStimuli, 'int8');
for stimulus = 1:nStimuli
    roles(1:numel(v1Sites), stimulus) = ...
        tableRoles(TallV1(stimulus).T, v1Sites);
    roles(numel(v1Sites) + 1:end, stimulus) = ...
        tableRoles(TallV4(stimulus).T, v4Sites - 512);
end
end

function role = tableRoles(T, localSites)
assignment = string(T.assignment(localSites));
overlap = false(numel(localSites), 1);
if ismember('overlap', T.Properties.VariableNames)
    overlap = logical(T.overlap(localSites));
end
role = zeros(numel(localSites), 1, 'int8');
role(assignment == "target" & ~overlap) = 1;
role(assignment == "distractor" & ~overlap) = -1;
end

function fold = stimulusBalancedFolds(stimulus, nFolds, seed)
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

function [trainResidual, testResidual] = residualizeByTrainingStimulus( ...
        response, stimulus, trainMask, testMask)
trainRows = find(trainMask);
testRows = find(testMask);
trainResidual = nan(numel(trainRows), size(response, 2));
testResidual = nan(numel(testRows), size(response, 2));
trainStimulus = stimulus(trainRows);
testStimulus = stimulus(testRows);
for value = unique(stimulus(:))'
    localTrain = trainStimulus == value;
    localTest = testStimulus == value;
    assert(any(localTrain), ...
        'Stimulus %d occurs without a training repetition.', value);
    stimulusMean = mean(response(trainRows(localTrain), :), 1);
    trainResidual(localTrain, :) = ...
        response(trainRows(localTrain), :) - stimulusMean;
    testResidual(localTest, :) = ...
        response(testRows(localTest), :) - stimulusMean;
end
assert(all(isfinite(trainResidual(:))) && ...
    all(isfinite(testResidual(:))), ...
    'Cross-validated residualization produced non-finite values.');
end

function residual = residualizeFullData(response, stimulus)
residual = nan(size(response));
for value = unique(stimulus(:))'
    rows = stimulus == value;
    residual(rows, :) = response(rows, :) - mean(response(rows, :), 1);
end
assert(all(isfinite(residual(:))), ...
    'Full-data residualization produced non-finite values.');
end

function model = fitModel(X, stimulus, roles, modelName, opt, seed)
rng(seed, 'twister');
[nTrials, nSites] = size(X);
hasCapsule = contains(modelName, 'capsule', 'IgnoreCase', true);
hasGlobal = contains(modelName, 'global', 'IgnoreCase', true);
hasSeparateLoadings = contains(modelName, 'separate', 'IgnoreCase', true);
siteVariance = mean(X.^2, 1)';
varianceFloor = max(opt.PrivateVarianceFloorFraction * ...
    median(siteVariance(siteVariance > 0)), eps);
privateVariance = max(0.75 * siteVariance, varianceFloor);
targetLoading = zeros(nSites, 1);
distractorLoading = zeros(nSites, 1);
globalLoading = zeros(nSites, 1);
if hasCapsule
    targetLoading = 0.25 * sqrt(max(siteVariance, varianceFloor));
    targetLoading = targetLoading .* ...
        (1 + 0.02 * randn(nSites, 1));
    distractorLoading = targetLoading;
end
if hasGlobal
    globalLoading = initialGlobalLoading(X, siteVariance);
    if hasCapsule
        globalLoading = 0.5 * globalLoading;
    end
end
distractorScale = 1;
previousLogLikelihood = -Inf;
history = nan(opt.MaxIterations, 1);
for iteration = 1:opt.MaxIterations
    stats = expectationStatistics(X, stimulus, roles, ...
        privateVariance, targetLoading, distractorLoading, ...
        globalLoading, hasCapsule, hasGlobal);
    history(iteration) = stats.logLikelihood;

    if hasCapsule
        if hasSeparateLoadings && hasGlobal
            [targetLoading, distractorLoading, globalLoading] = ...
                updateSeparateJointLoadings(stats, varianceFloor);
        elseif hasSeparateLoadings
            [targetLoading, distractorLoading] = ...
                updateSeparateLoadings(stats, varianceFloor);
        elseif hasGlobal
            [targetLoading, globalLoading] = updateJointLoadings( ...
                stats, distractorScale, varianceFloor);
            distractorScale = updateDistractorScale(stats, ...
                targetLoading, globalLoading, privateVariance, hasGlobal);
            [targetLoading, globalLoading] = updateJointLoadings( ...
                stats, distractorScale, varianceFloor);
            distractorLoading = distractorScale * targetLoading;
        else
            targetLoading = updateCapsuleLoading( ...
                stats, distractorScale, varianceFloor);
            distractorScale = updateDistractorScale(stats, ...
                targetLoading, globalLoading, privateVariance, hasGlobal);
            targetLoading = updateCapsuleLoading( ...
                stats, distractorScale, varianceFloor);
            distractorLoading = distractorScale * targetLoading;
        end
    elseif hasGlobal
        globalLoading = stats.sumXG ./ max(stats.sumGG, eps);
    end

    privateVariance = updatePrivateVariance(stats, targetLoading, ...
        distractorLoading, globalLoading, hasCapsule, hasGlobal, ...
        varianceFloor, nTrials);
    if iteration >= 5 && isfinite(previousLogLikelihood)
        relativeChange = abs(stats.logLikelihood - previousLogLikelihood) / ...
            max(abs(previousLogLikelihood), 1);
        if relativeChange < opt.Tolerance
            break;
        end
    end
    previousLogLikelihood = stats.logLikelihood;
end
finalLogLikelihood = modelLogLikelihoodRaw(X, stimulus, roles, ...
    privateVariance, targetLoading, distractorLoading, globalLoading, ...
    hasCapsule, hasGlobal);
model = struct();
model.name = modelName;
model.hasCapsule = hasCapsule;
model.hasGlobal = hasGlobal;
model.hasSeparateLoadings = hasSeparateLoadings;
model.targetLoading = targetLoading;
model.distractorLoading = distractorLoading;
model.capsuleLoading = targetLoading;
model.distractorScale = distractorScale;
model.globalLoading = globalLoading;
model.privateVariance = privateVariance;
model.logLikelihood = finalLogLikelihood;
model.logLikelihoodHistory = history(1:iteration);
model.numIterations = iteration;
model.converged = iteration < opt.MaxIterations;
model.varianceFloor = varianceFloor;
end

function loading = initialGlobalLoading(X, siteVariance)
[~, singularValue, right] = svd(X, 'econ');
leadingVariance = singularValue(1, 1)^2 / max(size(X, 1) - 1, 1);
noiseReference = median(siteVariance);
amplitude = sqrt(max(leadingVariance - noiseReference, ...
    0.01 * noiseReference));
loading = right(:, 1) * amplitude;
if sum(loading) < 0
    loading = -loading;
end
end

function S = expectationStatistics(X, stimulus, roles, privateVariance, ...
        targetLoading, distractorLoading, globalLoading, ...
        hasCapsule, hasGlobal)
[~, nSites] = size(X);
S = struct();
S.sumX2 = sum(X.^2, 1)';
S.sumXZT = zeros(nSites, 1);
S.sumXZD = zeros(nSites, 1);
S.sumZT2 = zeros(nSites, 1);
S.sumZD2 = zeros(nSites, 1);
S.sumXG = zeros(nSites, 1);
S.sumZTG = zeros(nSites, 1);
S.sumZDG = zeros(nSites, 1);
S.sumGG = 0;
S.logLikelihood = 0;
inversePrivate = 1 ./ privateVariance;
baseLogDet = sum(log(privateVariance));
constant = nSites * log(2 * pi);

for value = unique(stimulus(:))'
    rows = stimulus == value;
    Xs = X(rows, :);
    n = size(Xs, 1);
    role = double(roles(:, value));
    loading = zeros(nSites, hasCapsule * 2 + hasGlobal);
    if hasCapsule
        loading(:, 1) = targetLoading .* (role == 1);
        loading(:, 2) = distractorLoading .* (role == -1);
    end
    if hasGlobal
        loading(:, end) = globalLoading;
    end
    if isempty(loading)
        quadratic = sum((Xs.^2) .* inversePrivate', 2);
        S.logLikelihood = S.logLikelihood - 0.5 * ...
            sum(constant + baseLogDet + quadratic);
        continue;
    end
    precision = eye(size(loading, 2)) + ...
        loading' * (inversePrivate .* loading);
    posteriorCovariance = invSymmetric(precision);
    projected = (Xs .* inversePrivate') * loading;
    posteriorMean = projected * posteriorCovariance;
    logDet = baseLogDet + logDetPositive(precision);
    quadratic = sum((Xs.^2) .* inversePrivate', 2) - ...
        sum((projected * posteriorCovariance) .* projected, 2);
    S.logLikelihood = S.logLikelihood - 0.5 * ...
        sum(constant + logDet + quadratic);

    if hasCapsule
        target = role == 1;
        distractor = role == -1;
        targetSecondMoment = n * posteriorCovariance(1, 1) + ...
            sum(posteriorMean(:, 1).^2);
        distractorSecondMoment = n * posteriorCovariance(2, 2) + ...
            sum(posteriorMean(:, 2).^2);
        S.sumXZT(target) = S.sumXZT(target) + ...
            Xs(:, target)' * posteriorMean(:, 1);
        S.sumXZD(distractor) = S.sumXZD(distractor) + ...
            Xs(:, distractor)' * posteriorMean(:, 2);
        S.sumZT2(target) = S.sumZT2(target) + targetSecondMoment;
        S.sumZD2(distractor) = ...
            S.sumZD2(distractor) + distractorSecondMoment;
    end
    if hasGlobal
        globalIndex = size(loading, 2);
        globalSecondMoment = n * ...
            posteriorCovariance(globalIndex, globalIndex) + ...
            sum(posteriorMean(:, globalIndex).^2);
        S.sumGG = S.sumGG + globalSecondMoment;
        S.sumXG = S.sumXG + Xs' * posteriorMean(:, globalIndex);
        if hasCapsule
            targetGlobalMoment = n * posteriorCovariance(1, globalIndex) + ...
                posteriorMean(:, 1)' * posteriorMean(:, globalIndex);
            distractorGlobalMoment = n * ...
                posteriorCovariance(2, globalIndex) + ...
                posteriorMean(:, 2)' * posteriorMean(:, globalIndex);
            S.sumZTG(target) = S.sumZTG(target) + targetGlobalMoment;
            S.sumZDG(distractor) = ...
                S.sumZDG(distractor) + distractorGlobalMoment;
        end
    end
end
end

function loading = updateCapsuleLoading(S, distractorScale, floorValue)
sumXH = S.sumXZT + distractorScale * S.sumXZD;
sumHH = S.sumZT2 + distractorScale^2 * S.sumZD2;
loading = sumXH ./ max(sumHH, floorValue);
loading(~isfinite(loading)) = 0;
end

function [capsuleLoading, globalLoading] = updateJointLoadings( ...
        S, distractorScale, floorValue)
sumXH = S.sumXZT + distractorScale * S.sumXZD;
sumHH = S.sumZT2 + distractorScale^2 * S.sumZD2;
sumHG = S.sumZTG + distractorScale * S.sumZDG;
determinant = sumHH * S.sumGG - sumHG.^2;
ridge = floorValue * max(S.sumGG, 1);
determinant = max(determinant, ridge);
capsuleLoading = (S.sumGG * sumXH - sumHG .* S.sumXG) ./ ...
    determinant;
globalLoading = (sumHH .* S.sumXG - sumHG .* sumXH) ./ determinant;
capsuleLoading(~isfinite(capsuleLoading)) = 0;
globalLoading(~isfinite(globalLoading)) = 0;
end

function [targetLoading, distractorLoading] = ...
        updateSeparateLoadings(S, floorValue)
targetLoading = S.sumXZT ./ max(S.sumZT2, floorValue);
distractorLoading = S.sumXZD ./ max(S.sumZD2, floorValue);
targetLoading(~isfinite(targetLoading)) = 0;
distractorLoading(~isfinite(distractorLoading)) = 0;
end

function [targetLoading, distractorLoading, globalLoading] = ...
        updateSeparateJointLoadings(S, floorValue)
nSites = numel(S.sumX2);
targetLoading = zeros(nSites, 1);
distractorLoading = zeros(nSites, 1);
globalLoading = zeros(nSites, 1);
for site = 1:nSites
    normalMatrix = [S.sumZT2(site), 0, S.sumZTG(site); ...
        0, S.sumZD2(site), S.sumZDG(site); ...
        S.sumZTG(site), S.sumZDG(site), S.sumGG];
    ridge = floorValue * max(trace(normalMatrix), 1);
    normalMatrix = normalMatrix + ridge * eye(3);
    coefficient = normalMatrix \ [S.sumXZT(site); S.sumXZD(site); ...
        S.sumXG(site)];
    targetLoading(site) = coefficient(1);
    distractorLoading(site) = coefficient(2);
    globalLoading(site) = coefficient(3);
end
end

function scale = updateDistractorScale(S, capsuleLoading, globalLoading, ...
        privateVariance, hasGlobal)
adjusted = S.sumXZD;
if hasGlobal
    adjusted = adjusted - globalLoading .* S.sumZDG;
end
weight = capsuleLoading ./ privateVariance;
numerator = sum(weight .* adjusted);
denominator = sum((capsuleLoading.^2 ./ privateVariance) .* S.sumZD2);
if denominator <= eps || ~isfinite(numerator)
    scale = 1;
else
    scale = abs(numerator / denominator);
    scale = min(5, max(0.2, scale));
end
end

function privateVariance = updatePrivateVariance(S, targetLoading, ...
        distractorLoading, globalLoading, hasCapsule, hasGlobal, ...
        varianceFloor, nTrials)
sumSquaredError = S.sumX2;
if hasCapsule
    sumSquaredError = sumSquaredError - ...
        2 * targetLoading .* S.sumXZT + ...
        targetLoading.^2 .* S.sumZT2 - ...
        2 * distractorLoading .* S.sumXZD + ...
        distractorLoading.^2 .* S.sumZD2;
end
if hasGlobal
    sumSquaredError = sumSquaredError - ...
        2 * globalLoading .* S.sumXG + globalLoading.^2 * S.sumGG;
end
if hasCapsule && hasGlobal
    sumSquaredError = sumSquaredError + ...
        2 * globalLoading .* (targetLoading .* S.sumZTG + ...
        distractorLoading .* S.sumZDG);
end
privateVariance = max(sumSquaredError / nTrials, varianceFloor);
end

function value = modelLogLikelihood(X, stimulus, roles, model)
value = modelLogLikelihoodRaw(X, stimulus, roles, ...
    model.privateVariance, model.targetLoading, model.distractorLoading, ...
    model.globalLoading, model.hasCapsule, model.hasGlobal);
end

function value = modelLogLikelihoodRaw(X, stimulus, roles, ...
        privateVariance, targetLoading, distractorLoading, globalLoading, ...
        hasCapsule, hasGlobal)
[~, nSites] = size(X);
inversePrivate = 1 ./ privateVariance;
baseLogDet = sum(log(privateVariance));
constant = nSites * log(2 * pi);
value = 0;
for stimulusValue = unique(stimulus(:))'
    rows = stimulus == stimulusValue;
    Xs = X(rows, :);
    role = double(roles(:, stimulusValue));
    loading = zeros(nSites, hasCapsule * 2 + hasGlobal);
    if hasCapsule
        loading(:, 1) = targetLoading .* (role == 1);
        loading(:, 2) = distractorLoading .* (role == -1);
    end
    if hasGlobal
        loading(:, end) = globalLoading;
    end
    if isempty(loading)
        quadratic = sum((Xs.^2) .* inversePrivate', 2);
        logDet = baseLogDet;
    else
        precision = eye(size(loading, 2)) + ...
            loading' * (inversePrivate .* loading);
        posteriorCovariance = invSymmetric(precision);
        projected = (Xs .* inversePrivate') * loading;
        quadratic = sum((Xs.^2) .* inversePrivate', 2) - ...
            sum((projected * posteriorCovariance) .* projected, 2);
        logDet = baseLogDet + logDetPositive(precision);
    end
    value = value - 0.5 * sum(constant + logDet + quadratic);
end
end

function inverse = invSymmetric(matrix)
matrix = (matrix + matrix') / 2;
[cholFactor, flag] = chol(matrix, 'lower');
assert(flag == 0, 'Latent precision is not positive definite.');
inverse = cholFactor' \ (cholFactor \ eye(size(matrix)));
inverse = (inverse + inverse') / 2;
end

function value = logDetPositive(matrix)
[cholFactor, flag] = chol((matrix + matrix') / 2, 'lower');
assert(flag == 0, 'Matrix is not positive definite.');
value = 2 * sum(log(diag(cholFactor)));
end

function P = emptyPrediction(nV1, nV4)
zero = zeros(nV1, nV4);
P = struct();
P.targetTargetSum = zero;
P.targetTargetN = zero;
P.distractorDistractorSum = zero;
P.distractorDistractorN = zero;
P.differentSum = zero;
P.differentN = zero;
end

function P = addPredictedCorrelations(P, model, stimulus, roleV1, roleV4)
nV1 = size(roleV1, 1);
t1Loading = model.targetLoading(1:nV1);
t4Loading = model.targetLoading(nV1 + 1:end);
d1Loading = model.distractorLoading(1:nV1);
d4Loading = model.distractorLoading(nV1 + 1:end);
g1 = model.globalLoading(1:nV1);
g4 = model.globalLoading(nV1 + 1:end);
psi1 = model.privateVariance(1:nV1);
psi4 = model.privateVariance(nV1 + 1:end);
for value = unique(stimulus(:))'
    n = nnz(stimulus == value);
    r1 = double(roleV1(:, value));
    r4 = double(roleV4(:, value));
    t1 = r1 == 1;
    t4 = r4 == 1;
    d1 = r1 == -1;
    d4 = r4 == -1;
    covariance = (t1Loading .* t1) * (t4Loading .* t4)' + ...
        (d1Loading .* d1) * (d4Loading .* d4)' + ...
        g1 * g4';
    variance1 = psi1 + (t1Loading .* t1).^2 + ...
        (d1Loading .* d1).^2 + g1.^2;
    variance4 = psi4 + (t4Loading .* t4).^2 + ...
        (d4Loading .* d4).^2 + g4.^2;
    correlation = covariance ./ sqrt(variance1 * variance4');
    targetMask = t1 * t4';
    distractorMask = d1 * d4';
    differentMask = t1 * d4' | d1 * t4';
    P.targetTargetSum = P.targetTargetSum + ...
        n * correlation .* targetMask;
    P.targetTargetN = P.targetTargetN + n * targetMask;
    P.distractorDistractorSum = P.distractorDistractorSum + ...
        n * correlation .* distractorMask;
    P.distractorDistractorN = P.distractorDistractorN + ...
        n * distractorMask;
    P.differentSum = P.differentSum + n * correlation .* differentMask;
    P.differentN = P.differentN + n * differentMask;
end
end

function P = addPredictedWithinCorrelations(P, model, stimulus, role, ...
        modelSiteIndex)
targetLoading = model.targetLoading(modelSiteIndex);
distractorLoading = model.distractorLoading(modelSiteIndex);
globalLoading = model.globalLoading(modelSiteIndex);
privateVariance = model.privateVariance(modelSiteIndex);
upper = triu(true(numel(modelSiteIndex)), 1);
for value = unique(stimulus(:))'
    n = nnz(stimulus == value);
    stimulusRole = double(role(:, value));
    target = stimulusRole == 1;
    distractor = stimulusRole == -1;
    covariance = (targetLoading .* target) * ...
        (targetLoading .* target)' + ...
        (distractorLoading .* distractor) * ...
        (distractorLoading .* distractor)' + ...
        globalLoading * globalLoading';
    variance = privateVariance + (targetLoading .* target).^2 + ...
        (distractorLoading .* distractor).^2 + globalLoading.^2;
    correlation = covariance ./ sqrt(variance * variance');
    targetMask = (target * target') & upper;
    distractorMask = (distractor * distractor') & upper;
    differentMask = (target * distractor' | ...
        distractor * target') & upper;
    P.targetTargetSum = P.targetTargetSum + ...
        n * correlation .* targetMask;
    P.targetTargetN = P.targetTargetN + n * targetMask;
    P.distractorDistractorSum = P.distractorDistractorSum + ...
        n * correlation .* distractorMask;
    P.distractorDistractorN = P.distractorDistractorN + ...
        n * distractorMask;
    P.differentSum = P.differentSum + n * correlation .* differentMask;
    P.differentN = P.differentN + n * differentMask;
end
end

function P = finishPrediction(S, minimumN)
P.targetTarget = dividePrediction(S.targetTargetSum, ...
    S.targetTargetN, minimumN);
P.distractorDistractor = dividePrediction(S.distractorDistractorSum, ...
    S.distractorDistractorN, minimumN);
P.different = dividePrediction(S.differentSum, S.differentN, minimumN);
P.nTargetTarget = S.targetTargetN;
P.nDistractorDistractor = S.distractorDistractorN;
P.nDifferent = S.differentN;
end

function value = dividePrediction(total, n, minimumN)
value = nan(size(total));
use = n >= minimumN;
value(use) = total(use) ./ n(use);
end

function O = observedPairCorrelations(residual, stimulus, roleV1, roleV4, ...
        minimumN)
nV1 = size(roleV1, 1);
x = residual(:, 1:nV1)';
y = residual(:, nV1 + 1:end)';
M.targetTarget = emptyMoments(size(x, 1), size(y, 1));
M.distractorDistractor = emptyMoments(size(x, 1), size(y, 1));
M.different = emptyMoments(size(x, 1), size(y, 1));
for value = unique(stimulus(:))'
    trials = stimulus == value;
    t1 = roleV1(:, value) == 1;
    t4 = roleV4(:, value) == 1;
    d1 = roleV1(:, value) == -1;
    d4 = roleV4(:, value) == -1;
    M.targetTarget = addMoments(M.targetTarget, x(:, trials), ...
        y(:, trials), t1 * t4');
    M.distractorDistractor = addMoments(M.distractorDistractor, ...
        x(:, trials), y(:, trials), d1 * d4');
    M.different = addMoments(M.different, x(:, trials), y(:, trials), ...
        t1 * d4' | d1 * t4');
end
O.targetTarget = finishMoments(M.targetTarget, minimumN);
O.distractorDistractor = finishMoments( ...
    M.distractorDistractor, minimumN);
O.different = finishMoments(M.different, minimumN);
end

function O = observedWithinPairCorrelations(residual, stimulus, role, ...
        minimumN)
x = residual';
nSites = size(x, 1);
upper = triu(true(nSites), 1);
M.targetTarget = emptyMoments(nSites, nSites);
M.distractorDistractor = emptyMoments(nSites, nSites);
M.different = emptyMoments(nSites, nSites);
for value = unique(stimulus(:))'
    trials = stimulus == value;
    target = role(:, value) == 1;
    distractor = role(:, value) == -1;
    M.targetTarget = addMoments(M.targetTarget, x(:, trials), ...
        x(:, trials), (target * target') & upper);
    M.distractorDistractor = addMoments(M.distractorDistractor, ...
        x(:, trials), x(:, trials), (distractor * distractor') & upper);
    M.different = addMoments(M.different, x(:, trials), x(:, trials), ...
        (target * distractor' | distractor * target') & upper);
end
O.targetTarget = finishMoments(M.targetTarget, minimumN);
O.distractorDistractor = finishMoments( ...
    M.distractorDistractor, minimumN);
O.different = finishMoments(M.different, minimumN);
end

function M = emptyMoments(nV1, nV4)
zero = zeros(nV1, nV4);
M = struct('n', zero, 'sumX', zero, 'sumY', zero, ...
    'sumXX', zero, 'sumYY', zero, 'sumXY', zero);
end

function M = addMoments(M, x, y, mask)
if ~any(mask(:))
    return;
end
n = size(x, 2);
M.n = M.n + n * mask;
M.sumX = M.sumX + mask .* sum(x, 2);
M.sumY = M.sumY + mask .* sum(y, 2)';
M.sumXX = M.sumXX + mask .* sum(x.^2, 2);
M.sumYY = M.sumYY + mask .* sum(y.^2, 2)';
M.sumXY = M.sumXY + mask .* (x * y');
end

function R = finishMoments(M, minimumN)
covariance = M.sumXY - M.sumX .* M.sumY ./ max(M.n, 1);
varianceX = M.sumXX - M.sumX.^2 ./ max(M.n, 1);
varianceY = M.sumYY - M.sumY.^2 ./ max(M.n, 1);
denominator = sqrt(max(varianceX, 0) .* max(varianceY, 0));
valid = M.n >= minimumN & denominator > 0;
R.r = nan(size(M.n));
R.r(valid) = covariance(valid) ./ denominator(valid);
R.r(valid) = min(1, max(-1, R.r(valid)));
R.n = M.n;
end

function [summary, pairTable] = summarizePredictions( ...
        observed, predicted, v1Sites, v4Sites)
condition = ["TT"; "DD"; "Different"];
observedCell = {observed.targetTarget.r; ...
    observed.distractorDistractor.r; observed.different.r};
predictedCell = {predicted.targetTarget; ...
    predicted.distractorDistractor; predicted.different};
trialCell = {observed.targetTarget.n; ...
    observed.distractorDistractor.n; observed.different.n};
nConditions = numel(condition);
nPairs = zeros(nConditions, 1);
observedMeanR = nan(nConditions, 1);
predictedMeanR = nan(nConditions, 1);
pairPredictionR = nan(nConditions, 1);
rmse = nan(nConditions, 1);
pairTables = cell(nConditions, 1);
[v1Grid, v4Grid] = ndgrid(v1Sites, v4Sites);
for index = 1:nConditions
    observedR = observedCell{index};
    predictedR = predictedCell{index};
    nTrials = trialCell{index};
    eligible = isfinite(observedR) & isfinite(predictedR);
    nPairs(index) = nnz(eligible);
    observedMeanR(index) = fisherMean(observedR(eligible));
    predictedMeanR(index) = fisherMean(predictedR(eligible));
    pairPredictionR(index) = safeCorrelation( ...
        observedR(eligible), predictedR(eligible));
    rmse(index) = sqrt(mean((observedR(eligible) - ...
        predictedR(eligible)).^2));
    pairTables{index} = table(v1Grid(eligible), v4Grid(eligible), ...
        repmat(condition(index), nPairs(index), 1), nTrials(eligible), ...
        observedR(eligible), predictedR(eligible), ...
        'VariableNames', {'V1SiteGlobal', 'V4SiteGlobal', 'Condition', ...
        'NTrials', 'ObservedR', 'PredictedR'});
end
summary = table(condition, nPairs, observedMeanR, predictedMeanR, ...
    pairPredictionR, rmse, 'VariableNames', {'Condition', 'NPairs', ...
    'ObservedMeanR', 'PredictedMeanR', 'PairPredictionR', 'RMSE'});
pairTable = vertcat(pairTables{:});
end

function [summary, pairTable] = summarizeWithinPredictions( ...
        observed, predicted, sites, areaName, modelName)
condition = ["TT"; "DD"; "Different"];
observedCell = {observed.targetTarget.r; ...
    observed.distractorDistractor.r; observed.different.r};
predictedCell = {predicted.targetTarget; ...
    predicted.distractorDistractor; predicted.different};
trialCell = {observed.targetTarget.n; ...
    observed.distractorDistractor.n; observed.different.n};
nConditions = numel(condition);
nPairs = zeros(nConditions, 1);
observedMeanR = nan(nConditions, 1);
predictedMeanR = nan(nConditions, 1);
pairPredictionR = nan(nConditions, 1);
rmse = nan(nConditions, 1);
pairTables = cell(nConditions, 1);
[site1Grid, site2Grid] = ndgrid(sites, sites);
for index = 1:nConditions
    observedR = observedCell{index};
    predictedR = predictedCell{index};
    nTrials = trialCell{index};
    eligible = isfinite(observedR) & isfinite(predictedR);
    nPairs(index) = nnz(eligible);
    observedMeanR(index) = fisherMean(observedR(eligible));
    predictedMeanR(index) = fisherMean(predictedR(eligible));
    pairPredictionR(index) = safeCorrelation( ...
        observedR(eligible), predictedR(eligible));
    rmse(index) = sqrt(mean((observedR(eligible) - ...
        predictedR(eligible)).^2));
    pairTables{index} = table( ...
        repmat(areaName, nPairs(index), 1), ...
        repmat(modelName, nPairs(index), 1), ...
        site1Grid(eligible), site2Grid(eligible), ...
        repmat(condition(index), nPairs(index), 1), nTrials(eligible), ...
        observedR(eligible), predictedR(eligible), ...
        'VariableNames', {'AreaPair', 'Model', 'Site1Global', ...
        'Site2Global', 'Condition', 'NTrials', 'ObservedR', 'PredictedR'});
end
summary = table(repmat(areaName, nConditions, 1), ...
    repmat(modelName, nConditions, 1), condition, nPairs, ...
    observedMeanR, predictedMeanR, pairPredictionR, rmse, ...
    'VariableNames', {'AreaPair', 'Model', 'Condition', 'NPairs', ...
    'ObservedMeanR', 'PredictedMeanR', 'PairPredictionR', 'RMSE'});
pairTable = vertcat(pairTables{:});
end

function value = fisherMean(r)
limit = 1 - 1e-12;
value = tanh(mean(atanh(min(limit, max(-limit, r)))));
end

function value = safeCorrelation(x, y)
use = isfinite(x) & isfinite(y);
if nnz(use) < 3 || std(x(use)) <= eps || std(y(use)) <= eps
    value = NaN;
else
    value = corr(x(use), y(use), 'Type', 'Pearson');
end
end

function summary = summarizeVariance(model, trialRole, nV1)
targetContribution = model.targetLoading.^2 .* mean(trialRole == 1, 2);
distractorContribution = model.distractorLoading.^2 .* ...
    mean(trialRole == -1, 2);
capsuleContribution = targetContribution + distractorContribution;
globalContribution = model.globalLoading.^2;
privateContribution = model.privateVariance;
total = capsuleContribution + globalContribution + privateContribution;
area = ["V1"; "V4"];
capsuleFraction = nan(2, 1);
globalFraction = nan(2, 1);
privateFraction = nan(2, 1);
for index = 1:2
    if index == 1
        sites = 1:nV1;
    else
        sites = (nV1 + 1):numel(total);
    end
    capsuleFraction(index) = mean(capsuleContribution(sites) ./ total(sites));
    globalFraction(index) = mean(globalContribution(sites) ./ total(sites));
    privateFraction(index) = mean(privateContribution(sites) ./ total(sites));
end
summary = table(area, capsuleFraction, globalFraction, privateFraction, ...
    'VariableNames', {'Area', 'CapsuleVarianceFraction', ...
    'GlobalVarianceFraction', 'PrivateVarianceFraction'});
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [60 60 1500 880]);
colors = [0.45 0.45 0.45; 0.16 0.48 0.70; ...
    0.91 0.55 0.12; 0.80 0.20 0.14; ...
    0.54 0.42 0.72; 0.26 0.60 0.42];

ax1 = subplot(2, 2, 1);
hold(ax1, 'on');
delta = OUT.heldOutLogLikelihoodPerSite - ...
    OUT.heldOutLogLikelihoodPerSite(:, 1);
means = mean(delta, 1);
sem = std(delta, 0, 1) ./ sqrt(size(delta, 1));
bar(ax1, 1:6, means, 'FaceColor', 'flat', 'CData', colors, ...
    'EdgeColor', 'none');
errorbar(ax1, 1:6, means, sem, 'k.', 'LineWidth', 1.3, ...
    'CapSize', 8);
plot(ax1, xlim(ax1), [0 0], ':', 'Color', [0.3 0.3 0.3]);
set(ax1, 'XTick', 1:6, 'XTickLabel', ...
    {'Private', 'Global', 'Shared', 'Shared + G', ...
    'Separate', 'Separate + G'});
ylabel(ax1, '\Delta held-out log likelihood per site/trial');
title(ax1, 'Model comparison');
styleAxes(ax1);

ax2 = subplot(2, 2, 2);
hold(ax2, 'on');
S = OUT.conditionSummary;
x = 1:3;
width = 0.23;
sharedRows = S.Model == "Shared loading + global";
separateRows = S.Model == "Separate loadings + global";
bar(ax2, x - width, S.ObservedMeanR(sharedRows), width, ...
    'FaceColor', [0.18 0.42 0.68], 'EdgeColor', 'none');
bar(ax2, x, S.PredictedMeanR(sharedRows), width, ...
    'FaceColor', [0.86 0.32 0.15], 'EdgeColor', 'none');
bar(ax2, x + width, S.PredictedMeanR(separateRows), width, ...
    'FaceColor', [0.26 0.60 0.42], 'EdgeColor', 'none');
set(ax2, 'XTick', x, 'XTickLabel', cellstr(S.Condition(sharedRows)));
ylabel(ax2, 'Mean V1-V4 noise correlation, r');
title(ax2, 'Held-out condition means');
legend(ax2, {'Observed', 'Shared predicted', 'Separate predicted'}, ...
    'Location', 'best', 'Box', 'off');
styleAxes(ax2);

ax3 = subplot(2, 2, 3);
hold(ax3, 'on');
conditionNames = ["TT" "DD" "Different"];
conditionColors = [0.82 0.20 0.14; 0.95 0.57 0.10; 0.10 0.38 0.70];
for index = 1:numel(conditionNames)
    rows = OUT.pairPredictionTable.Condition == conditionNames(index) & ...
        OUT.pairPredictionTable.Model == "Separate loadings + global";
    scatter(ax3, OUT.pairPredictionTable.PredictedR(rows), ...
        OUT.pairPredictionTable.ObservedR(rows), 8, ...
        conditionColors(index, :), 'filled', ...
        'MarkerFaceAlpha', 0.12, 'MarkerEdgeAlpha', 0.12);
end
limits = [min([xlim(ax3) ylim(ax3)]) max([xlim(ax3) ylim(ax3)])];
plot(ax3, limits, limits, 'k:', 'LineWidth', 1.2);
xlim(ax3, limits);
ylim(ax3, limits);
xlabel(ax3, 'Predicted pair correlation');
ylabel(ax3, 'Observed held-out pair correlation');
title(ax3, 'Separate-loading pair prediction');
legend(ax3, cellstr(conditionNames), 'Location', 'best', 'Box', 'off');
styleAxes(ax3);

ax4 = subplot(2, 2, 4);
hold(ax4, 'on');
model = OUT.fullModel{strcmp(OUT.modelNames, 'capsuleSeparateGlobal')};
nV1 = numel(OUT.v1Sites);
boxplot(ax4, [model.targetLoading(1:nV1); ...
    model.distractorLoading(1:nV1); ...
    model.targetLoading(nV1 + 1:end); ...
    model.distractorLoading(nV1 + 1:end)], ...
    [ones(nV1, 1); 2 * ones(nV1, 1); ...
    3 * ones(numel(OUT.v4Sites), 1); ...
    4 * ones(numel(OUT.v4Sites), 1)], ...
    'Labels', {'V1 target', 'V1 distractor', ...
    'V4 target', 'V4 distractor'}, ...
    'Colors', [0.84 0.28 0.15; 0.95 0.57 0.10; ...
    0.84 0.28 0.15; 0.95 0.57 0.10], 'Symbol', '');
plot(ax4, xlim(ax4), [0 0], ':', 'Color', [0.3 0.3 0.3]);
ylabel(ax4, 'Fitted loading');
title(ax4, 'Full-data separate target and distractor loadings');
styleAxes(ax4);

sgtitle(fig, {'V1-V4 target/distractor latent-noise model, 300-500 ms', ...
    sprintf(['Exact-stimulus residuals; %d-fold held-out evaluation; ' ...
    '%d V1 and %d V4 sites'], opt.NumOuterFolds, ...
    numel(OUT.v1Sites), numel(OUT.v4Sites))}, ...
    'FontWeight', 'bold', 'FontSize', 15);
annotation(fig, 'textbox', [0.07 0.005 0.88 0.035], 'String', ...
    ['Shared model: w_D = rho_D w_T. Separate model: each site has ' ...
    'independent w_T and w_D. The global factor is not RF-gated.'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 9, 'Color', [0.25 0.25 0.25]);
end

function fig = makeWithinFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [80 80 1500 650]);
areaNames = ["V1-V1" "V4-V4"];
S = OUT.withinConditionSummary;
for areaIndex = 1:numel(areaNames)
    ax = subplot(1, 2, areaIndex);
    hold(ax, 'on');
    shared = S.AreaPair == areaNames(areaIndex) & ...
        S.Model == "Shared loading + global";
    separate = S.AreaPair == areaNames(areaIndex) & ...
        S.Model == "Separate loadings + global";
    x = 1:3;
    width = 0.23;
    bar(ax, x - width, S.ObservedMeanR(shared), width, ...
        'FaceColor', [0.18 0.42 0.68], 'EdgeColor', 'none');
    bar(ax, x, S.PredictedMeanR(shared), width, ...
        'FaceColor', [0.86 0.32 0.15], 'EdgeColor', 'none');
    bar(ax, x + width, S.PredictedMeanR(separate), width, ...
        'FaceColor', [0.26 0.60 0.42], 'EdgeColor', 'none');
    set(ax, 'XTick', x, 'XTickLabel', cellstr(S.Condition(shared)));
    ylabel(ax, 'Mean within-area noise correlation, r');
    title(ax, areaNames(areaIndex));
    ylim(ax, [0 0.16]);
    if areaIndex == 1
        legend(ax, {'Observed', 'Shared predicted', ...
            'Separate predicted'}, 'Location', 'northwest', 'Box', 'off');
    end
    styleAxes(ax);
end
sgtitle(fig, {['Held-out within-area correlations predicted by the ' ...
    'V1-V4 latent-noise model'], ...
    sprintf(['TT, DD, and different capsules; unique non-self pairs; ' ...
    'minimum %d trials'], opt.MinTrialsPerCondition)}, ...
    'FontWeight', 'bold', 'FontSize', 15);
annotation(fig, 'textbox', [0.08 0.015 0.84 0.04], 'String', ...
    ['The model is fitted to full training-trial population activity; ' ...
    'bars summarize predictions for held-out trials.'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 9, 'Color', [0.25 0.25 0.25]);
end

function styleAxes(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 11, 'LineWidth', 1, ...
    'Box', 'off', 'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.12;
end
