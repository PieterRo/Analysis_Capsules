function OUT = Fit_V1_V4_IT_capsule_latent_noise_model_N(varargin)
%FIT_V1_V4_IT_CAPSULE_LATENT_NOISE_MODEL_N Three-area latent noise model.
%
% V1/V4 sites have one capsule loading gated by their target/distractor RF
% role. IT sites load on both object sources. Significant rotational IT
% sites receive an additional cosine-alignment modulation and significant
% proximity sites can receive an RF-distance modulation:
%   L_T = a + b*cos(theta - preference) + d*proximity
%   L_D = a - b*cos(theta - preference) - d*proximity.
% Nested models test both IT terms and one local factor per area.
% All evaluation uses held-out exact-stimulus residual activity.

p = inputParser;
p.addParameter('NumOuterFolds', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('CrossValidationUnit', 'trial', ...
    @(x) ischar(x) || isstring(x));
p.addParameter('SiteSelection', 'all', ...
    @(x) ischar(x) || isstring(x));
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
p.addParameter('NumGCCAComponents', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('RandomSeed', 220926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
opt.CrossValidationUnit = lower(char(string(opt.CrossValidationUnit)));
assert(ismember(opt.CrossValidationUnit, {'trial','quartet'}), ...
    'CrossValidationUnit must be trial or quartet.');
opt.SiteSelection = lower(char(string(opt.SiteSelection)));
assert(ismember(opt.SiteSelection, {'all','attentionsignificant'}), ...
    'SiteSelection must be all or attentionSignificant.');

cfg = config();
sourceFile = fullfile(cfg.repoRoot, 'results', ...
    'Trial_noise_coupling_V1_V4_ITfunctional_N.mat');
preferenceFile = fullfile(cfg.repoRoot, 'results', ...
    'Attention_dprime_rotational_proximity_ITfunctional_N.mat');
gccaFile = fullfile(cfg.resultsDir, ...
    'Communication_subspace_ridge_GCCA_V1_V4_IT_300to500ms_K10_N.mat');
required = {sourceFile, preferenceFile, gccaFile};
for fileIndex = 1:numel(required)
    assert(isfile(required{fileIndex}), 'Missing source %s.', ...
        required{fileIndex});
end

saved = load(sourceFile, 'OUT');
S = saved.OUT;
assert(isequal(double(S.windowSampled(2, :)), [300 499]), ...
    'The response source lacks the expected 300-499 ms samples.');
areaNames = {'V1','V4','IT'};
sourceAreaSites = cellfun(@double, S.areaSites, 'UniformOutput', false);
sourceAreaSize = cellfun(@numel, sourceAreaSites);
assert(isequal(sourceAreaSize, [190 137 159]), ...
    'Unexpected V1/V4/IT site counts.');
sourceAreaIndex = cell(1, 3);
firstSite = 1;
for area = 1:3
    sourceAreaIndex{area} = firstSite:(firstSite + sourceAreaSize(area) - 1);
    firstSite = sourceAreaIndex{area}(end) + 1;
end

functional = IT_functional_inclusion_N();
siteMask = cellfun(@(x) true(numel(x), 1), sourceAreaSites, ...
    'UniformOutput', false);
if strcmp(opt.SiteSelection, 'attentionsignificant')
    attentionV1 = load(fullfile(cfg.resultsDir, ...
        'OUT_attention_modulation_3bin_timeIdx3.mat'), 'OUT');
    attentionV4 = load(fullfile(cfg.resultsDir, ...
        'OUT_attention_modulation_V4_N_3bin_timeIdx3.mat'), 'OUT');
    siteMask{1} = lowerAttentionMask( ...
        attentionV1.OUT, sourceAreaSites{1});
    siteMask{2} = lowerAttentionMask( ...
        attentionV4.OUT, sourceAreaSites{2} - 512);
    [mappedSourceIT, sourceFunctionalPosition] = ismember( ...
        sourceAreaSites{3}, double(functional.siteIndexGlobal(:)));
    assert(all(mappedSourceIT), ...
        'An IT source site is absent from functional inclusion.');
    siteMask{3} = logical( ...
        functional.attention(sourceFunctionalPosition));
end
areaSites = cell(1, 3);
selectedSourceColumn = [];
for area = 1:3
    areaSites{area} = sourceAreaSites{area}(siteMask{area});
    selectedSourceColumn = [selectedSourceColumn, ...
        sourceAreaIndex{area}(siteMask{area}')]; %#ok<AGROW>
end
areaSize = cellfun(@numel, areaSites);
areaIndex = cell(1, 3);
firstSite = 1;
for area = 1:3
    areaIndex{area} = firstSite:(firstSite + areaSize(area) - 1);
    firstSite = areaIndex{area}(end) + 1;
end

trialIndex = double(S.trialIndex(:));
stimulus = double(S.stimulus(:));
response = double(S.windowMeanResponse(selectedSourceColumn, :, 2))';
assert(size(response, 1) == numel(stimulus) && ...
    size(response, 2) == sum(areaSize) && all(isfinite(response(:))), ...
    'Response dimensions or values are invalid.');

[stimulusValues, ~, stimulusGroup] = unique(stimulus, 'sorted');
repetitions = accumarray(stimulusGroup, 1);
keepStimulus = repetitions >= opt.MinStimulusRepetitions;
keepTrial = keepStimulus(stimulusGroup);
excludedStimulus = stimulusValues(~keepStimulus);
trialIndex = trialIndex(keepTrial);
stimulus = stimulus(keepTrial);
response = response(keepTrial, :);
quartet = stimulusToQuartet(stimulus);

geometryV1 = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'Tall_V1');
geometryV4 = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
lowerRole = capsuleRoles(geometryV1.Tall_V1, geometryV4.Tall_V4, ...
    areaSites{1}, areaSites{2});

preferenceSaved = load(preferenceFile, 'OUT');
preferenceSaved = preferenceSaved.OUT;
[mappedPreference, preferencePosition] = ismember(areaSites{3}, ...
    double(preferenceSaved.globalSites(:)));
assert(all(mappedPreference), ...
    'An IT site is absent from the preference source.');
itPreferenceDeg = double( ...
    preferenceSaved.directionPreferenceDeg(preferencePosition));
[mappedIT, functionalPosition] = ismember(areaSites{3}, ...
    double(functional.siteIndexGlobal(:)));
assert(all(mappedIT), 'An IT response site is absent from functional inclusion.');
itRotationalSignificant = logical( ...
    functional.attentionDirection(functionalPosition));
itProximitySignificant = logical( ...
    functional.attentionDistance(functionalPosition));
assert(all(isfinite(itPreferenceDeg)) && ...
    nnz(itRotationalSignificant) == 80, ...
    'Unexpected IT preference or rotational-significance values.');

attentionGeometry = load(fullfile(cfg.matDir, ...
    'Attention_TargetSide_DistanceControl_IT_N.mat'), 'OUT');
targetDirectionByQuartet = double( ...
    attentionGeometry.OUT.QuartetTable.targetDirDeg(:));
itAlignment = alignmentByStimulus(itPreferenceDeg, ...
    targetDirectionByQuartet, 384);
proximityBySiteQuartet = double( ...
    attentionGeometry.OUT.targetAdvPx(functionalPosition, :));
itProximity = proximityByStimulus(proximityBySiteQuartet, 384);
hasRFcenter = any(isfinite(proximityBySiteQuartet), 2);
assert(nnz(itProximitySignificant) == 98 && ...
    all(hasRFcenter(itProximitySignificant)), ...
    'Unexpected IT proximity-significance or RF-center values.');

meta = struct();
meta.areaNames = areaNames;
meta.areaSites = areaSites;
meta.areaSize = areaSize;
meta.areaIndex = areaIndex;
meta.nSites = sum(areaSize);
meta.nLower = areaSize(1) + areaSize(2);
meta.lowerRole = lowerRole;
meta.itAlignment = itAlignment;
meta.itRotationalSignificant = itRotationalSignificant;
meta.itProximity = itProximity;
meta.itProximitySignificant = itProximitySignificant;

gccaSaved = load(gccaFile, 'OUT');
G = gccaSaved.OUT;
assert(isequal(trialIndex, double(G.trialIndex(:))) && ...
    isequal(stimulus, double(G.stimulus(:))), ...
    'Latent-model and GCCA common trial sets differ.');
assert(opt.NumGCCAComponents <= ...
    size(G.crossValidatedPairwiseCorrelation, 1), ...
    'Requested GCCA components exceed the saved result.');

nTrials = numel(stimulus);
fprintf(['Three-area capsule model: %d trials, %d stimuli; %d V1, ' ...
    '%d V4, %d IT sites; %d rotational and %d proximity IT sites.\n'], ...
    nTrials, numel(unique(stimulus)), areaSize, ...
    nnz(itRotationalSignificant), nnz(itProximitySignificant));

modelNames = {'private', 'common', 'commonAlignment', 'commonProximity', ...
    'commonAlignmentProximity', 'commonLocal', ...
    'commonAlignmentLocal', 'commonProximityLocal', ...
    'commonAlignmentProximityLocal'};
nModels = numel(modelNames);
if strcmp(opt.CrossValidationUnit, 'trial')
    outerFold = stimulusBalancedFolds(stimulus, opt.NumOuterFolds, ...
        opt.RandomSeed);
    assert(isequal(outerFold, double(G.outerFold(:))), ...
        'Latent-model folds do not match the saved GCCA folds.');
    crossValidationLabel = 'trial-held-out';
else
    outerFold = groupBalancedFolds(quartet, opt.NumOuterFolds, ...
        opt.RandomSeed);
    assert(all(arrayfun(@(q) numel(unique(outerFold(quartet == q))) == 1, ...
        unique(quartet))), 'A quartet was split across folds.');
    crossValidationLabel = 'quartet-held-out';
end
heldOutLogLikelihoodPerSite = nan(opt.NumOuterFolds, nModels);
foldModel = cell(opt.NumOuterFolds, nModels);
crossValidatedResidual = nan(size(response));
predictedCorrelationSum = zeros(meta.nSites);
predictedCorrelationN = 0;
conditionPrediction = initializeConditionPrediction(meta);
modelGCCAScore = cell(1, 3);
actualGCCAScore = cell(1, 3);
for area = 1:3
    modelGCCAScore{area} = nan(nTrials, opt.NumGCCAComponents);
    actualGCCAScore{area} = nan(nTrials, opt.NumGCCAComponents);
end

timer = tic;
for fold = 1:opt.NumOuterFolds
    isTest = outerFold == fold;
    isTrain = ~isTest;
    D = prepareFold(response, stimulus, isTrain, isTest, ...
        opt.CrossValidationUnit);
    crossValidatedResidual(isTest, :) = D.test;
    fprintf('Outer fold %d/%d: %d train, %d held-out trials.\n', ...
        fold, opt.NumOuterFolds, nnz(isTrain), nnz(isTest));
    for modelIndex = 1:nModels
        model = fitModel(D.train, stimulus(isTrain), meta, ...
            modelNames{modelIndex}, opt, ...
            opt.RandomSeed + 1000 * fold + modelIndex);
        heldOutLogLikelihood = modelLogLikelihood( ...
            D.test, stimulus(isTest), meta, model);
        heldOutLogLikelihoodPerSite(fold, modelIndex) = ...
            heldOutLogLikelihood / numel(D.test);
        foldModel{fold, modelIndex} = model;
        fprintf('  %-22s iter %3d, test LL/site %.6f\n', ...
            modelNames{modelIndex}, model.numIterations, ...
            heldOutLogLikelihoodPerSite(fold, modelIndex));
    end

    elapsed = toc(timer);
    remaining = elapsed * (opt.NumOuterFolds / fold - 1);
    fprintf('Completed fold %d/%d; elapsed %.1f min, ETA %.1f min.\n', ...
        fold, opt.NumOuterFolds, elapsed / 60, remaining / 60);
end
assert(all(isfinite(crossValidatedResidual(:))), ...
    'Held-out residual matrix is incomplete.');

[~, selectedModelIndex] = max(mean(heldOutLogLikelihoodPerSite, 1));
selectedModelName = modelNames{selectedModelIndex};
fprintf('Cross-validated prediction model: %s.\n', selectedModelName);
for fold = 1:opt.NumOuterFolds
    isTest = outerFold == fold;
    isTrain = ~isTest;
    D = prepareFold(response, stimulus, isTrain, isTest, ...
        opt.CrossValidationUnit);
    selectedModel = foldModel{fold, selectedModelIndex};
    [predictedCorrelationSum, predictedCorrelationN, ...
        conditionPrediction] = accumulatePredictions( ...
        predictedCorrelationSum, predictedCorrelationN, ...
        conditionPrediction, selectedModel, stimulus(isTest), meta);

    trainCovariance = averageModelCovariance( ...
        selectedModel, stimulus(isTrain), meta);
    if strcmp(opt.CrossValidationUnit, 'trial')
        ridge = double(G.outerSelectedRidge(fold));
    else
        ridge = double(G.finalRidge);
    end
    coefficient = fitGCCAFromCovariance(trainCovariance, meta, ridge, ...
        opt.NumGCCAComponents);
    dataCovariance = (D.train' * D.train) / max(size(D.train, 1) - 1, 1);
    actualCoefficient = fitGCCAFromCovariance(dataCovariance, meta, ridge, ...
        opt.NumGCCAComponents);
    for area = 1:3
        index = meta.areaIndex{area};
        scoreVariance = diag(coefficient{area}' * ...
            trainCovariance(index, index) * coefficient{area});
        scoreScale = sqrt(max(scoreVariance(:)', eps));
        modelGCCAScore{area}(isTest, :) = ...
            (D.test(:, index) * coefficient{area}) ./ scoreScale;
        actualScoreVariance = diag(actualCoefficient{area}' * ...
            dataCovariance(index, index) * actualCoefficient{area});
        actualScoreScale = sqrt(max(actualScoreVariance(:)', eps));
        actualGCCAScore{area}(isTest, :) = ...
            (D.test(:, index) * actualCoefficient{area}) ./ ...
            actualScoreScale;
    end
end
for area = 1:3
    assert(all(isfinite(modelGCCAScore{area}(:))), ...
        'Model-directed GCCA scores are incomplete.');
    assert(all(isfinite(actualGCCAScore{area}(:))), ...
        'Data-driven GCCA scores are incomplete.');
end

observedCorrelation = corr(crossValidatedResidual, 'Type', 'Pearson');
predictedCorrelation = predictedCorrelationSum / predictedCorrelationN;
[observedMeanMatrix, predictedMeanMatrix, pairPredictionMatrix] = ...
    summarizeAreaPairCorrelations(observedCorrelation, ...
    predictedCorrelation, meta);
[observedCondition, predictedCondition, conditionSummary] = ...
    finishConditionPredictions(crossValidatedResidual, stimulus, ...
    conditionPrediction, meta, opt.MinTrialsPerCondition);

modelGCCACorrelation = pairwiseCorrelations(modelGCCAScore);
actualGCCACorrelation = pairwiseCorrelations(actualGCCAScore);
component = (1:opt.NumGCCAComponents)';
gccaSummary = table(component, ...
    actualGCCACorrelation(:, 1), modelGCCACorrelation(:, 1), ...
    actualGCCACorrelation(:, 2), modelGCCACorrelation(:, 2), ...
    actualGCCACorrelation(:, 3), modelGCCACorrelation(:, 3), ...
    'VariableNames', {'Component', 'ActualV1V4', 'ModelV1V4', ...
    'ActualV1IT', 'ModelV1IT', 'ActualV4IT', 'ModelV4IT'});

fullResidual = residualizeFullData(response, stimulus);
[fullStandardized, fullScale] = standardizeResidual(fullResidual);
fullModels = cell(nModels, 1);
fprintf('Fitting final full-data models.\n');
for modelIndex = 1:nModels
    fullModels{modelIndex} = fitModel(fullStandardized, stimulus, meta, ...
        modelNames{modelIndex}, opt, opt.RandomSeed + 50000 + modelIndex);
    fprintf('  %-22s iter %3d, LL/site %.6f\n', ...
        modelNames{modelIndex}, fullModels{modelIndex}.numIterations, ...
        fullModels{modelIndex}.logLikelihood / numel(fullStandardized));
end

deltaFromPrivate = heldOutLogLikelihoodPerSite - ...
    heldOutLogLikelihoodPerSite(:, 1);
modelSummary = table(string(modelNames(:)), ...
    mean(heldOutLogLikelihoodPerSite, 1)', ...
    (std(heldOutLogLikelihoodPerSite, 0, 1) ./ ...
    sqrt(opt.NumOuterFolds))', mean(deltaFromPrivate, 1)', ...
    (std(deltaFromPrivate, 0, 1) ./ sqrt(opt.NumOuterFolds))', ...
    'VariableNames', {'Model', 'HeldOutLogLikelihoodPerSite', ...
    'HeldOutLogLikelihoodPerSiteSEM', 'DeltaFromPrivatePerSite', ...
    'DeltaFromPrivatePerSiteSEM'});

OUT = struct();
OUT.description = ['Three-area Gaussian latent-noise model with common ' ...
    'target, distractor, and global factors; optional IT rotational ' ...
    'alignment, IT RF proximity, and one local factor per area.'];
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.sampledWindow = [300 499];
OUT.sourceFile = sourceFile;
OUT.preferenceFile = preferenceFile;
OUT.gccaFile = gccaFile;
OUT.areaNames = areaNames;
OUT.areaSites = areaSites;
OUT.areaIndex = areaIndex;
OUT.siteSelection = opt.SiteSelection;
if strcmp(opt.SiteSelection, 'attentionsignificant')
    OUT.siteSelectionLabel = 'attention-significant';
    OUT.siteSelectionDefinition = ['V1/V4 p(T-D)<0.05 with positive ' ...
        'T-D d-prime; IT significant direction or distance effect.'];
else
    OUT.siteSelectionLabel = 'all functional';
    OUT.siteSelectionDefinition = ['All V1/V4 source sites and all ' ...
        'functionally included IT sites.'];
end
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.excludedStimulusLowRepetition = excludedStimulus;
OUT.lowerRole = lowerRole;
OUT.itPreferenceDeg = itPreferenceDeg;
OUT.itRotationalSignificant = itRotationalSignificant;
OUT.itAlignment = itAlignment;
OUT.itProximitySignificant = itProximitySignificant;
OUT.itProximity = itProximity;
OUT.ITDefinition = ['All functionally included IT sites have a baseline ' ...
    'loading on both object sources. The 80 direction-significant sites ' ...
    'add opposite target/distractor cosine modulation around their fixed ' ...
    'preferred attention direction. The 98 distance-significant sites add ' ...
    'opposite target/distractor modulation according to standardized RF ' ...
    'proximity to the two curves.'];
OUT.localFactorDefinition = ['Optional independent V1, V4, and IT factors ' ...
    'have site-specific loadings and cannot produce cross-area covariance.'];
if strcmp(opt.CrossValidationUnit, 'trial')
    OUT.residualization = ['Exact-stimulus means and site residual scales ' ...
        'are estimated from training repetitions in every fold.'];
else
    OUT.residualization = ['Training and held-out responses are separately ' ...
        'centered on their exact-stimulus means because held-out quartets ' ...
        'contain unseen stimuli. Site scales are estimated from training ' ...
        'quartets only.'];
end
OUT.crossValidationUnit = opt.CrossValidationUnit;
OUT.crossValidationLabel = crossValidationLabel;
OUT.modelNames = modelNames;
OUT.selectedModelIndex = selectedModelIndex;
OUT.selectedModelName = selectedModelName;
OUT.outerFold = outerFold;
OUT.heldOutLogLikelihoodPerSite = heldOutLogLikelihoodPerSite;
OUT.modelSummary = modelSummary;
OUT.foldModel = foldModel;
OUT.fullModels = fullModels;
OUT.fullDataResidualScale = fullScale;
OUT.crossValidatedResidual = crossValidatedResidual;
OUT.observedCorrelation = observedCorrelation;
OUT.predictedCorrelation = predictedCorrelation;
OUT.observedMeanCorrelation = observedMeanMatrix;
OUT.predictedMeanCorrelation = predictedMeanMatrix;
OUT.pairPredictionCorrelation = pairPredictionMatrix;
OUT.observedConditionCorrelation = observedCondition;
OUT.predictedConditionCorrelation = predictedCondition;
OUT.conditionSummary = conditionSummary;
OUT.actualGCCACorrelation = actualGCCACorrelation;
OUT.actualGCCAScore = actualGCCAScore;
OUT.modelDirectedGCCACorrelation = modelGCCACorrelation;
OUT.modelDirectedGCCAScore = modelGCCAScore;
OUT.gccaSummary = gccaSummary;
OUT.options = opt;

stem = 'V1_V4_IT_capsule_latent_noise_model_300to500ms_ITrotationProximity';
if strcmp(opt.CrossValidationUnit, 'quartet')
    stem = [stem '_quartetHeldOut'];
end
if strcmp(opt.SiteSelection, 'attentionsignificant')
    stem = [stem '_attentionSignificant'];
end
stem = [stem '_N'];
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.modelSummaryFile = fullfile(cfg.resultsDir, ...
    [stem '_model_comparison.csv']);
OUT.conditionSummaryFile = fullfile(cfg.resultsDir, ...
    [stem '_condition_predictions.csv']);
OUT.gccaSummaryFile = fullfile(cfg.resultsDir, ...
    [stem '_GCCA_predictions.csv']);
OUT.correlationFigureFile = fullfile(cfg.resultsDir, ...
    [stem '_correlations.png']);
OUT.gccaFigureFile = fullfile(cfg.resultsDir, [stem '_GCCA.png']);

correlationFig = [];
gccaFig = [];
if opt.MakeFigure
    correlationFig = makeCorrelationFigure(OUT, opt);
    gccaFig = makeGCCAFigure(OUT, opt);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(modelSummary, OUT.modelSummaryFile);
    writetable(conditionSummary, OUT.conditionSummaryFile);
    writetable(gccaSummary, OUT.gccaSummaryFile);
    if ~isempty(correlationFig)
        print(correlationFig, OUT.correlationFigureFile, '-dpng', '-r220');
        print(gccaFig, OUT.gccaFigureFile, '-dpng', '-r220');
    end
    fprintf('Saved %s\nSaved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.modelSummaryFile, OUT.conditionSummaryFile, ...
        OUT.gccaSummaryFile);
    if ~isempty(correlationFig)
        fprintf('Saved %s\nSaved %s\n', OUT.correlationFigureFile, ...
            OUT.gccaFigureFile);
    end
end
if ~isempty(correlationFig) && ~opt.Visible
    close(correlationFig);
    close(gccaFig);
elseif ~isempty(correlationFig)
    OUT.correlationFigure = correlationFig;
    OUT.gccaFigure = gccaFig;
end

fprintf('\nHeld-out model comparison:\n');
disp(modelSummary);
fprintf('Observed overall mean correlations:\n');
disp(array2table(observedMeanMatrix, 'VariableNames', areaNames, ...
    'RowNames', areaNames));
fprintf('Predicted overall mean correlations:\n');
disp(array2table(predictedMeanMatrix, 'VariableNames', areaNames, ...
    'RowNames', areaNames));
fprintf('Capsule-condition predictions:\n');
disp(conditionSummary);
fprintf('GCCA correlations, actual then model-directed:\n');
disp(gccaSummary);
end

function selected = lowerAttentionMask(attention, localSites)
pValue = double(attention.pValueTD(localSites));
dprime = double(attention.dprime(localSites));
selected = isfinite(pValue) & pValue < 0.05 & ...
    isfinite(dprime) & dprime > 0;
selected = selected(:);
end

function roles = capsuleRoles(TallV1, TallV4, v1Sites, v4Sites)
nStimuli = numel(TallV1);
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

function alignment = alignmentByStimulus(preference, thetaByQuartet, nStimuli)
stimulus = (1:nStimuli)';
classSign = ones(nStimuli, 1);
classSign(mod(stimulus, 2) == 0) = -1;
quartet = stimulusToQuartet(stimulus);
theta = mod(thetaByQuartet(quartet) + 180 * (classSign < 0), 360);
alignment = cosd(preference(:) - theta(:)');
end

function proximity = proximityByStimulus(bySiteQuartet, nStimuli)
standardized = zeros(size(bySiteQuartet));
for site = 1:size(bySiteQuartet, 1)
    value = double(bySiteQuartet(site, :));
    valid = isfinite(value);
    if nnz(valid) < 2
        continue;
    end
    scale = std(value(valid), 0);
    if isfinite(scale) && scale > eps
        standardized(site, valid) = ...
            (value(valid) - mean(value(valid))) / scale;
    end
end
stimulus = (1:nStimuli)';
classSign = ones(nStimuli, 1);
classSign(mod(stimulus, 2) == 0) = -1;
quartet = stimulusToQuartet(stimulus);
proximity = standardized(:, quartet) .* classSign';
end

function quartet = stimulusToQuartet(stimulus)
block = floor((stimulus - 1) / 8);
withinBlock = mod(stimulus - 1, 8) + 1;
quartet = 2 * block + 1 + ...
    (withinBlock >= 3 & withinBlock <= 4 | ...
    withinBlock >= 7 & withinBlock <= 8);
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
end

function fold = groupBalancedFolds(group, nFolds, seed)
rng(seed, 'twister');
[groupValue, ~, groupIndex] = unique(group(:), 'sorted');
groupCount = accumarray(groupIndex, 1);
randomTieBreaker = rand(numel(groupValue), 1);
[~, order] = sortrows([-groupCount, randomTieBreaker], [1 2]);
foldLoad = zeros(nFolds, 1);
groupFold = zeros(numel(groupValue), 1);
for orderIndex = 1:numel(order)
    groupNumber = order(orderIndex);
    candidate = find(foldLoad == min(foldLoad));
    selected = candidate(randi(numel(candidate)));
    groupFold(groupNumber) = selected;
    foldLoad(selected) = foldLoad(selected) + groupCount(groupNumber);
end
fold = groupFold(groupIndex);
end

function D = prepareFold(response, stimulus, trainMask, testMask, unit)
if strcmp(unit, 'trial')
    [trainResidual, testResidual] = residualizeByTrainingStimulus( ...
        response, stimulus, trainMask, testMask);
else
    trainResidual = residualizeSubset( ...
        response(trainMask, :), stimulus(trainMask));
    testResidual = residualizeSubset( ...
        response(testMask, :), stimulus(testMask));
end
trainMean = mean(trainResidual, 1);
trainScale = std(trainResidual, 0, 1);
trainScale(~isfinite(trainScale) | trainScale <= eps) = 1;
D.train = (trainResidual - trainMean) ./ trainScale;
D.test = (testResidual - trainMean) ./ trainScale;
assert(all(isfinite(D.train(:))) && all(isfinite(D.test(:))), ...
    'Fold standardization produced non-finite values.');
end

function residual = residualizeSubset(response, stimulus)
residual = nan(size(response));
for value = unique(stimulus(:))'
    rows = stimulus == value;
    residual(rows, :) = response(rows, :) - mean(response(rows, :), 1);
end
assert(all(isfinite(residual(:))), ...
    'Within-subset exact-stimulus residualization failed.');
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
    assert(any(localTrain), 'Stimulus %d lacks a training trial.', value);
    average = mean(response(trainRows(localTrain), :), 1);
    trainResidual(localTrain, :) = response(trainRows(localTrain), :) - average;
    testResidual(localTest, :) = response(testRows(localTest), :) - average;
end
end

function residual = residualizeFullData(response, stimulus)
residual = nan(size(response));
for value = unique(stimulus(:))'
    rows = stimulus == value;
    residual(rows, :) = response(rows, :) - mean(response(rows, :), 1);
end
end

function [standardized, scale] = standardizeResidual(residual)
scale = std(residual, 0, 1);
scale(~isfinite(scale) | scale <= eps) = 1;
standardized = residual ./ scale;
end

function model = fitModel(X, stimulus, meta, modelName, opt, seed)
rng(seed, 'twister');
[nTrials, nSites] = size(X);
hasCommon = ~strcmp(modelName, 'private');
hasAlignment = contains(modelName, 'Alignment');
hasProximity = contains(modelName, 'Proximity');
hasLocal = contains(modelName, 'Local');
siteVariance = mean(X.^2, 1)';
varianceFloor = max(opt.PrivateVarianceFloorFraction * ...
    median(siteVariance(siteVariance > 0)), eps);
model = struct();
model.name = modelName;
model.hasCommon = hasCommon;
model.hasAlignment = hasAlignment;
model.hasProximity = hasProximity;
model.hasLocal = hasLocal;
model.privateVariance = max(0.75 * siteVariance, varianceFloor);
model.lowerLoading = zeros(meta.nLower, 1);
model.distractorScale = 1;
model.itBaselineLoading = zeros(meta.areaSize(3), 1);
model.itAlignmentLoading = zeros(meta.areaSize(3), 1);
model.itProximityLoading = zeros(meta.areaSize(3), 1);
model.globalLoading = zeros(nSites, 1);
model.localLoading = zeros(nSites, 1);
if hasCommon
    model.lowerLoading = 0.20 * sqrt(max( ...
        siteVariance(1:meta.nLower), varianceFloor));
    model.itBaselineLoading = 0.12 * sqrt(max( ...
        siteVariance(meta.areaIndex{3}), varianceFloor));
    if hasAlignment
        model.itAlignmentLoading(meta.itRotationalSignificant) = ...
            0.03 * sqrt(max(siteVariance(meta.areaIndex{3}( ...
            meta.itRotationalSignificant)), varianceFloor));
    end
    if hasProximity
        model.itProximityLoading(meta.itProximitySignificant) = ...
            0.03 * sqrt(max(siteVariance(meta.areaIndex{3}( ...
            meta.itProximitySignificant)), varianceFloor));
    end
    model.globalLoading = 0.15 * sqrt(max(siteVariance, varianceFloor));
end
if hasLocal
    model.localLoading = 0.08 * sqrt(max(siteVariance, varianceFloor));
end

if ~hasCommon
    model.privateVariance = max(mean(X.^2, 1)', varianceFloor);
    model.logLikelihood = modelLogLikelihood(X, stimulus, meta, model);
    model.logLikelihoodHistory = model.logLikelihood;
    model.numIterations = 1;
    model.converged = true;
    model.varianceFloor = varianceFloor;
    return;
end

previous = -Inf;
history = nan(opt.MaxIterations, 1);
for iteration = 1:opt.MaxIterations
    stats = expectationStatistics(X, stimulus, meta, model);
    history(iteration) = stats.logLikelihood;
    model = maximizeParameters(stats, meta, model, varianceFloor, nTrials);
    if iteration >= 5 && isfinite(previous)
        relativeChange = abs(history(iteration) - previous) / ...
            max(abs(previous), 1);
        if relativeChange < opt.Tolerance
            break;
        end
    end
    previous = history(iteration);
end
model.logLikelihood = modelLogLikelihood(X, stimulus, meta, model);
model.logLikelihoodHistory = history(1:iteration);
model.numIterations = iteration;
model.converged = iteration < opt.MaxIterations;
model.varianceFloor = varianceFloor;
end

function stats = expectationStatistics(X, stimulus, meta, model)
[~, nSites] = size(X);
stats = initializeStatistics(meta, nSites);
stats.sumX2 = sum(X.^2, 1)';
inversePrivate = 1 ./ model.privateVariance;
baseLogDet = sum(log(model.privateVariance));
constant = nSites * log(2 * pi);
for value = unique(stimulus(:))'
    rows = stimulus == value;
    Xs = X(rows, :);
    n = size(Xs, 1);
    loading = buildLoadings(model, value, meta);
    precision = eye(size(loading, 2)) + ...
        loading' * (inversePrivate .* loading);
    posteriorCovariance = invSymmetric(precision);
    projected = (Xs .* inversePrivate') * loading;
    posteriorMean = projected * posteriorCovariance;
    secondMoment = n * posteriorCovariance + ...
        posteriorMean' * posteriorMean;
    xLatent = Xs' * posteriorMean;
    quadratic = sum((Xs.^2) .* inversePrivate', 2) - ...
        sum((projected * posteriorCovariance) .* projected, 2);
    stats.logLikelihood = stats.logLikelihood - 0.5 * ...
        sum(constant + baseLogDet + logDetPositive(precision) + quadratic);
    stats = addStatistics(stats, xLatent, secondMoment, value, meta, model);
end
end

function S = initializeStatistics(meta, nSites)
z = zeros(meta.nLower, 1);
zi = zeros(meta.areaSize(3), 1);
S = struct('sumX2', zeros(nSites, 1), 'logLikelihood', 0, ...
    'sumXG', zeros(nSites, 1), 'sumXL', zeros(nSites, 1), ...
    'sumGG', 0, 'sumLL', zeros(3, 1), 'sumGL', zeros(3, 1), ...
    'sumXZT', z, 'sumXZD', z, 'sumZT2', z, 'sumZD2', z, ...
    'sumZTG', z, 'sumZDG', z, 'sumZTL', z, 'sumZDL', z, ...
    'sumXA', zi, 'sumXB', zi, 'sumBB', zi, 'sumAB', zi, ...
    'sumBG', zi, 'sumBL', zi, 'sumXC', zi, 'sumCC', zi, ...
    'sumAC', zi, 'sumBC', zi, 'sumCG', zi, 'sumCL', zi, ...
    'sumAA', 0, 'sumAG', 0, 'sumAL', 0);
end

function S = addStatistics(S, xLatent, E, stimulus, meta, model)
S.sumXG = S.sumXG + xLatent(:, 3);
S.sumGG = S.sumGG + E(3, 3);
if model.hasLocal
    for area = 1:3
        index = meta.areaIndex{area};
        localColumn = 3 + area;
        S.sumXL(index) = S.sumXL(index) + xLatent(index, localColumn);
        S.sumLL(area) = S.sumLL(area) + E(localColumn, localColumn);
        S.sumGL(area) = S.sumGL(area) + E(3, localColumn);
    end
end

role = double(meta.lowerRole(:, stimulus));
target = role == 1;
distractor = role == -1;
S.sumXZT(target) = S.sumXZT(target) + xLatent(target, 1);
S.sumXZD(distractor) = S.sumXZD(distractor) + xLatent(distractor, 2);
S.sumZT2(target) = S.sumZT2(target) + E(1, 1);
S.sumZD2(distractor) = S.sumZD2(distractor) + E(2, 2);
S.sumZTG(target) = S.sumZTG(target) + E(1, 3);
S.sumZDG(distractor) = S.sumZDG(distractor) + E(2, 3);
if model.hasLocal
    for area = 1:2
        index = meta.areaIndex{area};
        local = 3 + area;
        areaTarget = index(role(index) == 1);
        areaDistractor = index(role(index) == -1);
        S.sumZTL(areaTarget) = S.sumZTL(areaTarget) + E(1, local);
        S.sumZDL(areaDistractor) = S.sumZDL(areaDistractor) + E(2, local);
    end
end

it = meta.areaIndex{3};
c = meta.itAlignment(:, stimulus);
p = meta.itProximity(:, stimulus);
S.sumXA = S.sumXA + xLatent(it, 1) + xLatent(it, 2);
S.sumXB = S.sumXB + c .* (xLatent(it, 1) - xLatent(it, 2));
S.sumXC = S.sumXC + p .* (xLatent(it, 1) - xLatent(it, 2));
S.sumAA = S.sumAA + E(1, 1) + E(2, 2) + 2 * E(1, 2);
opponentVariance = E(1, 1) + E(2, 2) - 2 * E(1, 2);
S.sumBB = S.sumBB + c.^2 * opponentVariance;
S.sumCC = S.sumCC + p.^2 * opponentVariance;
S.sumAB = S.sumAB + c * (E(1, 1) - E(2, 2));
S.sumAC = S.sumAC + p * (E(1, 1) - E(2, 2));
S.sumBC = S.sumBC + c .* p * opponentVariance;
S.sumAG = S.sumAG + E(1, 3) + E(2, 3);
S.sumBG = S.sumBG + c * (E(1, 3) - E(2, 3));
S.sumCG = S.sumCG + p * (E(1, 3) - E(2, 3));
if model.hasLocal
    local = 6;
    S.sumAL = S.sumAL + E(1, local) + E(2, local);
    S.sumBL = S.sumBL + c * (E(1, local) - E(2, local));
    S.sumCL = S.sumCL + p * (E(1, local) - E(2, local));
end
end

function model = maximizeParameters(S, meta, model, varianceFloor, nTrials)
for coordinate = 1:2
    [model.lowerLoading, lowerGlobal, lowerLocal, ~] = ...
        solveLowerSites(S, meta, model, varianceFloor);
    model.globalLoading(1:meta.nLower) = lowerGlobal;
    model.localLoading(1:meta.nLower) = lowerLocal;
    model.distractorScale = updateDistractorScale( ...
        S, meta, model, lowerGlobal, lowerLocal);
end
[model.lowerLoading, lowerGlobal, lowerLocal, lowerSSE] = ...
    solveLowerSites(S, meta, model, varianceFloor);
model.globalLoading(1:meta.nLower) = lowerGlobal;
model.localLoading(1:meta.nLower) = lowerLocal;

[itBaseline, itAlignment, itProximity, itGlobal, itLocal, itSSE] = ...
    solveITSites(S, meta, model, varianceFloor);
model.itBaselineLoading = itBaseline;
model.itAlignmentLoading = itAlignment;
model.itProximityLoading = itProximity;
model.globalLoading(meta.areaIndex{3}) = itGlobal;
model.localLoading(meta.areaIndex{3}) = itLocal;
model.privateVariance = max([lowerSSE; itSSE] / nTrials, varianceFloor);
end

function [w, g, h, sse] = solveLowerSites(S, meta, model, floorValue)
n = meta.nLower;
w = zeros(n, 1);
g = zeros(n, 1);
h = zeros(n, 1);
sse = zeros(n, 1);
rho = model.distractorScale;
for site = 1:n
    area = 1 + (site > meta.areaSize(1));
    hh = S.sumZT2(site) + rho^2 * S.sumZD2(site);
    xh = S.sumXZT(site) + rho * S.sumXZD(site);
    hg = S.sumZTG(site) + rho * S.sumZDG(site);
    if model.hasLocal
        hl = S.sumZTL(site) + rho * S.sumZDL(site);
        normal = [hh hg hl; hg S.sumGG S.sumGL(area); ...
            hl S.sumGL(area) S.sumLL(area)];
        rhs = [xh; S.sumXG(site); S.sumXL(site)];
    else
        normal = [hh hg; hg S.sumGG];
        rhs = [xh; S.sumXG(site)];
    end
    beta = stableSolve(normal, rhs, floorValue);
    w(site) = beta(1);
    g(site) = beta(2);
    if model.hasLocal
        h(site) = beta(3);
    end
    sse(site) = S.sumX2(site) - 2 * beta' * rhs + beta' * normal * beta;
end
end

function rho = updateDistractorScale(S, meta, model, g, h)
w = model.lowerLoading;
psi = model.privateVariance(1:meta.nLower);
adjusted = S.sumXZD - g .* S.sumZDG;
if model.hasLocal
    adjusted = adjusted - h .* S.sumZDL;
end
numerator = sum((w ./ psi) .* adjusted);
denominator = sum((w.^2 ./ psi) .* S.sumZD2);
if denominator <= eps || ~isfinite(numerator)
    rho = model.distractorScale;
else
    rho = min(5, max(0.2, abs(numerator / denominator)));
end
end

function [a, b, d, g, h, sse] = solveITSites( ...
        S, meta, model, floorValue)
n = meta.areaSize(3);
a = zeros(n, 1);
b = zeros(n, 1);
d = zeros(n, 1);
g = zeros(n, 1);
h = zeros(n, 1);
sse = zeros(n, 1);
globalArea = 3;
for site = 1:n
    useAlignment = model.hasAlignment && ...
        meta.itRotationalSignificant(site);
    useProximity = model.hasProximity && ...
        meta.itProximitySignificant(site);

    normal = zeros(5);
    rhs = zeros(5, 1);
    nParameter = 1;
    normal(1, 1) = S.sumAA;
    rhs(1) = S.sumXA(site);
    alignmentIndex = 0;
    proximityIndex = 0;
    if useAlignment
        nParameter = nParameter + 1;
        alignmentIndex = nParameter;
        normal(1, alignmentIndex) = S.sumAB(site);
        normal(alignmentIndex, 1) = S.sumAB(site);
        normal(alignmentIndex, alignmentIndex) = S.sumBB(site);
        rhs(alignmentIndex) = S.sumXB(site);
    end
    if useProximity
        nParameter = nParameter + 1;
        proximityIndex = nParameter;
        normal(1, proximityIndex) = S.sumAC(site);
        normal(proximityIndex, 1) = S.sumAC(site);
        if useAlignment
            normal(alignmentIndex, proximityIndex) = S.sumBC(site);
            normal(proximityIndex, alignmentIndex) = S.sumBC(site);
        end
        normal(proximityIndex, proximityIndex) = S.sumCC(site);
        rhs(proximityIndex) = S.sumXC(site);
    end
    nParameter = nParameter + 1;
    globalIndex = nParameter;
    normal(1, globalIndex) = S.sumAG;
    normal(globalIndex, 1) = S.sumAG;
    if useAlignment
        normal(alignmentIndex, globalIndex) = S.sumBG(site);
        normal(globalIndex, alignmentIndex) = S.sumBG(site);
    end
    if useProximity
        normal(proximityIndex, globalIndex) = S.sumCG(site);
        normal(globalIndex, proximityIndex) = S.sumCG(site);
    end
    normal(globalIndex, globalIndex) = S.sumGG;
    rhs(globalIndex) = S.sumXG(meta.nLower + site);
    localIndex = 0;
    if model.hasLocal
        nParameter = nParameter + 1;
        localIndex = nParameter;
        normal(1, localIndex) = S.sumAL;
        normal(localIndex, 1) = S.sumAL;
        if useAlignment
            normal(alignmentIndex, localIndex) = S.sumBL(site);
            normal(localIndex, alignmentIndex) = S.sumBL(site);
        end
        if useProximity
            normal(proximityIndex, localIndex) = S.sumCL(site);
            normal(localIndex, proximityIndex) = S.sumCL(site);
        end
        normal(globalIndex, localIndex) = S.sumGL(globalArea);
        normal(localIndex, globalIndex) = S.sumGL(globalArea);
        normal(localIndex, localIndex) = S.sumLL(globalArea);
        rhs(localIndex) = S.sumXL(meta.nLower + site);
    end
    normal = normal(1:nParameter, 1:nParameter);
    rhs = rhs(1:nParameter);
    beta = stableSolve(normal, rhs, floorValue);
    a(site) = beta(1);
    if useAlignment
        b(site) = beta(alignmentIndex);
    end
    if useProximity
        d(site) = beta(proximityIndex);
    end
    g(site) = beta(globalIndex);
    if model.hasLocal
        h(site) = beta(localIndex);
    end
    sse(site) = S.sumX2(meta.nLower + site) - ...
        2 * beta' * rhs + beta' * normal * beta;
end
end

function beta = stableSolve(normal, rhs, floorValue)
normal = (normal + normal') / 2;
ridge = floorValue * max(trace(normal), 1) * 1e-6;
beta = (normal + ridge * eye(size(normal))) \ rhs;
end

function loading = buildLoadings(model, stimulus, meta)
nFactors = 3 + 3 * model.hasLocal;
loading = zeros(meta.nSites, nFactors);
role = double(meta.lowerRole(:, stimulus));
loading(1:meta.nLower, 1) = model.lowerLoading .* (role == 1);
loading(1:meta.nLower, 2) = model.distractorScale * ...
    model.lowerLoading .* (role == -1);
it = meta.areaIndex{3};
c = meta.itAlignment(:, stimulus);
p = meta.itProximity(:, stimulus);
loading(it, 1) = model.itBaselineLoading + ...
    model.itAlignmentLoading .* c + model.itProximityLoading .* p;
loading(it, 2) = model.itBaselineLoading - ...
    model.itAlignmentLoading .* c - model.itProximityLoading .* p;
loading(:, 3) = model.globalLoading;
if model.hasLocal
    for area = 1:3
        loading(meta.areaIndex{area}, 3 + area) = ...
            model.localLoading(meta.areaIndex{area});
    end
end
end

function value = modelLogLikelihood(X, stimulus, meta, model)
[~, nSites] = size(X);
inversePrivate = 1 ./ model.privateVariance;
baseLogDet = sum(log(model.privateVariance));
constant = nSites * log(2 * pi);
value = 0;
if ~model.hasCommon
    quadratic = sum((X.^2) .* inversePrivate', 2);
    value = -0.5 * sum(constant + baseLogDet + quadratic);
    return;
end
for stimulusValue = unique(stimulus(:))'
    rows = stimulus == stimulusValue;
    Xs = X(rows, :);
    loading = buildLoadings(model, stimulusValue, meta);
    precision = eye(size(loading, 2)) + ...
        loading' * (inversePrivate .* loading);
    posteriorCovariance = invSymmetric(precision);
    projected = (Xs .* inversePrivate') * loading;
    quadratic = sum((Xs.^2) .* inversePrivate', 2) - ...
        sum((projected * posteriorCovariance) .* projected, 2);
    value = value - 0.5 * sum(constant + baseLogDet + ...
        logDetPositive(precision) + quadratic);
end
end

function inverse = invSymmetric(matrix)
[factor, flag] = chol((matrix + matrix') / 2, 'lower');
assert(flag == 0, 'Latent precision is not positive definite.');
inverse = factor' \ (factor \ eye(size(matrix)));
inverse = (inverse + inverse') / 2;
end

function value = logDetPositive(matrix)
[factor, flag] = chol((matrix + matrix') / 2, 'lower');
assert(flag == 0, 'Matrix is not positive definite.');
value = 2 * sum(log(diag(factor)));
end

function P = initializeConditionPrediction(meta)
pairs = [1 1; 2 2; 1 2];
P = repmat(struct(), size(pairs, 1), 1);
for pair = 1:size(pairs, 1)
    n1 = meta.areaSize(pairs(pair, 1));
    n2 = meta.areaSize(pairs(pair, 2));
    z = zeros(n1, n2);
    P(pair).area = pairs(pair, :);
    P(pair).sumTT = z;
    P(pair).sumDD = z;
    P(pair).sumDifferent = z;
    P(pair).nTT = z;
    P(pair).nDD = z;
    P(pair).nDifferent = z;
end
end

function [sumCorrelation, nCorrelation, P] = accumulatePredictions( ...
        sumCorrelation, nCorrelation, P, model, stimulus, meta)
for value = unique(stimulus(:))'
    n = nnz(stimulus == value);
    loading = buildLoadings(model, value, meta);
    covariance = loading * loading' + diag(model.privateVariance);
    sd = sqrt(diag(covariance));
    correlation = covariance ./ (sd * sd');
    sumCorrelation = sumCorrelation + n * correlation;
    nCorrelation = nCorrelation + n;
    for pair = 1:numel(P)
        a = P(pair).area(1);
        b = P(pair).area(2);
        indexA = meta.areaIndex{a};
        indexB = meta.areaIndex{b};
        block = correlation(indexA, indexB);
        roleA = double(meta.lowerRole(indexA, value));
        roleB = double(meta.lowerRole(indexB, value));
        targetA = roleA == 1;
        targetB = roleB == 1;
        distractorA = roleA == -1;
        distractorB = roleB == -1;
        maskTT = targetA * targetB';
        maskDD = distractorA * distractorB';
        maskDifferent = targetA * distractorB' | distractorA * targetB';
        if a == b
            upper = triu(true(numel(indexA)), 1);
            maskTT = maskTT & upper;
            maskDD = maskDD & upper;
            maskDifferent = maskDifferent & upper;
        end
        P(pair).sumTT = P(pair).sumTT + n * block .* maskTT;
        P(pair).sumDD = P(pair).sumDD + n * block .* maskDD;
        P(pair).sumDifferent = P(pair).sumDifferent + ...
            n * block .* maskDifferent;
        P(pair).nTT = P(pair).nTT + n * maskTT;
        P(pair).nDD = P(pair).nDD + n * maskDD;
        P(pair).nDifferent = P(pair).nDifferent + n * maskDifferent;
    end
end
end

function covariance = averageModelCovariance(model, stimulus, meta)
covariance = zeros(meta.nSites);
for value = unique(stimulus(:))'
    n = nnz(stimulus == value);
    loading = buildLoadings(model, value, meta);
    covariance = covariance + n * (loading * loading');
end
covariance = covariance / numel(stimulus) + diag(model.privateVariance);
covariance = (covariance + covariance') / 2;
end

function coefficient = fitGCCAFromCovariance(covariance, meta, ridge, nComp)
whitener = cell(1, 3);
block = cell(3, 3);
for area = 1:3
    index = meta.areaIndex{area};
    whitener{area} = inverseSquareRoot( ...
        covariance(index, index) + ridge * eye(numel(index)));
end
for first = 1:3
    for second = 1:3
        block{first, second} = whitener{first} * ...
            covariance(meta.areaIndex{first}, meta.areaIndex{second}) * ...
            whitener{second};
    end
end
kernel = cell2mat(block);
[vector, eigenvalue] = eig((kernel + kernel') / 2, 'vector');
[~, order] = sort(eigenvalue, 'descend');
vector = vector(:, order(1:nComp));
coefficient = cell(1, 3);
firstRow = 1;
for area = 1:3
    rows = firstRow:(firstRow + meta.areaSize(area) - 1);
    coefficient{area} = whitener{area} * vector(rows, :);
    firstRow = rows(end) + 1;
end
end

function M = inverseSquareRoot(S)
[V, D] = eig((S + S') / 2);
eigenvalue = diag(D);
floorValue = max(max(eigenvalue) * 1e-12, eps);
M = V * diag(1 ./ sqrt(max(eigenvalue, floorValue))) * V';
M = (M + M') / 2;
end

function correlation = pairwiseCorrelations(score)
nComponents = size(score{1}, 2);
pairs = [1 2; 1 3; 2 3];
correlation = nan(nComponents, 3);
for component = 1:nComponents
    for pair = 1:3
        correlation(component, pair) = corr( ...
            score{pairs(pair, 1)}(:, component), ...
            score{pairs(pair, 2)}(:, component), 'Type', 'Pearson');
    end
end
end

function [observedMean, predictedMean, predictionR] = ...
        summarizeAreaPairCorrelations(observed, predicted, meta)
observedMean = nan(3);
predictedMean = nan(3);
predictionR = nan(3);
for first = 1:3
    for second = first:3
        blockObserved = observed(meta.areaIndex{first}, meta.areaIndex{second});
        blockPredicted = predicted(meta.areaIndex{first}, meta.areaIndex{second});
        if first == second
            use = triu(true(size(blockObserved)), 1);
        else
            use = true(size(blockObserved));
        end
        observedMean(first, second) = fisherMean(blockObserved(use));
        predictedMean(first, second) = fisherMean(blockPredicted(use));
        predictionR(first, second) = safeCorrelation( ...
            blockObserved(use), blockPredicted(use));
        observedMean(second, first) = observedMean(first, second);
        predictedMean(second, first) = predictedMean(first, second);
        predictionR(second, first) = predictionR(first, second);
    end
end
end

function [observed, predicted, summary] = finishConditionPredictions( ...
        residual, stimulus, prediction, meta, minimumN)
pairs = [1 1; 2 2; 1 2];
pairNames = ["V1-V1"; "V4-V4"; "V1-V4"];
conditionNames = ["TT"; "DD"; "Different"];
conditionTemplate = struct('TT', [], 'DD', [], 'Different', []);
observed = repmat(conditionTemplate, 3, 1);
predicted = repmat(conditionTemplate, 3, 1);
rows = cell(9, 1);
last = 0;
for pair = 1:3
    a = pairs(pair, 1);
    b = pairs(pair, 2);
    indexA = meta.areaIndex{a};
    indexB = meta.areaIndex{b};
    observed(pair) = observedConditionMoments(residual(:, indexA), ...
        residual(:, indexB), stimulus, ...
        meta.lowerRole(indexA, :), meta.lowerRole(indexB, :), ...
        a == b, minimumN);
    predicted(pair).TT = dividePrediction( ...
        prediction(pair).sumTT, prediction(pair).nTT, minimumN);
    predicted(pair).DD = dividePrediction( ...
        prediction(pair).sumDD, prediction(pair).nDD, minimumN);
    predicted(pair).Different = dividePrediction( ...
        prediction(pair).sumDifferent, prediction(pair).nDifferent, minimumN);
    observedCell = {observed(pair).TT.r, observed(pair).DD.r, ...
        observed(pair).Different.r};
    predictedCell = {predicted(pair).TT, predicted(pair).DD, ...
        predicted(pair).Different};
    for condition = 1:3
        valid = isfinite(observedCell{condition}) & ...
            isfinite(predictedCell{condition});
        last = last + 1;
        rows{last} = table(pairNames(pair), conditionNames(condition), ...
            nnz(valid), fisherMean(observedCell{condition}(valid)), ...
            fisherMean(predictedCell{condition}(valid)), ...
            safeCorrelation(observedCell{condition}(valid), ...
            predictedCell{condition}(valid)), ...
            'VariableNames', {'AreaPair','Condition','NPairs', ...
            'ObservedMeanR','PredictedMeanR','PairPredictionR'});
    end
end
summary = vertcat(rows{:});
end

function O = observedConditionMoments(xTrial, yTrial, stimulus, ...
        roleX, roleY, withinArea, minimumN)
x = xTrial';
y = yTrial';
M.TT = emptyMoments(size(x, 1), size(y, 1));
M.DD = emptyMoments(size(x, 1), size(y, 1));
M.Different = emptyMoments(size(x, 1), size(y, 1));
for value = unique(stimulus(:))'
    trials = stimulus == value;
    tX = roleX(:, value) == 1;
    tY = roleY(:, value) == 1;
    dX = roleX(:, value) == -1;
    dY = roleY(:, value) == -1;
    maskTT = tX * tY';
    maskDD = dX * dY';
    maskDifferent = tX * dY' | dX * tY';
    if withinArea
        upper = triu(true(size(maskTT)), 1);
        maskTT = maskTT & upper;
        maskDD = maskDD & upper;
        maskDifferent = maskDifferent & upper;
    end
    M.TT = addMoments(M.TT, x(:, trials), y(:, trials), maskTT);
    M.DD = addMoments(M.DD, x(:, trials), y(:, trials), maskDD);
    M.Different = addMoments(M.Different, x(:, trials), ...
        y(:, trials), maskDifferent);
end
O.TT = finishMoments(M.TT, minimumN);
O.DD = finishMoments(M.DD, minimumN);
O.Different = finishMoments(M.Different, minimumN);
end

function M = emptyMoments(nX, nY)
z = zeros(nX, nY);
M = struct('n', z, 'sumX', z, 'sumY', z, ...
    'sumXX', z, 'sumYY', z, 'sumXY', z);
end

function M = addMoments(M, x, y, mask)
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
R.n = M.n;
end

function value = dividePrediction(total, n, minimumN)
value = nan(size(total));
use = n >= minimumN;
value(use) = total(use) ./ n(use);
end

function value = fisherMean(r)
limit = 1 - 1e-12;
value = tanh(mean(atanh(min(limit, max(-limit, r)))));
end

function value = safeCorrelation(x, y)
valid = isfinite(x) & isfinite(y);
if nnz(valid) < 3 || std(x(valid)) <= eps || std(y(valid)) <= eps
    value = NaN;
else
    value = corr(x(valid), y(valid), 'Type', 'Pearson');
end
end

function fig = makeCorrelationFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [50 50 1700 920]);
warm = [0.84 0.25 0.12];
cool = [0.12 0.42 0.70];
matrixCell = {OUT.observedMeanCorrelation, OUT.predictedMeanCorrelation, ...
    OUT.observedMeanCorrelation - OUT.predictedMeanCorrelation};
matrixTitle = {'Observed overall mean r', 'Predicted overall mean r', ...
    'Observed - predicted'};
limits = [0 max([OUT.observedMeanCorrelation(:); ...
    OUT.predictedMeanCorrelation(:)])];
for panel = 1:3
    ax = subplot(2, 3, panel);
    if panel < 3
        imagesc(ax, matrixCell{panel}, limits);
    else
        residualLimit = max(abs(matrixCell{panel}(:)));
        imagesc(ax, matrixCell{panel}, [-residualLimit residualLimit]);
    end
    axis(ax, 'square');
    set(ax, 'XTick', 1:3, 'XTickLabel', OUT.areaNames, ...
        'YTick', 1:3, 'YTickLabel', OUT.areaNames);
    for row = 1:3
        for column = 1:3
            text(ax, column, row, sprintf('%.3f', ...
                matrixCell{panel}(row, column)), ...
                'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
    end
    title(ax, matrixTitle{panel});
    colorbar(ax);
    styleAxes(ax);
end
colormap(fig, parula(256));

pairNames = ["V1-V1" "V4-V4" "V1-V4"];
for pair = 1:3
    ax = subplot(2, 3, 3 + pair);
    rows = OUT.conditionSummary.AreaPair == pairNames(pair);
    T = OUT.conditionSummary(rows, :);
    x = 1:3;
    width = 0.34;
    hold(ax, 'on');
    bar(ax, x - width / 2, T.ObservedMeanR, width, ...
        'FaceColor', cool, 'EdgeColor', 'none');
    bar(ax, x + width / 2, T.PredictedMeanR, width, ...
        'FaceColor', warm, 'EdgeColor', 'none');
    set(ax, 'XTick', x, 'XTickLabel', cellstr(T.Condition));
    ylabel(ax, 'Noise correlation, r');
    title(ax, pairNames(pair));
    if pair == 1
        legend(ax, {'Observed', 'Predicted'}, ...
            'Location', 'northwest', 'Box', 'off');
    end
    styleAxes(ax);
end
sgtitle(fig, {['V1-V4-IT latent-noise model: held-out correlation ' ...
    'predictions, 300-500 ms'], ...
    sprintf('%s sites; model: %s; %d-fold %s evaluation', ...
    OUT.siteSelectionLabel, OUT.selectedModelName, opt.NumOuterFolds, ...
    OUT.crossValidationLabel)}, ...
    'FontWeight', 'bold', 'FontSize', 15);
end

function fig = makeGCCAFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [70 70 1600 520]);
pairNames = {'V1-V4','V1-IT','V4-IT'};
component = 1:size(OUT.actualGCCACorrelation, 1);
for pair = 1:3
    ax = subplot(1, 3, pair);
    hold(ax, 'on');
    plot(ax, component, OUT.actualGCCACorrelation(:, pair), '-o', ...
        'Color', [0.12 0.42 0.70], 'MarkerFaceColor', [0.12 0.42 0.70], ...
        'LineWidth', 2, 'MarkerSize', 5);
    plot(ax, component, OUT.modelDirectedGCCACorrelation(:, pair), '-o', ...
        'Color', [0.84 0.25 0.12], 'MarkerFaceColor', [0.84 0.25 0.12], ...
        'LineWidth', 2, 'MarkerSize', 5);
    xlabel(ax, 'GCCA component');
    ylabel(ax, 'Held-out correlation');
    title(ax, pairNames{pair});
    xlim(ax, [1 numel(component)]);
    if pair == 1
        legend(ax, {'Data-driven GCCA', 'Model-implied directions'}, ...
            'Location', 'northeast', 'Box', 'off');
    end
    styleAxes(ax);
end
sgtitle(fig, {['Can the latent-noise model predict the GCCA ' ...
    'communication directions?'], ...
    sprintf('Both curves use %s %s-site data', ...
    OUT.crossValidationLabel, OUT.siteSelectionLabel)}, ...
    'FontWeight', 'bold', 'FontSize', 15);
end

function styleAxes(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 11, 'LineWidth', 1, ...
    'Box', 'off', 'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.12;
end
