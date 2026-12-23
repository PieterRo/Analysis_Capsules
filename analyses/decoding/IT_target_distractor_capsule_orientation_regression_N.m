function OUT = IT_target_distractor_capsule_orientation_regression_N(varargin)
%IT_TARGET_DISTRACTOR_CAPSULE_ORIENTATION_REGRESSION_N Separate IT models.
% Tests whether late IT responses depend more strongly on the orientation
% of the target capsule than on the distractor capsule. The 360-degree
% directed and 180-degree axial models are fit and evaluated independently.

p = inputParser;
p.addParameter('Monkey', 'N', @(x) any(strcmpi(string(x), ["N" "F"])));
p.addParameter('Config', struct(), @isstruct);
p.addParameter('ResponseWindow', [300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && x(1) < x(2));
p.addParameter('EarlyWindow', [40 240], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && x(1) < x(2));
p.addParameter('ResponseSNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ResponseTopKQuartets', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('NumFolds', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('BootstrapSamples', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('VarianceFloorFraction', 1e-3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('RandomSeed', 190926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('RunFunctionalSensitivity', true, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('CandidateSiteGlobal', [], ...
    @(x) isnumeric(x) && (isempty(x) || isvector(x)) && ...
    all(isfinite(x(:))) && all(x(:) == floor(x(:))));
p.addParameter('AbsPeakCorrection', [], ...
    @(x) isempty(x) || (isstruct(x) && isfield(x, 'factor') && ...
    isfield(x, 'dayIds')));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputTag', '', ...
    @(x) (ischar(x) || isstring(x)) && ...
    isempty(regexp(char(x), '[^A-Za-z0-9_-]', 'once')));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
if ~isempty(fieldnames(opt.Config))
    cfg = opt.Config;
end
opt.Monkey = upper(char(opt.Monkey));
nStimuli = 384;
monkeyName = 'Mr Nilson';
if opt.Monkey == 'F'
    nStimuli = 216;
    monkeyName = 'Figaro';
end
geometryFile = fullfile(cfg.matDir, ['Tall_IT_lines_' opt.Monkey '.mat']);
responseFile = fullfile(cfg.matDir, ['SNR_capsules_' opt.Monkey '_d12.mat']);
if opt.Monkey == 'F' && ~isfile(geometryFile)
    geometryFile = fullfile(fileparts(cfg.resultsRoot), ...
        'Figaro files', 'Tall_IT_lines_F.mat');
end
if opt.Monkey == 'F' && ~isfile(responseFile)
    responseFile = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
end
assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);

if opt.Monkey == 'F'
    G = load(geometryFile, 'Tall_IT', 'ALLCOORDS', 'ALLTAB', 'RFrange');
    G.RTAB384 = G.ALLTAB;
else
    G = load(geometryFile, 'Tall_IT', 'ALLCOORDS', 'RTAB384', 'RFrange');
end
if opt.Monkey == 'F'
    R = load_capsules_struct_exclusion_aware(responseFile, 'F', ...
        'cfg', cfg, 'sessions', [1 2 3], 'dayCol', 10, ...
        'expectedMaxStim', 216, 'AbsPeakCorrection', opt.AbsPeakCorrection);
else
    R = load_capsules_struct_exclusion_aware(responseFile, 'N', ...
        'cfg', cfg, 'AbsPeakCorrection', opt.AbsPeakCorrection);
end
globalSites = double(G.RFrange(:));
assert(~isempty(globalSites) && numel(G.Tall_IT) == nStimuli && ...
    size(G.RTAB384, 1) == nStimuli && size(R.meanAct, 2) == nStimuli, ...
    'Geometry and response stimulus counts differ from the selected monkey.');
if opt.Monkey == 'N'
    assert(numel(globalSites) == 256, 'Expected 256 Nilson IT sites.');
end

lateIndex = findWindow(R.timeWindows, opt.ResponseWindow);
earlyIndex = findWindow(R.timeWindows, opt.EarlyWindow);
spontaneousIndex = findWindow(R.timeWindows, [-200 0]);
[baseline, noiseSD] = spontaneousNormalization( ...
    R, globalSites, spontaneousIndex);

[condition, geometryQC] = buildConditions(G.ALLCOORDS, G.RTAB384);
[response, responseVariance, responseQC] = buildResponses( ...
    R, globalSites, baseline, noiseSD, lateIndex, condition, opt);
[visualScore, visuallyResponsive] = visualResponseSelection( ...
    R, globalSites, baseline, noiseSD, earlyIndex, lateIndex, opt);

validNoise = isfinite(baseline) & isfinite(noiseSD) & noiseSD > 0;
complete = all(isfinite(response) & isfinite(responseVariance) & ...
    responseVariance >= 0, 2);
primaryMask = validNoise & complete & visuallyResponsive;
if ~isempty(opt.CandidateSiteGlobal)
    candidateSites = double(opt.CandidateSiteGlobal(:));
    assert(numel(unique(candidateSites)) == numel(candidateSites) && ...
        all(ismember(candidateSites, globalSites)), ...
        'Candidate sites must be unique IDs from the geometry IT list.');
    primaryMask = validNoise & complete & ismember(globalSites, candidateSites);
end
fprintf(['IT response-quality gates: valid noise %d, complete paired ' ...
    'responses/variances %d, visually responsive %d, joint %d.\n'], ...
    nnz(validNoise), nnz(complete), nnz(visuallyResponsive), ...
    nnz(primaryMask));
assert(any(primaryMask), 'No sites pass the requested selection and data-quality gates.');

X360 = harmonicDesign(condition.targetAngleDeg, ...
    condition.distractorAngleDeg, 1);
X180 = harmonicDesign(condition.targetAngleDeg, ...
    condition.distractorAngleDeg, 2);
designQC360 = designDiagnostics(X360);
designQC180 = designDiagnostics(X180);

fprintf('\nIT target-versus-distractor capsule-orientation regression\n');
fprintf('  Exact quartet endpoint-swap error: %.3g coordinate units.\n', ...
    geometryQC.maxSwapError);
if isempty(opt.CandidateSiteGlobal)
    fprintf(['  Primary inclusion: valid spontaneous SD, complete color-balanced ' ...
        'responses, top-%d |SNR| > %.2f: %d / %d sites.\n'], ...
        opt.ResponseTopKQuartets, opt.ResponseSNRThreshold, ...
        nnz(primaryMask), numel(primaryMask));
else
    fprintf(['  Fixed candidate pool: %d; valid SD and complete ' ...
        'color-balanced means/variances: %d sites.\n'], ...
        numel(candidateSites), nnz(primaryMask));
end
fprintf('  Color-balanced observations: %d (%d quartets x 2 swaps).\n', ...
    size(response, 2), numel(unique(condition.quartet)));
printDesignDiagnostics('360-degree directed', designQC360);
printDesignDiagnostics('180-degree axial', designQC180);

primarySites = globalSites(primaryMask);
primaryResponse = response(primaryMask, :);
primaryVariance = responseVariance(primaryMask, :);
M360 = fitModelPopulation(primaryResponse, primaryVariance, X360, ...
    condition.quartet, primarySites, opt, opt.RandomSeed + 1000);
M180 = fitModelPopulation(primaryResponse, primaryVariance, X180, ...
    condition.quartet, primarySites, opt, opt.RandomSeed + 2000);
printModelSummary('360-degree directed', M360);
printModelSummary('180-degree axial', M180);

sensitivity = struct();
if opt.RunFunctionalSensitivity
    functional = IT_functional_inclusion_N('Monkey', opt.Monkey, ...
        'Config', cfg, 'VisualSNRThreshold', opt.ResponseSNRThreshold);
    [found, order] = ismember(globalSites, double(functional.siteIndexGlobal(:)));
    assert(all(found), 'Functional and geometry IT site lists differ.');
    functionalMask = logical(functional.included(order)) & validNoise & complete;
    sensitivity.siteMask = functionalMask;
    sensitivity.siteIndexGlobal = globalSites(functionalMask);
    sensitivity.inclusion = functional.inclusionDefinition;
    sensitivity.circularityCaveat = ['Functional inclusion contains attention ' ...
        'effects estimated from these data and is therefore secondary.'];
    sensitivity.model360 = fitModelPopulation( ...
        response(functionalMask, :), responseVariance(functionalMask, :), ...
        X360, condition.quartet, globalSites(functionalMask), opt, ...
        opt.RandomSeed + 3000);
    sensitivity.model180 = fitModelPopulation( ...
        response(functionalMask, :), responseVariance(functionalMask, :), ...
        X180, condition.quartet, globalSites(functionalMask), opt, ...
        opt.RandomSeed + 4000);
    fprintf('\nSecondary functional sensitivity: %d / %d sites.\n', ...
        nnz(functionalMask), numel(functionalMask));
    printModelSummary('360-degree directed, functional', sensitivity.model360);
    printModelSummary('180-degree axial, functional', sensitivity.model180);
end

OUT = struct();
OUT.description = ['Independent 360-degree directed and 180-degree axial ' ...
    'weighted IT regressions for target and distractor capsule orientation.'];
OUT.monkey = monkeyName;
OUT.responseWindow = opt.ResponseWindow;
OUT.earlyResponsivenessWindow = opt.EarlyWindow;
OUT.options = opt;
OUT.absPeakCorrected = ~isempty(opt.AbsPeakCorrection);
OUT.siteIndexGlobalAll = globalSites;
OUT.primarySiteMask = primaryMask;
OUT.primarySiteIndexGlobal = primarySites;
OUT.visualResponseScore = visualScore;
OUT.visuallyResponsive = visuallyResponsive;
OUT.validNoise = validNoise;
OUT.completeColorBalancedResponses = complete;
OUT.primaryInclusion = sprintf(['Valid spontaneous SD, complete responses ' ...
    'for all %d color-balanced conditions, and historical top-%d absolute ' ...
    'quartet-response SNR > %.2f. No target/distractor or orientation ' ...
    'effect is used for selection.'], numel(condition.quartet), opt.ResponseTopKQuartets, ...
    opt.ResponseSNRThreshold);
if ~isempty(opt.CandidateSiteGlobal)
    OUT.primaryInclusion = sprintf(['Explicit fixed candidate site IDs; valid ' ...
        'spontaneous SD and complete means/variances for all %d ' ...
        'color-balanced conditions. No additional visual-response gate.'], ...
        numel(condition.quartet));
    OUT.candidateSiteIndexGlobal = candidateSites;
    OUT.excludedCandidateSiteIndexGlobal = ...
        candidateSites(~ismember(candidateSites, primarySites));
end
OUT.responseNormalization = ['Stimulus mean minus pooled spontaneous mean, ' ...
    'divided by pooled spontaneous SD.'];
OUT.colorBalancing = ['The two color variants of each target/distractor ' ...
    'assignment are averaged with equal 0.5 weights. Their sampling ' ...
    'variances, derived from trial counts and second moments, are combined.'];
OUT.weighting = ['Inverse sampling variance of each color-balanced mean; ' ...
    'zero or very small variances are floored within site.'];
OUT.crossValidation = sprintf(['%dx%d-fold cross-validation grouped by ' ...
    'quartet; both exact target/distractor swaps stay in the same fold. ' ...
    'Unique contribution is the held-out reduced-minus-full SSE divided ' ...
    'by held-out null SSE.'], opt.NumRepeats, opt.NumFolds);
OUT.model360Definition = ['response ~ 1 + cos(thetaTarget) + sin(thetaTarget) ' ...
    '+ cos(thetaDistractor) + sin(thetaDistractor)'];
OUT.model180Definition = ['response ~ 1 + cos(2 thetaTarget) + sin(2 thetaTarget) ' ...
    '+ cos(2 thetaDistractor) + sin(2 thetaDistractor)'];
OUT.condition = condition;
OUT.geometryQC = geometryQC;
OUT.responseQC = responseQC;
OUT.designQC360 = designQC360;
OUT.designQC180 = designQC180;
OUT.model360 = M360;
OUT.model180 = M180;
OUT.functionalSensitivity = sensitivity;
OUT.sourceFiles = {geometryFile, responseFile};

stem = ['IT_target_distractor_capsule_orientation_regression_300to500ms_' opt.Monkey];
outputDir = cfg.resultsDir;
if ~isempty(char(opt.OutputDir))
    outputDir = char(opt.OutputDir);
end
OUT.resultFile = fullfile(outputDir, [stem '.mat']);
OUT.figure360Png = fullfile(outputDir, ...
    ['IT_target_distractor_orientation_360_300to500ms_' opt.Monkey '.png']);
OUT.figure360Pdf = fullfile(outputDir, ...
    ['IT_target_distractor_orientation_360_300to500ms_' opt.Monkey '.pdf']);
OUT.figure180Png = fullfile(outputDir, ...
    ['IT_target_distractor_orientation_180_300to500ms_' opt.Monkey '.png']);
OUT.figure180Pdf = fullfile(outputDir, ...
    ['IT_target_distractor_orientation_180_300to500ms_' opt.Monkey '.pdf']);
OUT.overviewPng = fullfile(outputDir, ...
    ['IT_target_distractor_orientation_CV_overview_300to500ms_' opt.Monkey '.png']);
OUT.overviewPdf = fullfile(outputDir, ...
    ['IT_target_distractor_orientation_CV_overview_300to500ms_' opt.Monkey '.pdf']);
if ~isempty(char(opt.OutputTag))
    outputFields = {'resultFile', 'figure360Png', 'figure360Pdf', ...
        'figure180Png', 'figure180Pdf', 'overviewPng', 'overviewPdf'};
    for i = 1:numel(outputFields)
        field = outputFields{i};
        [folder, name, extension] = fileparts(OUT.(field));
        OUT.(field) = fullfile(folder, ...
            [name '_' char(opt.OutputTag) extension]);
        if opt.SaveOutputs
            assert(~isfile(OUT.(field)), 'Refusing to overwrite %s.', OUT.(field));
        end
    end
end

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
modelLabel = '';
if opt.Monkey == 'F'
    modelLabel = ', Figaro';
end
fig360 = makeModelFigure(M360, ['360-degree directed model' modelLabel], visibility);
fig180 = makeModelFigure(M180, ['180-degree axial model' modelLabel], visibility);
figOverview = makeOverviewFigure(M360, M180, visibility);

if opt.SaveOutputs
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    save(OUT.resultFile, 'OUT', '-v7.3');
    saveFigure(fig360, OUT.figure360Png, OUT.figure360Pdf, [13.5 4.9]);
    saveFigure(fig180, OUT.figure180Png, OUT.figure180Pdf, [13.5 4.9]);
    saveFigure(figOverview, OUT.overviewPng, OUT.overviewPdf, [10.5 4.8]);
    fprintf('\nSaved %s\n', OUT.resultFile);
    fprintf('Saved %s and %s\n', OUT.figure360Png, OUT.figure360Pdf);
    fprintf('Saved %s and %s\n', OUT.figure180Png, OUT.figure180Pdf);
    fprintf('Saved %s and %s\n', OUT.overviewPng, OUT.overviewPdf);
end
if ~opt.Visible
    close(fig360);
    close(fig180);
    close(figOverview);
else
    OUT.figures = [fig360 fig180 figOverview];
end
end

function index = findWindow(windows, requested)
index = find(all(abs(double(windows) - requested) < 1e-9, 2), 1);
assert(~isempty(index), 'Response window %s is absent.', mat2str(requested));
end

function [C, QC] = buildConditions(ALLCOORDS, RTAB384)
nQuartets = size(RTAB384, 1) / 4;
assert(nQuartets == floor(nQuartets) && mod(nQuartets, 2) == 0, ...
    'Stimulus table must contain complete eight-stimulus blocks.');
nConditions = 2 * nQuartets;
pairStimuli = zeros(nConditions, 2);
quartet = zeros(nConditions, 1);
assignment = zeros(nConditions, 1);
targetAngleDeg = nan(nConditions, 1);
distractorAngleDeg = nan(nConditions, 1);
maxJunctionError = 0;
maxColorVariantError = 0;
maxSwapError = 0;
colorCodes = nan(nConditions, 2);

row = 0;
for q = 1:nQuartets
    members = quartetMembers(q);
    pairs = {members([1 3]), members([2 4])};
    for a = 1:2
        row = row + 1;
        stimuli = pairs{a};
        pairStimuli(row, :) = stimuli;
        quartet(row) = q;
        assignment(row) = a;
        first = ALLCOORDS.(sprintf('stim_%d', stimuli(1)));
        second = ALLCOORDS.(sprintf('stim_%d', stimuli(2)));
        maxJunctionError = max(maxJunctionError, norm(first.s - second.s));
        maxColorVariantError = max([maxColorVariantError, ...
            norm(first.t_fig - second.t_fig), ...
            norm(first.t_back - second.t_back)]);
        targetAngleDeg(row) = endpointAngle(first.s, first.t_fig);
        distractorAngleDeg(row) = endpointAngle(first.s, first.t_back);
        colorCodes(row, :) = double(RTAB384(stimuli, 8));
    end
    rowA = 2 * q - 1;
    rowB = 2 * q;
    coordA = ALLCOORDS.(sprintf('stim_%d', pairStimuli(rowA, 1)));
    coordB = ALLCOORDS.(sprintf('stim_%d', pairStimuli(rowB, 1)));
    maxJunctionError = max(maxJunctionError, norm(coordA.s - coordB.s));
    maxSwapError = max([maxSwapError, ...
        norm(coordA.t_fig - coordB.t_back), ...
        norm(coordA.t_back - coordB.t_fig)]);
end

assert(maxJunctionError < 1e-10 && maxColorVariantError < 1e-10 && ...
    maxSwapError < 1e-10, 'The quartet geometry is not an exact swap.');
assert(all(sort(colorCodes, 2) == repmat([1 2], nConditions, 1), 'all'), ...
    'Each assignment must contain both color variants exactly once.');

C = struct();
C.quartet = quartet;
C.assignment = assignment;
C.pairStimuli = pairStimuli;
C.targetAngleDeg = targetAngleDeg;
C.distractorAngleDeg = distractorAngleDeg;
C.colorCodes = colorCodes;
QC = struct();
QC.maxJunctionError = maxJunctionError;
QC.maxColorVariantEndpointError = maxColorVariantError;
QC.maxSwapError = maxSwapError;
QC.nQuartets = nQuartets;
QC.nColorBalancedConditions = nConditions;
end

function angle = endpointAngle(junction, endpoint)
delta = double(endpoint(:) - junction(:));
angle = mod(atan2d(delta(2), delta(1)), 360);
end

function [Y, V, QC] = buildResponses(R, globalSites, baseline, noiseSD, ...
        windowIndex, condition, opt)
nSites = numel(globalSites);
nStimuli = size(R.meanAct, 2);
nConditions = size(condition.pairStimuli, 1);
mu = reshape(double(R.meanAct(globalSites, :, windowIndex)), ...
    nSites, nStimuli);
meanSq = reshape(double(R.meanSqAct(globalSites, :, windowIndex)), ...
    nSites, nStimuli);
nTrials = trialMatrix(R.nTrials, globalSites, nStimuli);

sampleVariance = nan(size(mu));
enough = nTrials > 1 & isfinite(mu) & isfinite(meanSq);
sampleVariance(enough) = max(0, meanSq(enough) - mu(enough).^2) .* ...
    nTrials(enough) ./ (nTrials(enough) - 1);
imputedVariance = false(size(mu));
for site = 1:nSites
    estimated = sampleVariance(site, isfinite(sampleVariance(site, :)) & ...
        sampleVariance(site, :) >= 0);
    if isempty(estimated)
        continue;
    end
    needsEstimate = nTrials(site, :) == 1 & isfinite(mu(site, :)) & ...
        isfinite(meanSq(site, :));
    sampleVariance(site, needsEstimate) = median(estimated);
    imputedVariance(site, needsEstimate) = true;
end
normalizedMean = (mu - baseline) ./ noiseSD;
varianceOfMean = sampleVariance ./ nTrials ./ (noiseSD.^2);

Y = nan(nSites, nConditions);
V = nan(nSites, nConditions);
for conditionIndex = 1:nConditions
    stimuli = condition.pairStimuli(conditionIndex, :);
    Y(:, conditionIndex) = mean(normalizedMean(:, stimuli), 2);
    V(:, conditionIndex) = sum(varianceOfMean(:, stimuli), 2) / 4;
end
QC = struct();
QC.nSitesWithCompleteMeans = nnz(all(isfinite(Y), 2));
QC.nSitesWithCompleteVariance = nnz(all(isfinite(V) & V >= 0, 2));
QC.varianceFloorFraction = opt.VarianceFloorFraction;
QC.nSingleTrialStimulusVariancesImputed = nnz(imputedVariance);
QC.nSitesWithAnySingleTrialVarianceImputed = nnz(any(imputedVariance, 2));
QC.singleTrialVarianceImputation = ['For a stimulus with exactly one ' ...
    'trial, use that site''s median trial-level variance across stimuli ' ...
    'with at least two trials; the variance of its mean then retains n=1.'];
end

function nTrials = trialMatrix(rawTrials, globalSites, nStimuli)
if isvector(rawTrials)
    values = double(rawTrials(:))';
    assert(numel(values) == nStimuli, 'Trial vector length mismatch.');
    nTrials = repmat(values, numel(globalSites), 1);
else
    nTrials = double(rawTrials(globalSites, :));
end
end

function [baseline, noiseSD] = spontaneousNormalization( ...
        R, globalSites, windowIndex)
nSites = numel(globalSites);
nStimuli = size(R.meanAct, 2);
nTrials = trialMatrix(R.nTrials, globalSites, nStimuli);
mu = reshape(double(R.meanAct(globalSites, :, windowIndex)), ...
    nSites, nStimuli);
meanSq = reshape(double(R.meanSqAct(globalSites, :, windowIndex)), ...
    nSites, nStimuli);
baseline = nan(nSites, 1);
noiseSD = nan(nSites, 1);
for site = 1:nSites
    valid = isfinite(mu(site, :)) & isfinite(meanSq(site, :)) & ...
        isfinite(nTrials(site, :)) & nTrials(site, :) > 0;
    totalTrials = sum(nTrials(site, valid));
    if totalTrials <= 1
        continue;
    end
    baseline(site) = sum(nTrials(site, valid) .* mu(site, valid)) / ...
        totalTrials;
    expectedSquared = sum(nTrials(site, valid) .* ...
        meanSq(site, valid)) / totalTrials;
    populationVariance = max(0, expectedSquared - baseline(site)^2);
    noiseSD(site) = sqrt(populationVariance * totalTrials / ...
        (totalTrials - 1));
end
end

function [score, responsive] = visualResponseSelection(R, globalSites, ...
        baseline, noiseSD, earlyIndex, lateIndex, opt)
nSites = numel(globalSites);
nStimuli = size(R.meanAct, 2);
nTrials = trialMatrix(R.nTrials, globalSites, nStimuli);
early = reshape(double(R.meanAct(globalSites, :, earlyIndex)), ...
    nSites, nStimuli);
late = reshape(double(R.meanAct(globalSites, :, lateIndex)), ...
    nSites, nStimuli);
nQuartets = nStimuli / 4;
earlyQuartet = nan(nSites, nQuartets);
lateQuartet = nan(nSites, nQuartets);
for q = 1:nQuartets
    members = quartetMembers(q);
    earlyQuartet(:, q) = rowWeightedMean(early(:, members), ...
        nTrials(:, members));
    lateQuartet(:, q) = rowWeightedMean(late(:, members), ...
        nTrials(:, members));
end
earlyQuartet = (earlyQuartet - baseline) ./ noiseSD;
lateQuartet = (lateQuartet - baseline) ./ noiseSD;
score = max([topKAbsoluteMean(earlyQuartet, opt.ResponseTopKQuartets), ...
    topKAbsoluteMean(lateQuartet, opt.ResponseTopKQuartets)], [], 2, 'omitnan');
responsive = isfinite(score) & score > opt.ResponseSNRThreshold;
end

function value = rowWeightedMean(response, weight)
valid = isfinite(response) & isfinite(weight) & weight > 0;
safeWeight = weight;
safeWeight(~valid) = 0;
weighted = response;
weighted(~valid) = 0;
weighted = weighted .* safeWeight;
denominator = sum(safeWeight, 2);
value = sum(weighted, 2) ./ denominator;
value(denominator <= 0) = NaN;
end

function value = topKAbsoluteMean(response, topK)
nSites = size(response, 1);
value = nan(nSites, 1);
for site = 1:nSites
    x = sort(abs(response(site, isfinite(response(site, :)))), 'descend');
    if ~isempty(x)
        value(site) = mean(x(1:min(topK, numel(x))));
    end
end
end

function X = harmonicDesign(targetAngleDeg, distractorAngleDeg, harmonic)
target = deg2rad(double(targetAngleDeg(:)));
distractor = deg2rad(double(distractorAngleDeg(:)));
X = [ones(numel(target), 1), ...
    cos(harmonic * target), sin(harmonic * target), ...
    cos(harmonic * distractor), sin(harmonic * distractor)];
end

function QC = designDiagnostics(X)
QC = struct();
QC.nObservations = size(X, 1);
QC.nPredictors = size(X, 2);
QC.rank = rank(X);
QC.conditionNumber = cond(X);
QC.targetDistractorCorrelation = corr(X(:, 2:3), X(:, 4:5));
QC.maxAbsTargetDistractorCorrelation = ...
    max(abs(QC.targetDistractorCorrelation(:)));
end

function M = fitModelPopulation(Y, variance, X, quartet, sites, opt, seed)
nSites = size(Y, 1);
nPredictors = size(X, 2);
beta = nan(nSites, nPredictors);
betaSE = nan(nSites, nPredictors);
targetAmplitude = nan(nSites, 1);
distractorAmplitude = nan(nSites, 1);
targetAmplitudeSE = nan(nSites, 1);
distractorAmplitudeSE = nan(nSites, 1);
weightedRank = nan(nSites, 1);
weightedCondition = nan(nSites, 1);
weightedCrossCorrelation = nan(nSites, 1);
cvFullR2 = nan(nSites, 1);
cvTargetUnique = nan(nSites, 1);
cvDistractorUnique = nan(nSites, 1);

for site = 1:nSites
    y = double(Y(site, :))';
    v = double(variance(site, :))';
    positive = v(isfinite(v) & v > 0);
    if isempty(positive)
        floorValue = 1e-6;
    else
        floorValue = max(median(positive) * opt.VarianceFloorFraction, 1e-6);
    end
    w = 1 ./ max(v, floorValue);
    [beta(site, :), covariance, weightedRank(site), ...
        weightedCondition(site)] = weightedFit(X, y, w);
    betaSE(site, :) = sqrt(max(diag(covariance), 0));
    [targetAmplitude(site), targetAmplitudeSE(site)] = ...
        amplitudeAndSE(beta(site, 2:3), covariance(2:3, 2:3));
    [distractorAmplitude(site), distractorAmplitudeSE(site)] = ...
        amplitudeAndSE(beta(site, 4:5), covariance(4:5, 4:5));
    crossCorrelation = weightedCorrelation(X(:, 2:3), X(:, 4:5), w);
    weightedCrossCorrelation(site) = max(abs(crossCorrelation(:)));
    [cvFullR2(site), cvTargetUnique(site), cvDistractorUnique(site)] = ...
        crossValidatedContributions(X, y, w, quartet, opt, seed + site);
end

M = struct();
M.siteIndexGlobal = sites(:);
M.beta = beta;
M.betaSE = betaSE;
M.targetAmplitude = targetAmplitude;
M.distractorAmplitude = distractorAmplitude;
M.targetMinusDistractorAmplitude = targetAmplitude - distractorAmplitude;
M.targetAmplitudeSE = targetAmplitudeSE;
M.distractorAmplitudeSE = distractorAmplitudeSE;
M.weightedDesignRank = weightedRank;
M.weightedConditionNumber = weightedCondition;
M.weightedMaxAbsTargetDistractorCorrelation = weightedCrossCorrelation;
M.cvFullR2 = cvFullR2;
M.cvTargetUniqueR2 = cvTargetUnique;
M.cvDistractorUniqueR2 = cvDistractorUnique;
M.cvTargetMinusDistractorUniqueR2 = cvTargetUnique - cvDistractorUnique;
M.rawAmplitudeStatistics = populationStatistics( ...
    targetAmplitude, distractorAmplitude, opt.BootstrapSamples, seed + 100000);
M.cvUniqueStatistics = populationStatistics( ...
    cvTargetUnique, cvDistractorUnique, opt.BootstrapSamples, seed + 200000);
end

function [betaRow, covariance, designRank, conditionNumber] = ...
        weightedFit(X, y, w)
valid = all(isfinite(X), 2) & isfinite(y) & isfinite(w) & w > 0;
X = X(valid, :);
y = y(valid);
w = w(valid);
sqrtWeight = sqrt(w);
Xw = X .* sqrtWeight;
yw = y .* sqrtWeight;
designRank = rank(Xw);
assert(designRank == size(X, 2), 'Weighted design is rank deficient.');
conditionNumber = cond(Xw);
beta = Xw \ yw;
residual = y - X * beta;
dof = size(X, 1) - size(X, 2);
sigmaSquared = sum(w .* residual.^2) / dof;
covariance = sigmaSquared * pinv(Xw' * Xw);
betaRow = beta(:)';
end

function [amplitude, standardError] = amplitudeAndSE(beta, covariance)
beta = double(beta(:));
amplitude = hypot(beta(1), beta(2));
if amplitude > 0
    gradient = beta / amplitude;
    standardError = sqrt(max(gradient' * covariance * gradient, 0));
else
    standardError = sqrt(max(trace(covariance) / 2, 0));
end
end

function correlation = weightedCorrelation(A, B, weight)
correlation = nan(size(A, 2), size(B, 2));
weight = weight(:) / sum(weight);
for i = 1:size(A, 2)
    a = A(:, i);
    a = a - sum(weight .* a);
    for j = 1:size(B, 2)
        b = B(:, j);
        b = b - sum(weight .* b);
        correlation(i, j) = sum(weight .* a .* b) / sqrt( ...
            sum(weight .* a.^2) * sum(weight .* b.^2));
    end
end
end

function [fullR2, targetUnique, distractorUnique] = ...
        crossValidatedContributions(X, y, w, quartet, opt, seed)
quartets = unique(quartet(:))';
sseFull = 0;
sseNoTarget = 0;
sseNoDistractor = 0;
sseNull = 0;
for repeat = 1:opt.NumRepeats
    rng(seed + repeat, 'twister');
    shuffled = quartets(randperm(numel(quartets)));
    foldByQuartet = zeros(max(quartets), 1);
    foldByQuartet(shuffled) = mod(0:numel(shuffled)-1, opt.NumFolds) + 1;
    folds = foldByQuartet(quartet);
    for fold = 1:opt.NumFolds
        test = folds == fold;
        train = ~test;
        fullBeta = regressionCoefficient(X(train, :), y(train), w(train));
        noTargetBeta = regressionCoefficient(X(train, [1 4 5]), ...
            y(train), w(train));
        noDistractorBeta = regressionCoefficient(X(train, [1 2 3]), ...
            y(train), w(train));
        nullBeta = regressionCoefficient(X(train, 1), y(train), w(train));
        sseFull = sseFull + weightedSSE(y(test), ...
            X(test, :) * fullBeta, w(test));
        sseNoTarget = sseNoTarget + weightedSSE(y(test), ...
            X(test, [1 4 5]) * noTargetBeta, w(test));
        sseNoDistractor = sseNoDistractor + weightedSSE(y(test), ...
            X(test, [1 2 3]) * noDistractorBeta, w(test));
        sseNull = sseNull + weightedSSE(y(test), ...
            X(test, 1) * nullBeta, w(test));
    end
end
fullR2 = 1 - sseFull / sseNull;
targetUnique = (sseNoTarget - sseFull) / sseNull;
distractorUnique = (sseNoDistractor - sseFull) / sseNull;
end

function beta = regressionCoefficient(X, y, w)
sqrtWeight = sqrt(w(:));
beta = (X .* sqrtWeight) \ (y(:) .* sqrtWeight);
end

function value = weightedSSE(observed, predicted, weight)
value = sum(weight(:) .* (observed(:) - predicted(:)).^2);
end

function S = populationStatistics(target, distractor, bootstrapSamples, seed)
valid = isfinite(target) & isfinite(distractor);
target = double(target(valid));
distractor = double(distractor(valid));
difference = target - distractor;
[pValue, ~, signrankStats] = signrank(target, distractor);
nonzero = difference ~= 0;
ranks = tiedrank(abs(difference(nonzero)));
wPlus = sum(ranks(difference(nonzero) > 0));
wMinus = sum(ranks(difference(nonzero) < 0));
rankBiserial = (wPlus - wMinus) / (wPlus + wMinus);
rng(seed, 'twister');
bootstrapMedian = nan(bootstrapSamples, 1);
n = numel(difference);
for sample = 1:bootstrapSamples
    bootstrapMedian(sample) = median(difference(randi(n, n, 1)));
end
S = struct();
S.nSites = n;
S.targetMedian = median(target);
S.distractorMedian = median(distractor);
S.differenceMedian = median(difference);
S.differenceMean = mean(difference);
S.differenceBootstrap95CI = prctile(bootstrapMedian, [2.5 97.5]);
S.signrankP = pValue;
S.signrankStatistic = signrankStats.signedrank;
S.rankBiserial = rankBiserial;
S.cohenDz = mean(difference) / std(difference, 0);
S.fractionTargetGreater = mean(difference > 0);
end

function QC = modelDesignSummary(M)
QC = struct();
QC.allFullRank = all(M.weightedDesignRank == 5);
QC.conditionMedian = median(M.weightedConditionNumber);
QC.conditionRange = [min(M.weightedConditionNumber), ...
    max(M.weightedConditionNumber)];
QC.crossCorrelationMedian = ...
    median(M.weightedMaxAbsTargetDistractorCorrelation);
QC.crossCorrelationRange = [min(M.weightedMaxAbsTargetDistractorCorrelation), ...
    max(M.weightedMaxAbsTargetDistractorCorrelation)];
end

function printDesignDiagnostics(name, QC)
fprintf('  %s design: rank %d/%d, cond %.3f, max target-distractor |r| %.3f.\n', ...
    name, QC.rank, QC.nPredictors, QC.conditionNumber, ...
    QC.maxAbsTargetDistractorCorrelation);
end

function printModelSummary(name, M)
S = M.cvUniqueStatistics;
D = modelDesignSummary(M);
fprintf('\n%s (%d sites)\n', name, numel(M.siteIndexGlobal));
fprintf(['  Main CV unique target-minus-distractor: median %.5f, ' ...
    '95%% bootstrap CI [%.5f %.5f], p=%.4g, rank-biserial %.3f, ' ...
    'Cohen dz %.3f.\n'], S.differenceMedian, ...
    S.differenceBootstrap95CI(1), S.differenceBootstrap95CI(2), ...
    S.signrankP, S.rankBiserial, S.cohenDz);
fprintf('  Median unique target %.5f; distractor %.5f; target greater %.1f%%.\n', ...
    S.targetMedian, S.distractorMedian, 100 * S.fractionTargetGreater);
fprintf(['  Weighted designs full rank: %d; median condition number %.3f ' ...
    '(range %.3f-%.3f); median max cross-correlation %.3f.\n'], ...
    D.allFullRank, D.conditionMedian, D.conditionRange(1), ...
    D.conditionRange(2), D.crossCorrelationMedian);
end

function fig = makeModelFigure(M, modelName, visibility)
targetColor = [0.82 0.22 0.15];
distractorColor = [0.15 0.39 0.68];
fig = figure('Color', 'w', 'Position', [50 80 1450 520], ...
    'Visible', visibility, 'Name', modelName, 'NumberTitle', 'off');
tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
scatter(M.distractorAmplitude, M.targetAmplitude, 32, ...
    targetColor, 'filled', 'MarkerFaceAlpha', 0.68, ...
    'MarkerEdgeColor', distractorColor, 'LineWidth', 0.45);
hold on;
limit = max([M.targetAmplitude; M.distractorAmplitude], [], 'omitnan') * 1.05;
plot([0 limit], [0 limit], ':', 'Color', [0.30 0.31 0.32], 'LineWidth', 1.4);
xlim([0 limit]); ylim([0 limit]); axis square;
xlabel('Distractor amplitude'); ylabel('Target amplitude');
title('Raw harmonic amplitudes');
formatAxes(gca);

nexttile;
difference = M.targetMinusDistractorAmplitude;
histogram(difference, 24, 'FaceColor', [0.48 0.50 0.52], ...
    'EdgeColor', 'none');
hold on;
xline(0, ':', 'Color', [0.25 0.26 0.27], 'LineWidth', 1.3);
xline(median(difference), '-', 'Color', targetColor, 'LineWidth', 2.4);
xlabel('Target - distractor amplitude'); ylabel('Sites');
raw = M.rawAmplitudeStatistics;
title(sprintf('Descriptive median %.3f, p=%.3g', ...
    raw.differenceMedian, raw.signrankP));
formatAxes(gca);

nexttile;
scatter(M.cvDistractorUniqueR2, M.cvTargetUniqueR2, 34, ...
    [0.30 0.58 0.42], 'filled', 'MarkerFaceAlpha', 0.72);
hold on;
allValues = [M.cvTargetUniqueR2; M.cvDistractorUniqueR2];
low = min(allValues, [], 'omitnan');
high = max(allValues, [], 'omitnan');
padding = max((high - low) * 0.05, 1e-4);
plot([low-padding high+padding], [low-padding high+padding], ':', ...
    'Color', [0.30 0.31 0.32], 'LineWidth', 1.4);
xlim([low-padding high+padding]); ylim([low-padding high+padding]); axis square;
xlabel('CV unique distractor contribution');
ylabel('CV unique target contribution');
main = M.cvUniqueStatistics;
title(sprintf(['Main test: median difference %.4f\n' ...
    '95%% CI [%.4f, %.4f], p=%.3g'], main.differenceMedian, ...
    main.differenceBootstrap95CI(1), main.differenceBootstrap95CI(2), ...
    main.signrankP));
formatAxes(gca);
sgtitle(sprintf('%s, IT 300-500 ms (N=%d)', ...
    modelName, numel(M.siteIndexGlobal)), 'FontWeight', 'bold');
end

function fig = makeOverviewFigure(M360, M180, visibility)
fig = figure('Color', 'w', 'Position', [80 100 1150 520], ...
    'Visible', visibility, 'Name', 'IT orientation CV overview', ...
    'NumberTitle', 'off');
tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
drawDifferenceOverview(M360, '360-degree directed', [0.80 0.25 0.16]);
drawDifferenceOverview(M180, '180-degree axial', [0.18 0.50 0.65]);
sgtitle(['Cross-validated unique target minus distractor orientation ' ...
    'contribution'], 'FontWeight', 'bold');
end

function drawDifferenceOverview(M, label, color)
nexttile;
difference = M.cvTargetMinusDistractorUniqueR2;
histogram(difference, 24, 'FaceColor', color, 'FaceAlpha', 0.78, ...
    'EdgeColor', 'none');
hold on;
xline(0, ':', 'Color', [0.26 0.27 0.28], 'LineWidth', 1.4);
S = M.cvUniqueStatistics;
xline(S.differenceMedian, '-', 'Color', color, 'LineWidth', 2.6);
yl = ylim;
plot(S.differenceBootstrap95CI, [0.91 0.91] * yl(2), '-', ...
    'Color', color, 'LineWidth', 4);
xlabel('CV unique target - distractor contribution');
ylabel('IT sites');
title({label, sprintf('median %.4f [%.4f, %.4f], p=%.3g', ...
    S.differenceMedian, S.differenceBootstrap95CI(1), ...
    S.differenceBootstrap95CI(2), S.signrankP)});
formatAxes(gca);
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
ax.FontSize = 11.5;
ax.LineWidth = 1.1;
ax.GridAlpha = 0.13;
ax.Layer = 'top';
end

function saveFigure(fig, pngPath, pdfPath, inches)
set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 inches], ...
    'PaperSize', inches);
print(fig, pngPath, '-dpng', '-r220');
print(fig, pdfPath, '-dpdf', '-painters');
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
