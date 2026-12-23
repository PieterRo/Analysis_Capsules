function OUT = IT_target_axis_attention_direction_relation_N(varargin)
%IT_TARGET_AXIS_ATTENTION_DIRECTION_RELATION_N Relate two IT preferences.
% Uses only independently selected IT sites significant for both the late
% target-capsule axial effect and rotational attention-field direction.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('PermutationSamples', 100000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1000 && x == floor(x));
p.addParameter('BootstrapSamples', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('VarianceFloorFraction', 1e-3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('RandomSeed', 200926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
orientationFile = fullfile(cfg.resultsDir, ...
    'IT_target_distractor_capsule_orientation_regression_300to500ms_N.mat');
rotationFile = fullfile(cfg.resultsDir, ...
    ['Attention_rotation_compatibility_noise_V1_V4_IT_' ...
    '300to500ms_ITfunctional_N.mat']);
geometryFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
responseFile = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
assert(isfile(orientationFile), 'Missing %s.', orientationFile);
assert(isfile(rotationFile), 'Missing %s.', rotationFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);

A = load(orientationFile, 'OUT');
T = load(rotationFile, 'OUT');
G = load(geometryFile, 'Tall_IT', 'ALLCOORDS', 'RTAB384', 'RFrange');
A = A.OUT;
rotation = T.OUT.ITRotation;
R = load_capsules_struct_exclusion_aware(responseFile, 'N', 'cfg', cfg);

primarySites = double(A.primarySiteIndexGlobal(:));
assert(numel(primarySites) == 111, ...
    'Expected the independently selected primary population of 111 sites.');
[condition, stimulusGeometry, geometryQC] = buildGeometry( ...
    G.ALLCOORDS, G.RTAB384);
[response, responseVariance, responseQC] = reconstructResponses( ...
    R, primarySites, condition, opt);
X = axialDesign(condition.targetAxisDeg, condition.distractorAxisDeg);

[targetP, targetF, beta, fitQC] = targetNestedFTests( ...
    response, responseVariance, X, opt);
assert(isequal(double(A.model180.siteIndexGlobal(:)), primarySites), ...
    'Saved 180-degree model and primary site order differ.');
betaDifference = beta - double(A.model180.beta);
maxBetaDifference = max(abs(betaDifference(:)));
assert(maxBetaDifference < 1e-10, ...
    'Reconstructed weighted betas differ from the saved model (max %.3g).', ...
    maxBetaDifference);

targetPreferenceDeg = mod(0.5 * atan2d(beta(:, 3), beta(:, 2)), 180);
[found, rotationRow] = ismember(primarySites, ...
    double(rotation.siteIndexGlobal(:)));
assert(all(found), 'Some primary IT sites are absent from the rotation fit.');
attentionPreferenceDeg = double(rotation.preferenceDeg(rotationRow));
rotationP = double(rotation.pValue(rotationRow));
validPreference = isfinite(targetPreferenceDeg) & ...
    isfinite(attentionPreferenceDeg) & isfinite(targetP) & isfinite(rotationP);
targetSignificant = validPreference & targetP < opt.Alpha;
rotationSignificant = validPreference & rotationP < opt.Alpha;
doublySignificant = targetSignificant & rotationSignificant;
assert(nnz(doublySignificant) >= 8, ...
    'Need at least eight doubly significant sites for the requested examples.');

signedOffsetDeg = nan(size(primarySites));
signedOffsetDeg(validPreference) = axialSignedDifference( ...
    targetPreferenceDeg(validPreference), ...
    attentionPreferenceDeg(validPreference));
acuteOffsetDeg = abs(signedOffsetDeg);
relation = relationStatistics(targetPreferenceDeg(doublySignificant), ...
    attentionPreferenceDeg(doublySignificant), opt, opt.RandomSeed);

targetFDR = benjaminiHochberg(targetP, opt.Alpha);
rotationFDR = benjaminiHochberg(rotationP, opt.Alpha);
doublySignificantFDR = validPreference & targetFDR & rotationFDR;
fdrSensitivity = struct();
fdrSensitivity.targetSignificant = targetFDR;
fdrSensitivity.rotationSignificant = rotationFDR;
fdrSensitivity.doublySignificant = doublySignificantFDR;
fdrSensitivity.nDoublySignificant = nnz(doublySignificantFDR);
if nnz(doublySignificantFDR) >= 3
    fdrSensitivity.relation = relationStatistics( ...
        targetPreferenceDeg(doublySignificantFDR), ...
        attentionPreferenceDeg(doublySignificantFDR), opt, ...
        opt.RandomSeed + 1000000);
else
    fdrSensitivity.relation = struct();
end

designQC = preferenceDesignDiagnostics(condition);
doubleRows = find(doublySignificant);
[~, order] = sort(acuteOffsetDeg(doubleRows));
orderedRows = doubleRows(order);
selectionPositions = round(linspace(1, numel(orderedRows), 8));
exampleRows = orderedRows(selectionPositions);
examples = buildExamples(exampleRows, primarySites, targetPreferenceDeg, ...
    attentionPreferenceDeg, targetP, rotationP, acuteOffsetDeg, ...
    stimulusGeometry);

fprintf('\nIT target-axis versus rotational-attention preference\n');
fprintf('  Primary independently selected sites: %d.\n', numel(primarySites));
fprintf('  Target axial p<%.3f: %d; rotation p<%.3f: %d; both: %d.\n', ...
    opt.Alpha, nnz(targetSignificant), opt.Alpha, ...
    nnz(rotationSignificant), nnz(doublySignificant));
fprintf('  Reconstructed beta max absolute error: %.3g.\n', maxBetaDifference);
fprintf(['  Median acute offset %.2f deg, bootstrap 95%% CI [%.2f %.2f]; ' ...
    'resultant %.3f, permutation p=%.4g.\n'], ...
    relation.medianAcuteDeg, relation.medianAcuteBootstrap95CI(1), ...
    relation.medianAcuteBootstrap95CI(2), relation.resultant, ...
    relation.resultantPermutationP);
fprintf(['  Orthogonal score %.3f, one-sided permutation p=%.4g; ' ...
    'parallel-like %d/%d, orthogonal-like %d/%d.\n'], ...
    relation.orthogonalScore, relation.orthogonalPermutationP, ...
    relation.nParallelLike, relation.nSites, relation.nOrthogonalLike, ...
    relation.nSites);
fprintf(['  Balanced-design max |corr| between target axial and ' ...
    'attention-direction terms: %.4f.\n'], ...
    designQC.maxAbsTargetAxisAttentionCorrelation);
fprintf(['  Within-stimulus target-axis versus D-to-T geometry: ' ...
    '%.2f-%.2f deg (median %.2f).\n'], ...
    designQC.withinStimulusOffsetRangeDeg(1), ...
    designQC.withinStimulusOffsetRangeDeg(2), ...
    designQC.withinStimulusOffsetMedianDeg);
fprintf('  Representative example global sites: %s.\n', ...
    mat2str([examples.siteIndexGlobal]));
fprintf('  BH-FDR double-significant sensitivity: %d sites.\n', ...
    fdrSensitivity.nDoublySignificant);

OUT = struct();
OUT.description = ['Relationship between preferred target-capsule axial ' ...
    'orientation and preferred rotational-attention-field direction in IT.'];
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.options = opt;
OUT.primarySiteIndexGlobal = primarySites;
OUT.targetOrientationPValue = targetP;
OUT.targetOrientationFStatistic = targetF;
OUT.targetOrientationPreferenceDeg = targetPreferenceDeg;
OUT.attentionRotationPValue = rotationP;
OUT.attentionRotationPreferenceDeg = attentionPreferenceDeg;
OUT.targetSignificant = targetSignificant;
OUT.rotationSignificant = rotationSignificant;
OUT.doublySignificant = doublySignificant;
OUT.signedAxialOffsetDeg = signedOffsetDeg;
OUT.acuteOffsetDeg = acuteOffsetDeg;
OUT.relation = relation;
OUT.fdrSensitivity = fdrSensitivity;
OUT.beta = beta;
OUT.betaValidationMaxAbsDifference = maxBetaDifference;
OUT.fitQC = fitQC;
OUT.geometryQC = geometryQC;
OUT.responseQC = responseQC;
OUT.designQC = designQC;
OUT.examples = examples;
OUT.targetSignificanceDefinition = ['Weighted nested F test comparing ' ...
    'the full axial model [1, target cos2/sin2, distractor cos2/sin2] ' ...
    'against distractor-only [1, distractor cos2/sin2], df1=2.'];
OUT.rotationSignificanceDefinition = ['Existing weighted late nested F-test ' ...
    'ITRotation.pValue from the attention-rotation analysis.'];
OUT.primarySelectionDefinition = ['Intersection of target-orientation ' ...
    'p<0.05 and attention-rotation p<0.05 among the independently selected ' ...
    '111-site visual-response population; both thresholds uncorrected.'];
OUT.permutationDefinition = sprintf(['Permute attention-direction preferences ' ...
    'across the doubly significant sites %d times, preserving both marginal ' ...
    'preference distributions. One test uses doubled-angle resultant length; ' ...
    'the orthogonal test uses -mean(cos(2 offset)).'], ...
    opt.PermutationSamples);
OUT.geometryCaveat = ['Neural preference offsets are across-site fitted ' ...
    'preferences. They are not the geometric target-axis-to-D-to-T angle ' ...
    'within a single stimulus.'];
OUT.sourceFiles = {orientationFile, rotationFile, geometryFile, responseFile};

stem = 'IT_target_axis_attention_direction_relation_300to500ms_N';
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.populationFigurePng = fullfile(cfg.resultsDir, ...
    [stem '_population.png']);
OUT.populationFigurePdf = fullfile(cfg.resultsDir, ...
    [stem '_population.pdf']);
OUT.examplesFigurePng = fullfile(cfg.resultsDir, ...
    [stem '_eight_examples.png']);
OUT.examplesFigurePdf = fullfile(cfg.resultsDir, ...
    [stem '_eight_examples.pdf']);

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
populationFigure = makePopulationFigure(OUT, visibility);
examplesFigure = makeExamplesFigure(OUT, G, visibility);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    saveFigure(populationFigure, OUT.populationFigurePng, ...
        OUT.populationFigurePdf, [10.5 6.8]);
    saveFigure(examplesFigure, OUT.examplesFigurePng, ...
        OUT.examplesFigurePdf, [15.5 13.5]);
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s and %s\n', OUT.populationFigurePng, ...
        OUT.populationFigurePdf);
    fprintf('Saved %s and %s\n', OUT.examplesFigurePng, ...
        OUT.examplesFigurePdf);
end
if ~opt.Visible
    close(populationFigure);
    close(examplesFigure);
else
    OUT.figures = [populationFigure examplesFigure];
end
end

function [C, S, QC] = buildGeometry(ALLCOORDS, RTAB384)
nStimuli = size(RTAB384, 1);
assert(nStimuli == 384, 'Expected 384 stimuli.');
S = struct();
S.targetAxisDeg = nan(nStimuli, 1);
S.distractorAxisDeg = nan(nStimuli, 1);
S.attentionDirectionDeg = nan(nStimuli, 1);
for stimulus = 1:nStimuli
    coords = ALLCOORDS.(sprintf('stim_%d', stimulus));
    S.targetAxisDeg(stimulus) = endpointAngle(coords.s, coords.t_fig);
    S.distractorAxisDeg(stimulus) = endpointAngle(coords.s, coords.t_back);
    S.attentionDirectionDeg(stimulus) = endpointAngle( ...
        coords.t_back, coords.t_fig);
end

C.quartet = repelem((1:96)', 2);
C.assignment = repmat((1:2)', 96, 1);
C.pairStimuli = zeros(192, 2);
C.targetAxisDeg = nan(192, 1);
C.distractorAxisDeg = nan(192, 1);
C.attentionDirectionDeg = nan(192, 1);
maxColorVariantError = 0;
maxSwapError = 0;
for quartet = 1:96
    members = quartetMembers(quartet);
    pairs = {members([1 3]), members([2 4])};
    for assignment = 1:2
        row = 2 * quartet - 2 + assignment;
        stimuli = pairs{assignment};
        C.pairStimuli(row, :) = stimuli;
        C.targetAxisDeg(row) = S.targetAxisDeg(stimuli(1));
        C.distractorAxisDeg(row) = S.distractorAxisDeg(stimuli(1));
        C.attentionDirectionDeg(row) = S.attentionDirectionDeg(stimuli(1));
        maxColorVariantError = max([maxColorVariantError, ...
            abs(axialSignedDifference(S.targetAxisDeg(stimuli(1)), ...
            S.targetAxisDeg(stimuli(2)))), ...
            abs(axialSignedDifference(S.distractorAxisDeg(stimuli(1)), ...
            S.distractorAxisDeg(stimuli(2))))]);
    end
    rowA = 2 * quartet - 1;
    rowB = 2 * quartet;
    maxSwapError = max([maxSwapError, ...
        abs(axialSignedDifference(C.targetAxisDeg(rowA), ...
        C.distractorAxisDeg(rowB))), ...
        abs(axialSignedDifference(C.distractorAxisDeg(rowA), ...
        C.targetAxisDeg(rowB)))]);
end
assert(maxColorVariantError < 1e-10 && maxSwapError < 1e-10, ...
    'Stimulus geometry is not an exact color-balanced swap.');
QC.maxColorVariantAxisErrorDeg = maxColorVariantError;
QC.maxSwapAxisErrorDeg = maxSwapError;
end

function angle = endpointAngle(startPoint, endPoint)
delta = double(endPoint(:) - startPoint(:));
angle = mod(atan2d(delta(2), delta(1)), 360);
end

function [Y, V, QC] = reconstructResponses(R, sites, condition, opt)
lateIndex = find(all(abs(double(R.timeWindows) - [300 500]) < 1e-9, 2), 1);
spontaneousIndex = find(all(abs(double(R.timeWindows) - [-200 0]) < 1e-9, 2), 1);
assert(~isempty(lateIndex) && ~isempty(spontaneousIndex), ...
    'Expected -200-0 and 300-500 ms response windows.');
[baseline, noiseSD] = spontaneousNormalization(R, sites, spontaneousIndex);
nSites = numel(sites);
nStimuli = size(R.meanAct, 2);
nTrials = trialMatrix(R.nTrials, sites, nStimuli);
mu = reshape(double(R.meanAct(sites, :, lateIndex)), nSites, nStimuli);
meanSq = reshape(double(R.meanSqAct(sites, :, lateIndex)), nSites, nStimuli);
sampleVariance = nan(size(mu));
enough = nTrials > 1 & isfinite(mu) & isfinite(meanSq);
sampleVariance(enough) = max(0, meanSq(enough) - mu(enough).^2) .* ...
    nTrials(enough) ./ (nTrials(enough) - 1);
imputed = false(size(mu));
for site = 1:nSites
    estimated = sampleVariance(site, isfinite(sampleVariance(site, :)) & ...
        sampleVariance(site, :) >= 0);
    needsEstimate = nTrials(site, :) == 1 & isfinite(mu(site, :)) & ...
        isfinite(meanSq(site, :));
    sampleVariance(site, needsEstimate) = median(estimated);
    imputed(site, needsEstimate) = true;
end
normalizedMean = (mu - baseline) ./ noiseSD;
varianceOfMean = sampleVariance ./ nTrials ./ (noiseSD.^2);
Y = nan(nSites, 192);
V = nan(nSites, 192);
for row = 1:192
    stimuli = condition.pairStimuli(row, :);
    Y(:, row) = mean(normalizedMean(:, stimuli), 2);
    V(:, row) = sum(varianceOfMean(:, stimuli), 2) / 4;
end
assert(all(isfinite(Y(:))) && all(isfinite(V(:))) && all(V(:) >= 0), ...
    'Primary sites do not have complete reconstructed responses.');
QC.nSingleTrialVariancesImputed = nnz(imputed);
QC.nSites = nSites;
QC.nColorBalancedObservations = size(Y, 2);
QC.varianceFloorFraction = opt.VarianceFloorFraction;
end

function [baseline, noiseSD] = spontaneousNormalization(R, sites, windowIndex)
nSites = numel(sites);
nStimuli = size(R.meanAct, 2);
nTrials = trialMatrix(R.nTrials, sites, nStimuli);
mu = reshape(double(R.meanAct(sites, :, windowIndex)), nSites, nStimuli);
meanSq = reshape(double(R.meanSqAct(sites, :, windowIndex)), nSites, nStimuli);
baseline = nan(nSites, 1);
noiseSD = nan(nSites, 1);
for site = 1:nSites
    valid = isfinite(mu(site, :)) & isfinite(meanSq(site, :)) & ...
        nTrials(site, :) > 0;
    total = sum(nTrials(site, valid));
    baseline(site) = sum(nTrials(site, valid) .* mu(site, valid)) / total;
    expectedSquared = sum(nTrials(site, valid) .* ...
        meanSq(site, valid)) / total;
    populationVariance = max(0, expectedSquared - baseline(site)^2);
    noiseSD(site) = sqrt(populationVariance * total / (total - 1));
end
assert(all(isfinite(noiseSD) & noiseSD > 0), ...
    'Primary sites require valid spontaneous SD.');
end

function nTrials = trialMatrix(rawTrials, sites, nStimuli)
if isvector(rawTrials)
    nTrials = repmat(double(rawTrials(:))', numel(sites), 1);
else
    nTrials = double(rawTrials(sites, :));
end
assert(size(nTrials, 2) == nStimuli, 'Trial-count dimensions differ.');
end

function X = axialDesign(targetAxisDeg, distractorAxisDeg)
X = [ones(numel(targetAxisDeg), 1), ...
    cosd(2 * targetAxisDeg(:)), sind(2 * targetAxisDeg(:)), ...
    cosd(2 * distractorAxisDeg(:)), sind(2 * distractorAxisDeg(:))];
end

function [pValue, fStatistic, beta, QC] = targetNestedFTests(Y, V, X, opt)
nSites = size(Y, 1);
nObservations = size(Y, 2);
df1 = 2;
df2 = nObservations - size(X, 2);
pValue = nan(nSites, 1);
fStatistic = nan(nSites, 1);
beta = nan(nSites, 5);
conditionNumber = nan(nSites, 1);
for site = 1:nSites
    variance = V(site, :)';
    positive = variance(variance > 0 & isfinite(variance));
    floorValue = max(median(positive) * opt.VarianceFloorFraction, 1e-6);
    weight = 1 ./ max(variance, floorValue);
    y = Y(site, :)';
    [betaFull, sseFull, conditionNumber(site)] = weightedModel(X, y, weight);
    [~, sseReduced] = weightedModel(X(:, [1 4 5]), y, weight);
    numerator = max(sseReduced - sseFull, 0) / df1;
    denominator = sseFull / df2;
    fStatistic(site) = numerator / denominator;
    pValue(site) = fcdf(fStatistic(site), df1, df2, 'upper');
    beta(site, :) = betaFull(:)';
end
QC.dfNumerator = df1;
QC.dfResidual = df2;
QC.weightedConditionNumberMedian = median(conditionNumber);
QC.weightedConditionNumberRange = [min(conditionNumber), max(conditionNumber)];
end

function [beta, sse, conditionNumber] = weightedModel(X, y, weight)
sqrtWeight = sqrt(weight(:));
Xw = X .* sqrtWeight;
yw = y(:) .* sqrtWeight;
assert(rank(Xw) == size(X, 2), 'Weighted design is rank deficient.');
conditionNumber = cond(Xw);
beta = Xw \ yw;
residual = y(:) - X * beta;
sse = sum(weight(:) .* residual.^2);
end

function difference = axialSignedDifference(first, second)
difference = mod(double(first) - double(second) + 90, 180) - 90;
end

function S = relationStatistics(phi, psi, opt, seed)
phi = double(phi(:));
psi = double(psi(:));
assert(numel(phi) == numel(psi) && numel(phi) >= 3);
offset = axialSignedDifference(phi, psi);
acute = abs(offset);
doubledCosine = cosd(2 * offset);
doubledSine = sind(2 * offset);
resultant = hypot(mean(doubledCosine), mean(doubledSine));
orthogonalScore = -mean(doubledCosine);

rng(seed, 'twister');
n = numel(phi);
permutedResultant = nan(opt.PermutationSamples, 1);
permutedOrthogonal = nan(opt.PermutationSamples, 1);
for sample = 1:opt.PermutationSamples
    permutedOffset = axialSignedDifference(phi, psi(randperm(n)));
    cosine = cosd(2 * permutedOffset);
    sine = sind(2 * permutedOffset);
    permutedResultant(sample) = hypot(mean(cosine), mean(sine));
    permutedOrthogonal(sample) = -mean(cosine);
end
bootstrapMedian = nan(opt.BootstrapSamples, 1);
for sample = 1:opt.BootstrapSamples
    bootstrapMedian(sample) = median(acute(randi(n, n, 1)));
end

S = struct();
S.nSites = n;
S.signedOffsetDeg = offset;
S.acuteOffsetDeg = acute;
S.medianAcuteDeg = median(acute);
S.medianAcuteBootstrap95CI = prctile(bootstrapMedian, [2.5 97.5]);
S.resultant = resultant;
S.resultantMeanOffsetDeg = 0.5 * atan2d(mean(doubledSine), ...
    mean(doubledCosine));
S.resultantPermutationP = (1 + nnz(permutedResultant >= resultant)) / ...
    (opt.PermutationSamples + 1);
S.orthogonalScore = orthogonalScore;
S.orthogonalPermutationP = (1 + ...
    nnz(permutedOrthogonal >= orthogonalScore)) / ...
    (opt.PermutationSamples + 1);
S.nParallelLike = nnz(acute <= 22.5);
S.nOrthogonalLike = nnz(acute >= 67.5);
S.parallelFraction = S.nParallelLike / n;
S.orthogonalFraction = S.nOrthogonalLike / n;
S.permutationSamples = opt.PermutationSamples;
S.bootstrapSamples = opt.BootstrapSamples;
end

function significant = benjaminiHochberg(pValue, alpha)
significant = false(size(pValue));
validRows = find(isfinite(pValue));
[sortedP, order] = sort(pValue(validRows));
threshold = alpha * (1:numel(sortedP))' / numel(sortedP);
last = find(sortedP <= threshold, 1, 'last');
if ~isempty(last)
    significant(validRows(order(1:last))) = true;
end
end

function QC = preferenceDesignDiagnostics(condition)
targetTerms = [cosd(2 * condition.targetAxisDeg), ...
    sind(2 * condition.targetAxisDeg)];
attentionTerms = [cosd(condition.attentionDirectionDeg), ...
    sind(condition.attentionDirectionDeg)];
correlation = corr(targetTerms, attentionTerms);
withinStimulus = abs(axialSignedDifference( ...
    condition.targetAxisDeg, condition.attentionDirectionDeg));
QC.targetAxisAttentionCorrelation = correlation;
QC.maxAbsTargetAxisAttentionCorrelation = max(abs(correlation(:)));
QC.withinStimulusOffsetRangeDeg = [min(withinStimulus), max(withinStimulus)];
QC.withinStimulusOffsetMedianDeg = median(withinStimulus);
end

function examples = buildExamples(rows, sites, phi, psi, targetP, ...
        rotationP, acute, stimulusGeometry)
template = struct('siteRow', [], 'siteIndexGlobal', [], ...
    'targetPreferenceDeg', [], 'attentionPreferenceDeg', [], ...
    'targetPValue', [], 'rotationPValue', [], 'acuteOffsetDeg', [], ...
    'targetMatchStimulus', [], 'targetMatchResidualDeg', [], ...
    'attentionMatchStimulus', [], 'attentionMatchResidualDeg', []);
examples = repmat(template, numel(rows), 1);
for index = 1:numel(rows)
    row = rows(index);
    targetResidual = abs(axialSignedDifference( ...
        stimulusGeometry.targetAxisDeg, phi(row)));
    attentionResidual = abs(circularDifference( ...
        stimulusGeometry.attentionDirectionDeg, psi(row)));
    [targetMinimum, targetStimulus] = min(targetResidual);
    [attentionMinimum, attentionStimulus] = min(attentionResidual);
    examples(index).siteRow = row;
    examples(index).siteIndexGlobal = sites(row);
    examples(index).targetPreferenceDeg = phi(row);
    examples(index).attentionPreferenceDeg = psi(row);
    examples(index).targetPValue = targetP(row);
    examples(index).rotationPValue = rotationP(row);
    examples(index).acuteOffsetDeg = acute(row);
    examples(index).targetMatchStimulus = targetStimulus;
    examples(index).targetMatchResidualDeg = targetMinimum;
    examples(index).attentionMatchStimulus = attentionStimulus;
    examples(index).attentionMatchResidualDeg = attentionMinimum;
end
end

function difference = circularDifference(first, second)
difference = mod(double(first) - double(second) + 180, 360) - 180;
end

function fig = makePopulationFigure(OUT, visibility)
relation = OUT.relation;
fig = figure('Color', 'w', 'Position', [80 80 1160 760], ...
    'Visible', visibility, 'Name', 'IT preference relation', ...
    'NumberTitle', 'off');
ax = axes('Parent', fig, 'Position', [0.10 0.18 0.84 0.67]);
edges = 0:10:90;
histogram(ax, relation.acuteOffsetDeg, edges, ...
    'FaceColor', [0.56 0.58 0.60], 'EdgeColor', 'w', 'LineWidth', 1.1);
hold(ax, 'on');
expected = relation.nSites / (numel(edges) - 1);
yline(ax, expected, ':', 'Uniform expected count', ...
    'Color', [0.18 0.19 0.20], 'LineWidth', 1.6, ...
    'LabelHorizontalAlignment', 'left');
xline(ax, relation.medianAcuteDeg, '-', 'Observed median', ...
    'Color', [0.78 0.19 0.14], 'LineWidth', 2.5, ...
    'LabelVerticalAlignment', 'bottom');
ci = relation.medianAcuteBootstrap95CI;
xline(ax, ci(1), '--', 'Color', [0.78 0.19 0.14], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
xline(ax, ci(2), '--', 'Color', [0.78 0.19 0.14], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');

exampleOffsets = [OUT.examples.acuteOffsetDeg];
exampleSites = [OUT.examples.siteIndexGlobal];
yMaximum = max([ylim(ax), expected + 1]);
ylim(ax, [0 yMaximum * 1.22]);
for index = 1:numel(exampleOffsets)
    y = yMaximum * (1.03 + 0.07 * mod(index, 2));
    plot(ax, exampleOffsets(index), y, 'v', 'MarkerSize', 7, ...
        'MarkerFaceColor', [0.12 0.48 0.31], 'MarkerEdgeColor', 'w');
    text(ax, exampleOffsets(index), y + 0.02 * yMaximum, ...
        sprintf('%d', exampleSites(index)), 'Rotation', 90, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
        'FontSize', 9, 'Color', [0.08 0.30 0.20]);
end
xlim(ax, [0 90]);
xticks(ax, 0:15:90);
xlabel(ax, 'Acute preference offset (degrees; 0=parallel, 90=orthogonal)');
ylabel(ax, 'Doubly significant IT sites');
subtitle = sprintf(['Resultant R=%.3f, permutation p=%.3g | ' ...
    'orthogonal p=%.3g | median %.1f deg [%.1f, %.1f]'], ...
    relation.resultant, relation.resultantPermutationP, ...
    relation.orthogonalPermutationP, relation.medianAcuteDeg, ...
    ci(1), ci(2));
title(ax, {sprintf(['Target-axis versus rotational-attention preference ' ...
    '(N=%d)'], relation.nSites), subtitle}, 'FontWeight', 'bold');
formatAxes(ax);
annotation(fig, 'textbox', [0.07 0.035 0.86 0.085], ...
    'String', sprintf(['Green markers identify the eight example sites. ' ...
    'Parallel-like: %d/%d (<=22.5 deg); orthogonal-like: %d/%d ' ...
    '(>=67.5 deg). Failure to reject the permutation null is not evidence ' ...
    'of equivalence.'], relation.nParallelLike, relation.nSites, ...
    relation.nOrthogonalLike, relation.nSites), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11.5, 'Color', [0.25 0.27 0.28]);
end

function fig = makeExamplesFigure(OUT, G, visibility)
fig = figure('Color', 'w', 'Position', [30 30 1760 1500], ...
    'Visible', visibility, 'Name', 'Eight IT preference examples', ...
    'NumberTitle', 'off');
titleAxes = axes('Parent', fig, 'Position', [0.03 0.955 0.94 0.035], ...
    'Visible', 'off');
text(titleAxes, 0.5, 0.5, ['Eight doubly significant IT sites spanning ' ...
    'the observed preference-offset distribution'], ...
    'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'FontSize', 19, 'FontWeight', 'bold');
for index = 1:8
    column = mod(index - 1, 2);
    row = floor((index - 1) / 2);
    blockX = 0.025 + column * 0.495;
    blockY = 0.72 - row * 0.22;
    example = OUT.examples(index);
    targetPText = formatPValue(example.targetPValue);
    rotationPText = formatPValue(example.rotationPValue);
    annotation(fig, 'textbox', [blockX blockY + 0.185 0.46 0.035], ...
        'String', sprintf(['Site %d | acute offset %.1f deg | ' ...
        'target p=%s | rotation p=%s'], ...
        example.siteIndexGlobal, example.acuteOffsetDeg, ...
        targetPText, rotationPText), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'FontSize', 10, 'FontWeight', 'bold');
    annotation(fig, 'textbox', ...
        [blockX + 0.005 blockY + 0.15 0.115 0.032], ...
        'String', sprintf('Preference glyph\nred %.0f deg | green %.0f deg', ...
        example.targetPreferenceDeg, mod(example.attentionPreferenceDeg, 360)), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'FontSize', 9, 'FontWeight', 'bold');
    annotation(fig, 'textbox', ...
        [blockX + 0.13 blockY + 0.15 0.155 0.032], ...
        'String', sprintf(['Nearest target-axis match\nstim %d | ' ...
        'residual %.1f deg'], example.targetMatchStimulus, ...
        example.targetMatchResidualDeg), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'FontSize', 8.5, 'FontWeight', 'bold');
    annotation(fig, 'textbox', ...
        [blockX + 0.30 blockY + 0.15 0.155 0.032], ...
        'String', sprintf(['Nearest attention-direction match\nstim %d | ' ...
        'residual %.1f deg'], example.attentionMatchStimulus, ...
        example.attentionMatchResidualDeg), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'FontSize', 8.5, 'FontWeight', 'bold');
    glyphAxes = axes('Parent', fig, 'Position', ...
        [blockX + 0.005 blockY + 0.015 0.115 0.132]);
    drawPreferenceGlyph(glyphAxes, example);
    targetAxes = axes('Parent', fig, 'Position', ...
        [blockX + 0.13 blockY + 0.015 0.155 0.132]);
    drawStimulusExample(targetAxes, G, example.targetMatchStimulus);
    attentionAxes = axes('Parent', fig, 'Position', ...
        [blockX + 0.30 blockY + 0.015 0.155 0.132]);
    drawStimulusExample(attentionAxes, G, example.attentionMatchStimulus);
end
annotation(fig, 'textbox', [0.03 0.006 0.94 0.035], ...
    'String', ['Red: undirected preferred target-capsule axis. Green: ' ...
    'preferred D-to-T attention-field arrow. In thumbnails, T/D identify ' ...
    'the assigned capsules; the two stimuli are selected independently ' ...
    'and need not be the same configuration. The cue itself is not rendered.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 10.5, 'Color', [0.23 0.25 0.26]);
end

function value = formatPValue(pValue)
if pValue < 1e-300
    value = '<1e-300';
else
    value = sprintf('%.2g', pValue);
end
end

function drawPreferenceGlyph(ax, example)
hold(ax, 'on');
theta = linspace(0, 2*pi, 361);
plot(ax, cos(theta), sin(theta), '-', 'Color', [0.72 0.73 0.74]);
phi = example.targetPreferenceDeg;
plot(ax, [-cosd(phi) cosd(phi)], [-sind(phi) sind(phi)], '-', ...
    'Color', [0.82 0.18 0.13], 'LineWidth', 3.2);
psi = example.attentionPreferenceDeg;
quiver(ax, 0, 0, 0.92*cosd(psi), 0.92*sind(psi), 0, ...
    'Color', [0.08 0.56 0.29], 'LineWidth', 3, 'MaxHeadSize', 0.55);
plot(ax, 0, 0, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 4);
axis(ax, 'equal');
xlim(ax, [-1.12 1.12]); ylim(ax, [-1.12 1.12]);
axis(ax, 'off');
end

function drawStimulusExample(ax, G, stimulus)
colors.purple = [0.52 0.30 0.72];
colors.yellowArm = [0.98 0.84 0.08];
colors.yellowDot = [1.00 0.95 0.15];
[imageData, ~, meta] = render_stim_with_masks2( ...
    G.ALLCOORDS, G.RTAB384, stimulus, 'DrawDots', false, ...
    'Background', [0.56 0.56 0.56], 'Colors', colors);
image(ax, imageData);
axis(ax, 'image');
axis(ax, 'off');
hold(ax, 'on');
width = double(meta.imageSize(1));
height = double(meta.imageSize(2));
toImage = @(point) [point(1) + width/2, height/2 - point(2)];
junction = toImage(double(meta.s(:))');
targetEnd = toImage(double(meta.t_fig(:))');
distractorEnd = toImage(double(meta.t_back(:))');
targetCenter = 0.5 * (junction + targetEnd);
distractorCenter = 0.5 * (junction + distractorEnd);
plot(ax, [junction(1) targetEnd(1)], [junction(2) targetEnd(2)], '-', ...
    'Color', [0.82 0.18 0.13], 'LineWidth', 2.2);
direction = targetCenter - distractorCenter;
origin = distractorCenter + 0.20 * direction;
segment = 0.55 * direction;
quiver(ax, origin(1), origin(2), segment(1), segment(2), 0, ...
    'Color', [0.08 0.56 0.29], 'LineWidth', 2.4, 'MaxHeadSize', 0.8);
drawCapsuleLabel(ax, targetCenter, 'T');
drawCapsuleLabel(ax, distractorCenter, 'D');
end

function drawCapsuleLabel(ax, center, label)
text(ax, center(1), center(2), label, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'FontSize', 9, 'FontWeight', 'bold', ...
    'Color', [0.06 0.08 0.09], 'BackgroundColor', 'w', 'Margin', 1);
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
ax.FontSize = 12;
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
