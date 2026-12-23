function OUT = IT_target_axis_time_resolved_CV_N(varargin)
%IT_TARGET_AXIS_TIME_RESOLVED_CV_N Time-resolved IT target-axis advantage.
% Fits the fixed 180-degree target/distractor orientation model in each
% native 10-ms bin and tests positive target-minus-distractor clusters.

p = inputParser;
p.addParameter('Monkey', 'N', @(x) any(strcmpi(string(x), ["N" "F"])));
p.addParameter('Config', struct(), @isstruct);
p.addParameter('EvaluationMode', 'crossValidated', ...
    @(x) any(strcmpi(string(x), ["crossValidated" "inSample"])));
p.addParameter('NumFolds', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('BootstrapSamples', 5000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('ClusterPermutations', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 10000 && x == floor(x));
p.addParameter('ClusterFormingAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 0.5);
p.addParameter('ClusterAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 0.5);
p.addParameter('VarianceFloorFraction', 1e-3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('RandomSeed', 210926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ReferenceFile', '', @(x) ischar(x) || isstring(x));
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
inSample = strcmpi(opt.EvaluationMode, 'inSample');
monkeyName = 'Mr Nilson';
if opt.Monkey == 'F'
    monkeyName = 'Figaro';
end
referenceFile = fullfile(cfg.resultsDir, ...
    ['IT_target_distractor_capsule_orientation_regression_300to500ms_' opt.Monkey '.mat']);
if ~isempty(char(opt.ReferenceFile))
    referenceFile = char(opt.ReferenceFile);
end
geometryFile = fullfile(cfg.matDir, ['Tall_IT_lines_' opt.Monkey '.mat']);
summaryFile = fullfile(cfg.matDir, ['SNR_capsules_' opt.Monkey '_d12.mat']);
responseFile = fullfile(cfg.matDir, ['Resp_capsules_' opt.Monkey '_d12.mat']);
if opt.Monkey == 'F'
    if ~isfile(geometryFile)
        geometryFile = fullfile(fileparts(cfg.resultsRoot), ...
            'Figaro files', 'Tall_IT_lines_F.mat');
    end
    if ~isfile(summaryFile)
        summaryFile = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
    end
    if ~isfile(responseFile)
        responseFile = fullfile(cfg.resultsDir, 'Resp_capsules_F_d12.mat');
    end
end
assert(isfile(referenceFile), 'Missing %s.', referenceFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(summaryFile), 'Missing %s.', summaryFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);

referenceData = load(referenceFile, 'OUT');
reference = referenceData.OUT;
assert(strcmp(reference.monkey, monkeyName), 'Reference belongs to a different monkey.');
if ~isempty(opt.AbsPeakCorrection)
    assert(isfield(reference, 'absPeakCorrected') && reference.absPeakCorrected, ...
        'Corrected time courses require a corrected late-window reference.');
end
if opt.Monkey == 'F'
    G = load(geometryFile, 'ALLCOORDS', 'ALLTAB');
    G.RTAB384 = G.ALLTAB;
    summary = load_capsules_struct_exclusion_aware(summaryFile, 'F', ...
        'cfg', cfg, 'sessions', [1 2 3], 'dayCol', 10, ...
        'expectedMaxStim', 216, 'AbsPeakCorrection', opt.AbsPeakCorrection);
    response = load_capsules_struct_exclusion_aware(responseFile, 'F', ...
        'cfg', cfg, 'sessions', [1 2 3], 'dayCol', 10, ...
        'expectedMaxStim', 216, 'AbsPeakCorrection', opt.AbsPeakCorrection);
    assert(size(G.RTAB384, 1) == 216, 'Expected 216 Figaro stimuli.');
else
    G = load(geometryFile, 'ALLCOORDS', 'RTAB384');
    summary = load_capsules_struct_exclusion_aware(summaryFile, 'N', ...
        'cfg', cfg, 'AbsPeakCorrection', opt.AbsPeakCorrection);
    response = load_capsules_struct_exclusion_aware(responseFile, 'N', ...
        'cfg', cfg, 'AbsPeakCorrection', opt.AbsPeakCorrection);
    assert(size(G.RTAB384, 1) == 384, 'Expected 384 Nilson stimuli.');
end
assert(size(summary.meanAct, 2) == size(G.RTAB384, 1) && ...
    size(response.meanAct, 2) == size(G.RTAB384, 1), ...
    'Geometry and response stimulus counts differ.');
sites = double(reference.primarySiteIndexGlobal(:));
assert(~isempty(sites) && numel(unique(sites)) == numel(sites) && ...
    isequal(sites, double(reference.model180.siteIndexGlobal(:))), ...
    'Time-resolved analysis must use exactly the saved reference primary sites.');
if isempty(char(opt.ReferenceFile)) && opt.Monkey == 'N'
    assert(numel(sites) == 111, 'Default reference must contain the original 111 sites.');
end
assert(size(response.meanAct, 3) == 70 && ...
    isequal(size(response.timeWindows), [70 2]), ...
    'Expected 70 native response bins.');
assert(all(abs(diff(double(response.timeWindows), 1, 2) - 10) < 1e-9), ...
    'Response bins must all be 10 ms wide.');

[condition, geometryQC] = buildConditions(G.ALLCOORDS, G.RTAB384);
X = axialDesign(condition.targetAxisDeg, condition.distractorAxisDeg);
designQC = designDiagnostics(X);
spontaneousIndex = find(all(abs(double(summary.timeWindows) - [-200 0]) < 1e-9, 2), 1);
assert(~isempty(spontaneousIndex), 'Missing -200 to 0 ms summary window.');
[baseline, noiseSD] = spontaneousNormalization( ...
    summary, sites, spontaneousIndex);
[Y, V, responseQC] = buildTimeResponses( ...
    response, sites, baseline, noiseSD, condition, opt);

[foldByQuartet, foldByCondition, foldQC] = makeFixedFolds( ...
    condition.quartet, opt);
fprintf('\nTime-resolved IT target-axis analysis\n');
fprintf('  Fixed primary sites: %d; bins: %d (%g to %g ms).\n', ...
    numel(sites), size(Y, 3), response.timeWindows(1, 1), ...
    response.timeWindows(end, 2));
fprintf('  Exact endpoint-swap error: %.3g coordinate units.\n', ...
    geometryQC.maxSwapError);
fprintf('  Axial design rank %d/5, condition %.3f, max cross-|r| %.3f.\n', ...
    designQC.rank, designQC.conditionNumber, ...
    designQC.maxAbsTargetDistractorCorrelation);
if inSample
    fprintf('  Full-data fits evaluated on the same %d conditions; no cross-validation.\n', ...
        size(Y, 2));
else
    fprintf('  Fixed globally shared folds: %d repeats x %d folds.\n', ...
        opt.NumRepeats, opt.NumFolds);
end

[fullR2, targetUnique, distractorUnique, weightedCondition] = ...
    crossValidateTimeSeries(Y, V, X, foldByCondition, opt);
delta = targetUnique - distractorUnique;
timeWindows = double(response.timeWindows);
timeCenters = mean(timeWindows, 2)';

summaryTime = summarizeAcrossSites( ...
    targetUnique, distractorUnique, delta, opt);
cluster = positiveClusterSignFlip(delta, timeWindows, opt);
[~, peakIndex] = max(summaryTime.deltaMedian);
peak = struct();
peak.binIndex = peakIndex;
peak.windowMs = timeWindows(peakIndex, :);
peak.centerMs = timeCenters(peakIndex);
peak.deltaMedian = summaryTime.deltaMedian(peakIndex);
peak.deltaBootstrap95CI = summaryTime.deltaBootstrap95CI(:, peakIndex)';
peak.fractionPositive = summaryTime.fractionDeltaPositive(peakIndex);

broad = reference.model180.cvUniqueStatistics;
fprintf(['  Peak median delta: %.5f at %g-%g ms, 95%% bootstrap CI ' ...
    '[%.5f %.5f], %.1f%% sites positive.\n'], peak.deltaMedian, ...
    peak.windowMs(1), peak.windowMs(2), peak.deltaBootstrap95CI(1), ...
    peak.deltaBootstrap95CI(2), 100 * peak.fractionPositive);
if isempty(cluster.observed)
    fprintf('  No positive supra-threshold clusters.\n');
else
    for index = 1:numel(cluster.observed)
        C = cluster.observed(index);
        fprintf('  Cluster %d: %g-%g ms, mass %.3f, corrected p=%.4g%s.\n', ...
            index, C.startMs, C.endMs, C.mass, C.correctedP, ...
            significanceLabel(C.significant));
    end
end
fprintf('  Significant prestimulus cluster: %d.\n', ...
    cluster.hasSignificantPrestimulusCluster);
fprintf(['  Separate original 300-500 ms fit: median delta %.5f, ' ...
    '95%% CI [%.5f %.5f], p=%.4g.\n'], broad.differenceMedian, ...
    broad.differenceBootstrap95CI(1), broad.differenceBootstrap95CI(2), ...
    broad.signrankP);

OUT = struct();
OUT.absPeakCorrected = ~isempty(opt.AbsPeakCorrection);
OUT.description = ['Native 10-ms time course of cross-validated unique ' ...
    'target and distractor axial-orientation contributions in IT.'];
if inSample
    OUT.description = ['Native 10-ms time course of in-sample unique ' ...
        'target and distractor axial-orientation contributions in IT.'];
end
OUT.evaluationMode = char(opt.EvaluationMode);
OUT.monkey = monkeyName;
OUT.siteIndexGlobal = sites;
OUT.siteSelection = reference.primaryInclusion;
OUT.siteSelectionCaveat = ['The 111-site population is fixed from the ' ...
    'independent visual-response criterion; no time-resolved or orientation ' ...
    'effect enters selection.'];
if ~isempty(char(opt.ReferenceFile))
    OUT.siteSelectionCaveat = ['Fixed saved reference sites; no additional ' ...
        'time-resolved or orientation-effect selection is applied.'];
    if isfield(reference, 'selectionCaveat')
        OUT.siteSelectionCaveat = reference.selectionCaveat;
    end
    if isfield(reference, 'candidateSiteIndexGlobal')
        OUT.candidateSiteIndexGlobal = reference.candidateSiteIndexGlobal;
        OUT.excludedCandidateSiteIndexGlobal = reference.excludedCandidateSiteIndexGlobal;
    end
end
OUT.timeWindowsMs = timeWindows;
OUT.timeCentersMs = timeCenters;
OUT.numFolds = opt.NumFolds;
OUT.numRepeats = opt.NumRepeats;
OUT.foldByQuartet = foldByQuartet;
OUT.foldByCondition = foldByCondition;
OUT.foldQC = foldQC;
OUT.foldQC.usedForEvaluation = ~inSample;
OUT.modelDefinition = ['response(t) ~ 1 + cos(2 thetaTarget) + ' ...
    'sin(2 thetaTarget) + cos(2 thetaDistractor) + ' ...
    'sin(2 thetaDistractor)'];
OUT.uniqueContributionDefinition = ['Held-out reduced-minus-full weighted ' ...
    'SSE divided by held-out null SSE, accumulated over fixed repeated folds.'];
if inSample
    OUT.uniqueContributionDefinition = ['In-sample reduced-minus-full weighted ' ...
        'SSE divided by in-sample null SSE; each model fit and evaluated ' ...
        'on all conditions. No held-out data.'];
end
OUT.fullR2 = fullR2;
OUT.targetUniqueR2 = targetUnique;
OUT.distractorUniqueR2 = distractorUnique;
OUT.targetMinusDistractorUniqueR2 = delta;
OUT.summary = summaryTime;
OUT.clusterInference = cluster;
OUT.peak = peak;
OUT.originalBroadWindowReference = broad;
OUT.broadWindowCaveat = ['Averaging native-bin unique contributions does ' ...
    'not reproduce a model fit to the pooled 300-500 ms response.'];
OUT.responseNormalization = ['Each native-bin mean minus the pooled ' ...
    '-200 to 0 ms spontaneous mean, divided by pooled spontaneous SD ' ...
    'from the corresponding SNR_capsules summary.'];
OUT.colorBalancing = ['Equal average of the two color variants for each ' ...
    'target/distractor assignment.'];
OUT.weighting = ['Inverse native-bin sampling variance of each color-balanced ' ...
    'mean, with the same within-site variance floor as the broad-window model.'];
OUT.geometryQC = geometryQC;
OUT.designQC = designQC;
OUT.responseQC = responseQC;
OUT.weightedConditionNumberMedian = median(weightedCondition(:));
OUT.weightedConditionNumberRange = [min(weightedCondition(:)), ...
    max(weightedCondition(:))];
OUT.options = opt;
OUT.sourceFiles = {referenceFile, geometryFile, summaryFile, responseFile};

stem = ['IT_target_axis_time_resolved_CV_10ms_' opt.Monkey];
if inSample
    stem = ['IT_target_axis_time_resolved_FullData_10ms_' opt.Monkey];
end
outputDir = cfg.resultsDir;
if ~isempty(char(opt.OutputDir))
    outputDir = char(opt.OutputDir);
end
if ~isempty(char(opt.OutputTag))
    stem = [stem '_' char(opt.OutputTag)];
end
OUT.resultFile = fullfile(outputDir, [stem '.mat']);
OUT.figurePng = fullfile(outputDir, [stem '.png']);
OUT.figurePdf = fullfile(outputDir, [stem '.pdf']);
if opt.SaveOutputs && ~isempty(char(opt.OutputTag))
    assert(~isfile(OUT.resultFile) && ~isfile(OUT.figurePng) && ...
        ~isfile(OUT.figurePdf), 'Refusing to overwrite tagged time-course outputs.');
end
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = makeFigure(OUT, visibility);
if opt.SaveOutputs
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    save(OUT.resultFile, 'OUT', '-v7.3');
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 11.8 8.6], ...
        'PaperSize', [11.8 8.6]);
    print(fig, OUT.figurePng, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.figurePng, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
end

function [C, QC] = buildConditions(ALLCOORDS, RTAB384)
nQuartets = size(RTAB384, 1) / 4;
assert(nQuartets == floor(nQuartets) && mod(nQuartets, 2) == 0, ...
    'Stimulus table must contain complete eight-stimulus blocks.');
C.quartet = repelem((1:nQuartets)', 2);
C.assignment = repmat((1:2)', nQuartets, 1);
C.pairStimuli = zeros(2 * nQuartets, 2);
C.targetAxisDeg = nan(2 * nQuartets, 1);
C.distractorAxisDeg = nan(2 * nQuartets, 1);
maxColorVariantError = 0;
maxSwapError = 0;
for quartet = 1:nQuartets
    members = quartetMembers(quartet);
    pairs = {members([1 3]), members([2 4])};
    for assignment = 1:2
        row = 2 * quartet - 2 + assignment;
        stimuli = pairs{assignment};
        C.pairStimuli(row, :) = stimuli;
        first = ALLCOORDS.(sprintf('stim_%d', stimuli(1)));
        second = ALLCOORDS.(sprintf('stim_%d', stimuli(2)));
        C.targetAxisDeg(row) = endpointAngle(first.s, first.t_fig);
        C.distractorAxisDeg(row) = endpointAngle(first.s, first.t_back);
        maxColorVariantError = max([maxColorVariantError, ...
            norm(double(first.s(:) - second.s(:))), ...
            norm(double(first.t_fig(:) - second.t_fig(:))), ...
            norm(double(first.t_back(:) - second.t_back(:)))]);
    end
    rowA = 2 * quartet - 1;
    rowB = 2 * quartet;
    stimulusA = C.pairStimuli(rowA, 1);
    stimulusB = C.pairStimuli(rowB, 1);
    coordA = ALLCOORDS.(sprintf('stim_%d', stimulusA));
    coordB = ALLCOORDS.(sprintf('stim_%d', stimulusB));
    maxSwapError = max([maxSwapError, ...
        norm(double(coordA.t_fig(:) - coordB.t_back(:))), ...
        norm(double(coordA.t_back(:) - coordB.t_fig(:)))]);
end
assert(maxColorVariantError < 1e-10 && maxSwapError < 1e-10, ...
    'Quartet endpoint swaps or color variants are not exact.');
QC.maxColorVariantGeometryError = maxColorVariantError;
QC.maxSwapError = maxSwapError;
QC.nQuartets = nQuartets;
QC.nConditions = 2 * nQuartets;
end

function angle = endpointAngle(startPoint, endPoint)
delta = double(endPoint(:) - startPoint(:));
angle = mod(atan2d(delta(2), delta(1)), 360);
end

function X = axialDesign(targetAxisDeg, distractorAxisDeg)
X = [ones(numel(targetAxisDeg), 1), ...
    cosd(2 * targetAxisDeg(:)), sind(2 * targetAxisDeg(:)), ...
    cosd(2 * distractorAxisDeg(:)), sind(2 * distractorAxisDeg(:))];
end

function QC = designDiagnostics(X)
QC.rank = rank(X);
QC.conditionNumber = cond(X);
QC.targetDistractorCorrelation = corr(X(:, 2:3), X(:, 4:5));
QC.maxAbsTargetDistractorCorrelation = ...
    max(abs(QC.targetDistractorCorrelation(:)));
assert(QC.rank == 5, 'Axial design must have full rank.');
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
    'All fixed sites require valid spontaneous normalization.');
end

function [Y, V, QC] = buildTimeResponses(R, sites, baseline, noiseSD, ...
        condition, opt)
nSites = numel(sites);
nStimuli = size(R.meanAct, 2);
nBins = size(R.meanAct, 3);
nTrials = trialMatrix(R.nTrials, sites, nStimuli);
nConditions = size(condition.pairStimuli, 1);
Y = nan(nSites, nConditions, nBins);
V = nan(nSites, nConditions, nBins);
imputedByBin = zeros(nBins, 1);
for bin = 1:nBins
    mu = reshape(double(R.meanAct(sites, :, bin)), nSites, nStimuli);
    meanSq = reshape(double(R.meanSqAct(sites, :, bin)), nSites, nStimuli);
    sampleVariance = nan(size(mu));
    enough = nTrials > 1 & isfinite(mu) & isfinite(meanSq);
    sampleVariance(enough) = max(0, meanSq(enough) - mu(enough).^2) .* ...
        nTrials(enough) ./ (nTrials(enough) - 1);
    for site = 1:nSites
        estimated = sampleVariance(site, isfinite(sampleVariance(site, :)) & ...
            sampleVariance(site, :) >= 0);
        needsEstimate = nTrials(site, :) == 1 & isfinite(mu(site, :)) & ...
            isfinite(meanSq(site, :));
        sampleVariance(site, needsEstimate) = median(estimated);
        imputedByBin(bin) = imputedByBin(bin) + nnz(needsEstimate);
    end
    normalizedMean = (mu - baseline) ./ noiseSD;
    varianceOfMean = sampleVariance ./ nTrials ./ (noiseSD.^2);
    first = condition.pairStimuli(:, 1);
    second = condition.pairStimuli(:, 2);
    Y(:, :, bin) = 0.5 * (normalizedMean(:, first) + normalizedMean(:, second));
    V(:, :, bin) = 0.25 * (varianceOfMean(:, first) + ...
        varianceOfMean(:, second));
end
assert(all(isfinite(Y(:))) && all(isfinite(V(:))) && all(V(:) >= 0), ...
    'Time-resolved color-balanced responses must be complete.');
QC.nSites = nSites;
QC.nConditions = size(Y, 2);
QC.nBins = nBins;
QC.imputedSingleTrialVariancesByBin = imputedByBin;
QC.totalImputedSingleTrialVariances = sum(imputedByBin);
QC.varianceFloorFraction = opt.VarianceFloorFraction;
end

function nTrials = trialMatrix(rawTrials, sites, nStimuli)
if isvector(rawTrials)
    nTrials = repmat(double(rawTrials(:))', numel(sites), 1);
else
    nTrials = double(rawTrials(sites, :));
end
assert(size(nTrials, 2) == nStimuli, 'Trial-count dimensions differ.');
end

function [foldByQuartet, foldByCondition, QC] = makeFixedFolds(quartet, opt)
nQuartets = max(quartet);
assert(isequal(unique(quartet(:)), (1:nQuartets)') && ...
    nQuartets >= opt.NumFolds, 'Quartets must be contiguous and sufficient for CV.');
rng(opt.RandomSeed, 'twister');
foldByQuartet = zeros(nQuartets, opt.NumRepeats);
for repeat = 1:opt.NumRepeats
    shuffled = randperm(nQuartets);
    foldByQuartet(shuffled, repeat) = ...
        mod(0:nQuartets-1, opt.NumFolds) + 1;
end
foldByCondition = foldByQuartet(quartet, :);
sameWithinQuartet = true;
for q = 1:nQuartets
    sameWithinQuartet = sameWithinQuartet && ...
        all(foldByCondition(2*q-1, :) == foldByCondition(2*q, :));
end
counts = zeros(opt.NumFolds, opt.NumRepeats);
for repeat = 1:opt.NumRepeats
    for fold = 1:opt.NumFolds
        counts(fold, repeat) = nnz(foldByQuartet(:, repeat) == fold);
    end
end
assert(sameWithinQuartet && all(counts(:) >= floor(nQuartets / opt.NumFolds)), ...
    'Fixed quartet folds are not grouped or balanced.');
QC.sameFoldForBothSwaps = sameWithinQuartet;
QC.quartetsPerFold = counts;
QC.identicalAcrossSitesAndTimeBins = true;
end

function [fullR2, targetUnique, distractorUnique, weightedCondition] = ...
        crossValidateTimeSeries(Y, V, X, folds, opt)
nSites = size(Y, 1);
nBins = size(Y, 3);
fullR2 = nan(nSites, nBins);
targetUnique = nan(nSites, nBins);
distractorUnique = nan(nSites, nBins);
weightedCondition = nan(nSites, nBins);
timer = tic;
for bin = 1:nBins
    for site = 1:nSites
        y = Y(site, :, bin)';
        variance = V(site, :, bin)';
        positive = variance(variance > 0 & isfinite(variance));
        floorValue = max(median(positive) * opt.VarianceFloorFraction, 1e-6);
        weight = 1 ./ max(variance, floorValue);
        weightedCondition(site, bin) = cond(X .* sqrt(weight));
        if strcmpi(opt.EvaluationMode, 'inSample')
            [fullR2(site, bin), targetUnique(site, bin), ...
                distractorUnique(site, bin)] = inSampleOneBin(X, y, weight);
        else
            [fullR2(site, bin), targetUnique(site, bin), ...
                distractorUnique(site, bin)] = cvOneBin(X, y, weight, folds, opt);
        end
    end
    if bin == 1 || mod(bin, 5) == 0 || bin == nBins
        elapsed = toc(timer);
        eta = elapsed / bin * (nBins - bin);
        fprintf('  %s bin %d/%d complete (elapsed %.1f min, ETA %.1f min).\n', ...
            char(opt.EvaluationMode), bin, nBins, elapsed / 60, eta / 60);
    end
end
end

function [fullR2, targetUnique, distractorUnique] = inSampleOneBin(X, y, weight)
betaFull = weightedCoefficient(X, y, weight);
betaNoTarget = weightedCoefficient(X(:, [1 4 5]), y, weight);
betaNoDistractor = weightedCoefficient(X(:, [1 2 3]), y, weight);
betaNull = weightedCoefficient(X(:, 1), y, weight);
prediction = X * betaFull;
predictionNoTarget = X(:, [1 4 5]) * betaNoTarget;
predictionNoDistractor = X(:, [1 2 3]) * betaNoDistractor;
sseFull = weightedSSE(y, prediction, weight);
sseNoTarget = weightedSSE(y, predictionNoTarget, weight);
sseNoDistractor = weightedSSE(y, predictionNoDistractor, weight);
sseNull = weightedSSE(y, X(:, 1) * betaNull, weight);
assert(isfinite(sseNull) && sseNull > 0, 'In-sample null SSE must be positive.');
% Nested weighted LS: SSE improvement equals squared distance of predictions.
improvement = [sseNoTarget - sseFull, sseNoDistractor - sseFull];
projectionGain = [weightedSSE(prediction, predictionNoTarget, weight), ...
    weightedSSE(prediction, predictionNoDistractor, weight)];
assert(max(abs(improvement - projectionGain)) / sseNull < 1e-10, ...
    'Nested-regression SSE/projection identity failed.');
fullR2 = 1 - sseFull / sseNull;
targetUnique = improvement(1) / sseNull;
distractorUnique = improvement(2) / sseNull;
assert(min([fullR2, targetUnique, distractorUnique]) > -1e-10, ...
    'In-sample nested-model contributions must be nonnegative.');
end

function [fullR2, targetUnique, distractorUnique] = ...
        cvOneBin(X, y, weight, folds, opt)
sseFull = 0;
sseNoTarget = 0;
sseNoDistractor = 0;
sseNull = 0;
for repeat = 1:opt.NumRepeats
    for fold = 1:opt.NumFolds
        test = folds(:, repeat) == fold;
        train = ~test;
        betaFull = weightedCoefficient(X(train, :), y(train), weight(train));
        betaNoTarget = weightedCoefficient(X(train, [1 4 5]), ...
            y(train), weight(train));
        betaNoDistractor = weightedCoefficient(X(train, [1 2 3]), ...
            y(train), weight(train));
        betaNull = weightedCoefficient(X(train, 1), y(train), weight(train));
        sseFull = sseFull + weightedSSE( ...
            y(test), X(test, :) * betaFull, weight(test));
        sseNoTarget = sseNoTarget + weightedSSE( ...
            y(test), X(test, [1 4 5]) * betaNoTarget, weight(test));
        sseNoDistractor = sseNoDistractor + weightedSSE( ...
            y(test), X(test, [1 2 3]) * betaNoDistractor, weight(test));
        sseNull = sseNull + weightedSSE( ...
            y(test), X(test, 1) * betaNull, weight(test));
    end
end
fullR2 = 1 - sseFull / sseNull;
targetUnique = (sseNoTarget - sseFull) / sseNull;
distractorUnique = (sseNoDistractor - sseFull) / sseNull;
end

function beta = weightedCoefficient(X, y, weight)
sqrtWeight = sqrt(weight(:));
beta = (X .* sqrtWeight) \ (y(:) .* sqrtWeight);
end

function value = weightedSSE(observed, predicted, weight)
value = sum(weight(:) .* (observed(:) - predicted(:)).^2);
end

function S = summarizeAcrossSites(target, distractor, delta, opt)
S.targetMedian = median(target, 1);
S.distractorMedian = median(distractor, 1);
S.deltaMedian = median(delta, 1);
S.fractionDeltaPositive = mean(delta > 0, 1);
S.targetBootstrap95CI = bootstrapMedianCI( ...
    target, opt.BootstrapSamples, opt.RandomSeed + 10000);
S.distractorBootstrap95CI = bootstrapMedianCI( ...
    distractor, opt.BootstrapSamples, opt.RandomSeed + 10000);
S.deltaBootstrap95CI = bootstrapMedianCI( ...
    delta, opt.BootstrapSamples, opt.RandomSeed + 10000);
S.bootstrapSamples = opt.BootstrapSamples;
S.bootstrapUnit = ['Sites resampled with one shared index vector across ' ...
    'all 70 time bins per bootstrap sample.'];
end

function interval = bootstrapMedianCI(data, nSamples, seed)
rng(seed, 'twister');
nSites = size(data, 1);
nBins = size(data, 2);
bootstrap = nan(nSamples, nBins);
for sample = 1:nSamples
    rows = randi(nSites, nSites, 1);
    bootstrap(sample, :) = median(data(rows, :), 1);
end
interval = prctile(bootstrap, [2.5 97.5], 1);
end

function C = positiveClusterSignFlip(delta, timeWindows, opt)
nSites = size(delta, 1);
observedT = oneSampleT(delta);
threshold = tinv(1 - opt.ClusterFormingAlpha, nSites - 1);
[starts, ends, masses] = findPositiveClusters(observedT, threshold);

rng(opt.RandomSeed + 20000, 'twister');
maxMassNull = zeros(opt.ClusterPermutations, 1);
for permutation = 1:opt.ClusterPermutations
    signs = 2 * (rand(nSites, 1) >= 0.5) - 1;
    permutedT = oneSampleT(delta .* signs);
    [~, ~, permutedMasses] = findPositiveClusters(permutedT, threshold);
    if ~isempty(permutedMasses)
        maxMassNull(permutation) = max(permutedMasses);
    end
end

template = struct('startBin', [], 'endBin', [], 'startMs', [], ...
    'endMs', [], 'mass', [], 'correctedP', [], 'significant', []);
observed = repmat(template, numel(starts), 1);
for index = 1:numel(starts)
    observed(index).startBin = starts(index);
    observed(index).endBin = ends(index);
    observed(index).startMs = timeWindows(starts(index), 1);
    observed(index).endMs = timeWindows(ends(index), 2);
    observed(index).mass = masses(index);
    observed(index).correctedP = ...
        (1 + nnz(maxMassNull >= masses(index))) / ...
        (opt.ClusterPermutations + 1);
    observed(index).significant = ...
        observed(index).correctedP < opt.ClusterAlpha;
end

C = struct();
C.test = ['One-sided one-sample t cluster-mass sign-flip test; each ' ...
    'site receives one sign across its complete 70-bin trajectory.'];
C.clusterFormingAlpha = opt.ClusterFormingAlpha;
C.clusterFormingThresholdT = threshold;
C.familywiseAlpha = opt.ClusterAlpha;
C.permutations = opt.ClusterPermutations;
C.observedT = observedT;
C.observed = observed;
C.maxPositiveClusterMassNull = maxMassNull;
C.hasSignificantPrestimulusCluster = any(arrayfun(@(x) ...
    x.significant && x.endMs <= 0, observed));
C.hasSignificantClusterOverlappingPrestimulus = any(arrayfun(@(x) ...
    x.significant && x.startMs < 0, observed));
end

function statistic = oneSampleT(data)
n = size(data, 1);
standardError = std(data, 0, 1) / sqrt(n);
statistic = mean(data, 1) ./ standardError;
statistic(~isfinite(statistic)) = 0;
end

function [starts, ends, masses] = findPositiveClusters(statistic, threshold)
mask = statistic > threshold;
transitions = diff([false mask false]);
starts = find(transitions == 1);
ends = find(transitions == -1) - 1;
masses = zeros(size(starts));
for index = 1:numel(starts)
    masses(index) = sum(statistic(starts(index):ends(index)));
end
end

function label = significanceLabel(significant)
if significant
    label = ' *';
else
    label = '';
end
end

function fig = makeFigure(OUT, visibility)
targetColor = [0.82 0.20 0.14];
distractorColor = [0.14 0.39 0.69];
deltaColor = [0.08 0.50 0.30];
time = OUT.timeCentersMs;
fig = figure('Color', 'w', 'Position', [70 40 1300 940], ...
    'Visible', visibility, 'Name', 'IT target-axis time course', ...
    'NumberTitle', 'off');
tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

top = nexttile;
hold(top, 'on');
fillBand(top, time, OUT.summary.targetBootstrap95CI, targetColor, 0.18);
fillBand(top, time, OUT.summary.distractorBootstrap95CI, ...
    distractorColor, 0.16);
hTarget = plot(top, time, OUT.summary.targetMedian, '-', ...
    'Color', targetColor, 'LineWidth', 2.4);
hDistractor = plot(top, time, OUT.summary.distractorMedian, '-', ...
    'Color', distractorColor, 'LineWidth', 2.4);
xline(top, 0, '-', 'Color', [0.20 0.21 0.22], 'LineWidth', 1.4);
yline(top, 0, ':', 'Color', [0.35 0.36 0.37]);
drawLateWindow(top);
xlim(top, [-200 500]);
if strcmpi(OUT.evaluationMode, 'inSample')
    ylabel(top, 'In-sample unique contribution');
else
    ylabel(top, 'Cross-validated unique contribution');
end
title(top, 'Unique 180-degree capsule-orientation contribution over time', ...
    'FontWeight', 'bold');
legend(top, [hTarget hDistractor], {'Target axis', 'Distractor axis'}, ...
    'Location', 'northwest', 'Box', 'off');
annotation = sprintf(['Grey: 300-500 ms broad window | ' ...
    'separate pooled-window delta %.3f (not a bin average)'], ...
    OUT.originalBroadWindowReference.differenceMedian);
if strcmpi(OUT.evaluationMode, 'inSample')
    annotation = 'Grey: 300-500 ms | fit and evaluated on the same quartets';
end
text(top, 0.99, 0.96, annotation, ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', 'FontSize', 9.5, ...
    'Color', [0.28 0.29 0.30]);
formatAxes(top);

bottom = nexttile;
hold(bottom, 'on');
fillBand(bottom, time, OUT.summary.deltaBootstrap95CI, deltaColor, 0.18);
hDelta = plot(bottom, time, OUT.summary.deltaMedian, '-', ...
    'Color', deltaColor, 'LineWidth', 2.6);
xline(bottom, 0, '-', 'Color', [0.20 0.21 0.22], 'LineWidth', 1.4);
yline(bottom, 0, ':', 'Color', [0.30 0.31 0.32], 'LineWidth', 1.2);
drawLateWindow(bottom);
xlim(bottom, [-200 500]);
xlabel(bottom, 'Time from stimulus onset (ms)');
ylabel(bottom, 'Target - distractor unique contribution');
title(bottom, sprintf(['Target advantage | one-sided cluster sign-flip, ' ...
    '%d permutations'], OUT.clusterInference.permutations), ...
    'FontWeight', 'bold');
formatAxes(bottom);

yl = ylim(bottom);
range = diff(yl);
barY = yl(2) - 0.06 * range;
significantClusters = OUT.clusterInference.observed( ...
    [OUT.clusterInference.observed.significant]);
for index = 1:numel(significantClusters)
    C = significantClusters(index);
    plot(bottom, [C.startMs C.endMs], [barY barY], '-', ...
        'Color', [0.55 0.08 0.10], 'LineWidth', 5);
    text(bottom, mean([C.startMs C.endMs]), barY - 0.025 * range, ...
        sprintf('cluster p=%.3g', C.correctedP), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', 9.5, 'Color', [0.45 0.05 0.08]);
end
legend(bottom, hDelta, {'Median target advantage'}, ...
    'Location', 'northwest', 'Box', 'off');

monkeyLabel = '';
if strcmp(OUT.monkey, 'Figaro')
    monkeyLabel = 'Figaro | ';
end
evaluationLabel = sprintf('%dx%d-fold quartet CV', OUT.numRepeats, OUT.numFolds);
if strcmpi(OUT.evaluationMode, 'inSample')
    evaluationLabel = 'full-data fit; in-sample evaluation';
end
sgtitle([monkeyLabel sprintf(['IT 180-degree target-axis dynamics | N=%d fixed sites | ' ...
    '10-ms bins | %s'], numel(OUT.siteIndexGlobal), evaluationLabel)], 'FontWeight', 'bold');
end

function drawLateWindow(ax)
yl = ylim(ax);
handle = patch(ax, [300 500 500 300], [yl(1) yl(1) yl(2) yl(2)], ...
    [0.88 0.89 0.90], 'FaceAlpha', 0.22, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
uistack(handle, 'bottom');
ylim(ax, yl);
end

function fillBand(ax, time, interval, color, alpha)
fill(ax, [time fliplr(time)], [interval(1, :) fliplr(interval(2, :))], ...
    color, 'FaceAlpha', alpha, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
ax.FontSize = 11.5;
ax.LineWidth = 1.1;
ax.GridAlpha = 0.13;
ax.Layer = 'top';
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
