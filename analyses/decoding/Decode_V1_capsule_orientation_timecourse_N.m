function OUT = Decode_V1_capsule_orientation_timecourse_N(varargin)
%DECODE_V1_CAPSULE_ORIENTATION_TIMECOURSE_N Decode capsule axes over time.
% Uses a fixed visually responsive V1 or V4 population and complete
% stimulus quartets from the original 300-500 ms population decoder.

p = inputParser;
p.addParameter('Area', 'V1', ...
    @(x) any(strcmpi(string(x), ["V1" "V4"])));
p.addParameter('TimeRangeMs', [-200 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && x(1) < x(2));
p.addParameter('WindowWidthMs', 50, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('StepMs', 10, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('TrialBaselineWindowMs', [-200 0], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && x(1) < x(2));
p.addParameter('SiteSelection', 'responsive', ...
    @(x) any(strcmpi(string(x), ["responsive" "attentionSignificant"])));
p.addParameter('AttentionAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('NumOuterFolds', 6, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumInnerFolds', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('LambdaFactors', logspace(-4, 4, 17), ...
    @(x) isnumeric(x) && isvector(x) && all(isfinite(x)) && all(x > 0));
p.addParameter('SignFlipSamples', 20000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('ClusterPermutations', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1000 && x == floor(x));
p.addParameter('ClusterFormingAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 0.5);
p.addParameter('ClusterAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 0.5);
p.addParameter('RandomSeed', 210926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ChunkTrials', 100, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
opt.LambdaFactors = unique(double(opt.LambdaFactors(:)'));

cfg = config();
area = upper(string(opt.Area));
referenceFile = fullfile(cfg.resultsDir, ...
    'V1_capsule_orientation_decoder_300to500ms_N.mat');
if area == "V1"
    attentionFile = fullfile(cfg.resultsDir, ...
        'OUT_attention_modulation_3bin_timeIdx3.mat');
    populationFile = referenceFile;
else
    attentionFile = fullfile(cfg.resultsDir, ...
        'OUT_attention_modulation_V4_N_3bin_timeIdx3.mat');
    populationFile = fullfile(cfg.resultsDir, ...
        'Attention_decoder_V4_fullFisher_minSites20_quartetCentered_N.mat');
end
dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
responseFile = fullfile(dataDir, 'ObjAtt_lines_normMUA.mat');
trialFile = fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat');
assert(isfile(referenceFile), 'Missing %s.', referenceFile);
assert(isfile(attentionFile), 'Missing %s.', attentionFile);
assert(isfile(populationFile), 'Missing %s.', populationFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);
assert(isfile(trialFile), 'Missing %s.', trialFile);

loaded = load(referenceFile, 'OUT');
reference = loaded.OUT;
if area == "V1"
    responsiveSitesGlobal = double(reference.siteIndexLocal(:));
    responsiveSitesLocal = responsiveSitesGlobal;
    sourceRowRange = 1:512;
    siteInclusion = reference.siteInclusion;
else
    populationData = load(populationFile, 'OUT');
    population = populationData.OUT;
    responsive = logical(population.visualSiteMask(:));
    responsiveSitesGlobal = double(population.globalSites(responsive));
    responsiveSitesLocal = responsiveSitesGlobal - 512;
    sourceRowRange = 513:768;
    siteInclusion = sprintf(['Maximum historical V4 color-by-window SNR ' ...
        '> %.2f; no orientation-effect selection.'], population.snrThreshold);
end
attentionP = nan(size(responsiveSitesLocal));
attentionDprime = nan(size(responsiveSitesLocal));
siteSelection = lower(string(opt.SiteSelection));
if siteSelection == "attentionsignificant"
    attentionData = load(attentionFile, 'OUT');
    attentionP = double(attentionData.OUT.pValueTD(responsiveSitesLocal));
    attentionDprime = double(attentionData.OUT.dprime(responsiveSitesLocal));
    selectedSite = isfinite(attentionP) & attentionP < opt.AttentionAlpha & ...
        isfinite(attentionDprime) & attentionDprime > 0;
    siteSelectionLabel = sprintf('attention-significant (p<%.2f, T>D)', ...
        opt.AttentionAlpha);
else
    selectedSite = true(size(responsiveSitesLocal));
    siteSelectionLabel = 'visually responsive';
end
sitesGlobal = responsiveSitesGlobal(selectedSite);
sitesLocal = responsiveSitesLocal(selectedSite);
trialIndex = double(reference.trialIndex(:));
stimulus = double(reference.stimulus(:));
quartet = double(reference.quartet(:));
targetAngle = double(reference.targetAngleDeg(:));
distractorAngle = double(reference.distractorAngleDeg(:));
if area == "V1"
    assert(numel(responsiveSitesLocal) == 190, ...
        'Expected the established 190 visually responsive V1 sites.');
else
    assert(numel(responsiveSitesLocal) == 137, ...
        'Expected the established 137 visually responsive V4 sites.');
end
assert(~isempty(sitesLocal), 'The requested site selection is empty.');
assert(numel(unique(quartet)) == 96, ...
    'Expected all 96 complete stimulus quartets.');
assert(numel(trialIndex) == numel(quartet) && ...
    numel(stimulus) == numel(quartet), 'Reference trial fields disagree.');

trialData = load(trialFile, 'tb');
tb = double(trialData.tb(:)');
[timeWindows, timeCenters, timeSample] = makeTimeWindows(tb, opt);
baselineSample = find(tb >= opt.TrialBaselineWindowMs(1) & ...
    tb < opt.TrialBaselineWindowMs(2));
assert(~isempty(baselineSample), 'Trial baseline window contains no samples.');
response = readTimeResponses(responseFile, sourceRowRange, sitesLocal, ...
    trialIndex, char(area), ...
    timeSample, baselineSample, opt.ChunkTrials);

targetY = axialVector(targetAngle);
distractorY = axialVector(distractorAngle);
combinedOutcome = [targetY distractorY];
nTrials = numel(trialIndex);
nBins = size(timeWindows, 1);
prediction = nan(nTrials, 2, 2, nBins, opt.NumRepeats);
selectedLambdaFactor = nan(2, nBins, opt.NumRepeats, opt.NumOuterFolds);
foldIndex = zeros(nTrials, opt.NumRepeats);

fprintf(['\n%s time-resolved capsule-axis decoder: %d trials, %d quartets, ' ...
    '%d selected sites, %d windows.\n'], char(area), nTrials, ...
    numel(unique(quartet)), numel(sitesLocal), nBins);
timer = tic;
for repeatIndex = 1:opt.NumRepeats
    foldIndex(:, repeatIndex) = groupBalancedFolds(quartet, ...
        opt.NumOuterFolds, opt.RandomSeed + repeatIndex);
    for outerFold = 1:opt.NumOuterFolds
        test = foldIndex(:, repeatIndex) == outerFold;
        train = ~test;
        innerFold = groupBalancedFolds(quartet(train), opt.NumInnerFolds, ...
            opt.RandomSeed + 10000 * repeatIndex + outerFold);
        for binIndex = 1:nBins
            X = standardizeFromTraining(response(:, :, binIndex), train);
            lambda = scaledLambdaGrid(X(train, :), opt.LambdaFactors);
            trainingOutcome = combinedOutcome(train, :);
            meanSquaredError = nan(opt.NumInnerFolds, numel(lambda), 2);
            for innerIndex = 1:opt.NumInnerFolds
                innerTest = innerFold == innerIndex;
                innerTrain = ~innerTest;
                pathPrediction = ridgePathPrediction(X(train, :), ...
                    trainingOutcome, innerTrain, innerTest, lambda);
                for decodedIndex = 1:2
                    columns = (2 * decodedIndex - 1):(2 * decodedIndex);
                    observed = trainingOutcome(innerTest, columns);
                    observed = reshape(observed, size(observed, 1), 2, 1);
                    observed = repmat(observed, 1, 1, numel(lambda));
                    error = pathPrediction(innerTest, columns, :) - observed;
                    meanSquaredError(innerIndex, :, decodedIndex) = ...
                        reshape(mean(sum(error.^2, 2), 1, 'omitnan'), 1, []);
                end
            end
            for decodedIndex = 1:2
                columns = (2 * decodedIndex - 1):(2 * decodedIndex);
                lambdaIndex = selectLambdaOneSE( ...
                    meanSquaredError(:, :, decodedIndex));
                prediction(test, :, decodedIndex, binIndex, repeatIndex) = ...
                    ridgePrediction(X(train, :), ...
                    combinedOutcome(train, columns), X(test, :), ...
                    lambda(lambdaIndex));
                selectedLambdaFactor(decodedIndex, binIndex, ...
                    repeatIndex, outerFold) = opt.LambdaFactors(lambdaIndex);
            end
        end
        elapsed = toc(timer);
        completed = (repeatIndex - 1) * opt.NumOuterFolds + outerFold;
        total = opt.NumRepeats * opt.NumOuterFolds;
        eta = elapsed * (total / completed - 1);
        fprintf('  repeat %d/%d, fold %d/%d complete; ETA %.1f min.\n', ...
            repeatIndex, opt.NumRepeats, outerFold, opt.NumOuterFolds, ...
            eta / 60);
    end
end
assert(all(isfinite(prediction(:))), ...
    'Cross-validated predictions contain non-finite values.');

meanPrediction = mean(prediction, 5);
[quartetScore, quartetAngularError] = summarizePredictions( ...
    meanPrediction, targetAngle, distractorAngle, quartet);
targetScore = squeeze(quartetScore(:, :, 1));
distractorScore = squeeze(quartetScore(:, :, 2));
deltaScore = targetScore - distractorScore;
[summary, baselineReferenced] = summarizeTimeCourse(targetScore, ...
    distractorScore, deltaScore, timeWindows, timeCenters, opt);
cluster = signedClusterSignFlip( ...
    baselineReferenced.targetMinusDistractor, timeWindows, opt);

referenceSummary = table();
referenceComparison = table();
if area == "V1" && siteSelection == "responsive"
    referenceSummary = reference.summary(reference.summary.Model == ...
        "allActivity", :);
    referenceComparison = reference.targetDistractorComparison( ...
        reference.targetDistractorComparison.Model == "allActivity", :);
    fprintf(['  Broad-window reference: target %.3f, distractor %.3f, ' ...
        'target-distractor %.3f (p=%.4g).\n'], ...
        referenceSummary.AxialScore( ...
        referenceSummary.DecodedObject == "target"), ...
        referenceSummary.AxialScore( ...
        referenceSummary.DecodedObject == "distractor"), ...
        referenceComparison.TargetMinusDistractorScore, ...
        referenceComparison.SignFlipP);
end
printClusters(cluster);

OUT = struct();
OUT.description = ['Time-resolved nested quartet-held-out ridge decoding ' ...
    'of target and distractor capsule axial orientation from the selected ' ...
    char(area) ' population.'];
OUT.monkey = 'Mr Nilson';
OUT.area = char(area);
OUT.siteIndexLocal = sitesLocal;
OUT.siteIndexGlobal = sitesGlobal;
OUT.responsiveSiteIndexLocal = responsiveSitesLocal;
OUT.responsiveSiteIndexGlobal = responsiveSitesGlobal;
OUT.siteSelection = char(siteSelection);
OUT.siteSelectionLabel = siteSelectionLabel;
OUT.siteInclusion = siteInclusion;
OUT.attentionAlpha = opt.AttentionAlpha;
OUT.attentionPValueResponsiveSites = attentionP;
OUT.attentionDprimeResponsiveSites = attentionDprime;
OUT.selectedResponsiveSiteMask = selectedSite;
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.targetAngleDeg = targetAngle;
OUT.distractorAngleDeg = distractorAngle;
OUT.timeWindowsMs = timeWindows;
OUT.timeCentersMs = timeCenters;
OUT.timeSamples = timeSample;
OUT.trialBaselineWindowMs = opt.TrialBaselineWindowMs;
OUT.responsePreprocessing = ['For every trial and site, subtract the mean ' ...
    'response in the requested prestimulus baseline before forming each ' ...
    'temporal decoding window.'];
OUT.orientationRepresentation = '[cos(2 theta), sin(2 theta)]';
OUT.crossValidation = sprintf(['%dx%d outer folds with %d inner folds; ' ...
    'complete quartets held out at every level; lambda uses the one-SE rule.'], ...
    opt.NumRepeats, opt.NumOuterFolds, opt.NumInnerFolds);
OUT.predictionByRepeat = prediction;
OUT.meanPrediction = meanPrediction;
OUT.foldIndex = foldIndex;
OUT.selectedLambdaFactor = selectedLambdaFactor;
OUT.quartetScore = quartetScore;
OUT.quartetAngularErrorDeg = quartetAngularError;
OUT.prestimulusScoreByQuartet.target = baselineReferenced.targetBaseline;
OUT.prestimulusScoreByQuartet.distractor = ...
    baselineReferenced.distractorBaseline;
OUT.baselineReferencedQuartetScore = baselineReferenced;
OUT.summary = summary;
OUT.clusterInference = cluster;
OUT.comparisonDefinition = ['Target-minus-distractor score after subtracting ' ...
    'each quartet''s mean target-minus-distractor score across windows ending ' ...
    'at or before stimulus onset.'];
OUT.originalBroadWindowSummary = referenceSummary;
OUT.originalBroadWindowComparison = referenceComparison;
OUT.broadWindowCaveat = ['A 50-ms time-bin score is not expected to equal ' ...
    'a decoder fit to the pooled 300-500 ms response.'];
OUT.options = opt;
OUT.sourceFiles = {referenceFile, populationFile, attentionFile, ...
    responseFile, trialFile};

if siteSelection == "attentionsignificant"
    stem = [char(area) '_capsule_orientation_decoder_timecourse_50ms_' ...
        'attentionSignificant_baselineCorrected_N'];
else
    stem = [char(area) '_capsule_orientation_decoder_timecourse_50ms_' ...
        'baselineCorrected_N'];
end
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figurePng = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = makeFigure(OUT, visibility);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    set(fig, 'PaperOrientation', 'landscape', 'PaperType', 'A4');
    print(fig, OUT.figurePng, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters', '-bestfit');
    fprintf('Saved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.figurePng, OUT.figurePdf);
end
if opt.Visible
    OUT.figure = fig;
else
    close(fig);
end
end

function [windows, centers, samples] = makeTimeWindows(tb, opt)
starts = opt.TimeRangeMs(1):opt.StepMs: ...
    (opt.TimeRangeMs(2) - opt.WindowWidthMs);
windows = [starts(:), starts(:) + opt.WindowWidthMs];
centers = mean(windows, 2)';
samples = cell(size(windows, 1), 1);
for index = 1:size(windows, 1)
    samples{index} = find(tb >= windows(index, 1) & tb < windows(index, 2));
    assert(~isempty(samples{index}), ...
        'Window %g-%g ms contains no response samples.', ...
        windows(index, 1), windows(index, 2));
end
end

function response = readTimeResponses(responseFile, sourceRowRange, ...
        selectedRows, trialIndex, area, timeSample, baselineSample, chunkTrials)
source = matfile(responseFile);
[~, nAllTrials, ~] = size(source, 'normMUA');
rowByTrial = zeros(nAllTrials, 1);
rowByTrial(trialIndex) = 1:numel(trialIndex);
nBins = numel(timeSample);
response = nan(numel(trialIndex), numel(selectedRows), nBins);
fprintf('Reading %s time-resolved responses in chunks of %d trials.\n', ...
    area, chunkTrials);
for first = 1:chunkTrials:nAllTrials
    last = min(nAllTrials, first + chunkTrials - 1);
    range = first:last;
    selected = rowByTrial(range) > 0;
    if ~any(selected)
        continue;
    end
    raw = double(source.normMUA(sourceRowRange, range, :));
    baseline = mean(raw(:, :, baselineSample), 3, 'omitnan');
    raw = raw - baseline;
    rows = rowByTrial(range(selected));
    for binIndex = 1:nBins
        average = reshape(mean(raw(:, :, timeSample{binIndex}), 3, ...
            'omitnan'), numel(sourceRowRange), numel(range));
        average = average(selectedRows, selected);
        response(rows, :, binIndex) = average';
    end
end
assert(all(any(isfinite(response), 1), 'all'), ...
    'At least one site/bin combination has no finite trial responses.');
end

function Y = axialVector(angle)
Y = [cosd(2 * double(angle(:))), sind(2 * double(angle(:)))];
end

function standardized = standardizeFromTraining(response, training)
center = mean(response(training, :), 1, 'omitnan');
scale = std(response(training, :), 0, 1, 'omitnan');
scale(~isfinite(scale) | scale <= eps) = 1;
standardized = (response - center) ./ scale;
standardized(~isfinite(standardized)) = 0;
end

function lambda = scaledLambdaGrid(X, factor)
centered = X - mean(X, 1);
variable = sum(centered.^2, 1) > eps;
if any(variable)
    base = mean(sum(centered(:, variable).^2, 1));
else
    base = 1;
end
lambda = max(base, eps) * factor;
end

function prediction = ridgePathPrediction(X, Y, training, test, lambda)
XTrain = X(training, :);
YTrain = Y(training, :);
XTest = X(test, :);
[U, singularValue, V, centerX, centerY, variable] = ...
    ridgeDecomposition(XTrain, YTrain);
prediction = nan(size(X, 1), size(Y, 2), numel(lambda));
if isempty(singularValue)
    prediction(test, :, :) = repmat(centerY, nnz(test), 1, numel(lambda));
    return;
end
projectedY = U' * (YTrain - centerY);
for index = 1:numel(lambda)
    shrinkage = singularValue ./ (singularValue.^2 + lambda(index));
    coefficient = V * (shrinkage .* projectedY);
    prediction(test, :, index) = ...
        (XTest(:, variable) - centerX) * coefficient + centerY;
end
end

function prediction = ridgePrediction(XTrain, YTrain, XTest, lambda)
[U, singularValue, V, centerX, centerY, variable] = ...
    ridgeDecomposition(XTrain, YTrain);
if isempty(singularValue)
    prediction = repmat(centerY, size(XTest, 1), 1);
    return;
end
projectedY = U' * (YTrain - centerY);
shrinkage = singularValue ./ (singularValue.^2 + lambda);
coefficient = V * (shrinkage .* projectedY);
prediction = (XTest(:, variable) - centerX) * coefficient + centerY;
end

function [U, singularValue, V, centerX, centerY, variable] = ...
        ridgeDecomposition(X, Y)
fullCenter = mean(X, 1);
centerY = mean(Y, 1);
centered = X - fullCenter;
variable = sum(centered.^2, 1) > eps;
centerX = fullCenter(variable);
if ~any(variable)
    U = [];
    singularValue = [];
    V = [];
    return;
end
[U, S, V] = svd(centered(:, variable), 'econ');
singularValue = diag(S);
keep = singularValue > max(singularValue) * 1e-12;
U = U(:, keep);
V = V(:, keep);
singularValue = singularValue(keep);
end

function index = selectLambdaOneSE(foldError)
meanError = mean(foldError, 1, 'omitnan');
standardError = std(foldError, 0, 1, 'omitnan') / ...
    sqrt(size(foldError, 1));
[~, best] = min(meanError);
candidate = find(meanError <= meanError(best) + standardError(best));
assert(~isempty(candidate), 'No ridge lambda satisfies the one-SE rule.');
index = candidate(end);
end

function fold = groupBalancedFolds(group, nFolds, seed)
rng(seed, 'twister');
[groupValue, ~, groupIndex] = unique(group(:), 'sorted');
assert(numel(groupValue) >= nFolds, 'Fewer groups than folds.');
groupCount = accumarray(groupIndex, 1);
randomTie = rand(numel(groupValue), 1);
[~, order] = sortrows([-groupCount randomTie], [1 2]);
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

function [score, angularError] = summarizePredictions( ...
        prediction, targetAngle, distractorAngle, quartet)
nBins = size(prediction, 4);
quartets = unique(quartet(:));
score = nan(numel(quartets), nBins, 2);
angularError = nan(numel(quartets), nBins, 2);
truth = {targetAngle, distractorAngle};
for decodedIndex = 1:2
    for binIndex = 1:nBins
        value = prediction(:, :, decodedIndex, binIndex);
        vectorNorm = hypot(value(:, 1), value(:, 2));
        predictedAngle = mod(0.5 * atan2d(value(:, 2), value(:, 1)), 180);
        trialScore = cosd(2 * (predictedAngle - truth{decodedIndex}));
        trialError = axialDifference(predictedAngle, truth{decodedIndex});
        uninformative = ~isfinite(vectorNorm) | vectorNorm <= 1e-12;
        trialScore(uninformative) = 0;
        trialError(uninformative) = 45;
        for quartetIndex = 1:numel(quartets)
            use = quartet == quartets(quartetIndex);
            score(quartetIndex, binIndex, decodedIndex) = ...
                mean(trialScore(use), 'omitnan');
            angularError(quartetIndex, binIndex, decodedIndex) = ...
                mean(trialError(use), 'omitnan');
        end
    end
end
end

function difference = axialDifference(first, second)
difference = abs(mod(2 * (first - second) + 180, 360) - 180) / 2;
end

function [summary, baselineReferenced] = summarizeTimeCourse( ...
        target, distractor, delta, ...
        windows, centers, opt)
nQuartets = size(delta, 1);
nBins = size(delta, 2);
prestimulus = windows(:, 2) <= 0;
assert(any(prestimulus), 'No fully prestimulus windows are available.');
targetBaseline = mean(target(:, prestimulus), 2);
distractorBaseline = mean(distractor(:, prestimulus), 2);
targetChange = target - targetBaseline;
distractorChange = distractor - distractorBaseline;
deltaChange = targetChange - distractorChange;
targetMean = mean(target, 1)';
distractorMean = mean(distractor, 1)';
deltaMean = mean(delta, 1)';
targetSEM = (std(target, 0, 1) / sqrt(nQuartets))';
distractorSEM = (std(distractor, 0, 1) / sqrt(nQuartets))';
deltaSEM = (std(delta, 0, 1) / sqrt(nQuartets))';
targetChangeMean = mean(targetChange, 1)';
distractorChangeMean = mean(distractorChange, 1)';
deltaChangeMean = mean(deltaChange, 1)';
targetChangeSEM = (std(targetChange, 0, 1) / sqrt(nQuartets))';
distractorChangeSEM = ...
    (std(distractorChange, 0, 1) / sqrt(nQuartets))';
deltaChangeSEM = (std(deltaChange, 0, 1) / sqrt(nQuartets))';
pointwiseP = nan(nBins, 1);
for binIndex = 1:nBins
    pointwiseP(binIndex) = signFlipP(deltaChange(:, binIndex), ...
        opt.SignFlipSamples, opt.RandomSeed + 30000 + binIndex);
end
summary = table(windows(:, 1), windows(:, 2), centers(:), ...
    targetMean, targetSEM, distractorMean, distractorSEM, ...
    deltaMean, deltaSEM, targetChangeMean, targetChangeSEM, ...
    distractorChangeMean, distractorChangeSEM, deltaChangeMean, ...
    deltaChangeSEM, pointwiseP, ...
    'VariableNames', {'StartMs','EndMs','CenterMs','TargetAxialScore', ...
    'TargetSEM','DistractorAxialScore','DistractorSEM', ...
    'TargetMinusDistractor','RawDifferenceSEM','TargetChangeFromBaseline', ...
    'TargetChangeSEM','DistractorChangeFromBaseline', ...
    'DistractorChangeSEM','TargetAdvantageChangeFromBaseline', ...
    'DifferenceChangeSEM','PointwiseSignFlipP'});
baselineReferenced = struct();
baselineReferenced.target = targetChange;
baselineReferenced.distractor = distractorChange;
baselineReferenced.targetMinusDistractor = deltaChange;
baselineReferenced.targetBaseline = targetBaseline;
baselineReferenced.distractorBaseline = distractorBaseline;
baselineReferenced.prestimulusWindowMask = prestimulus;
end

function pValue = signFlipP(values, nSamples, seed)
values = values(isfinite(values));
observed = mean(values);
rng(seed, 'twister');
null = nan(nSamples, 1);
for sample = 1:nSamples
    signs = 2 * (rand(numel(values), 1) >= 0.5) - 1;
    null(sample) = mean(values .* signs);
end
pValue = (1 + nnz(abs(null) >= abs(observed))) / (nSamples + 1);
end

function C = signedClusterSignFlip(delta, timeWindows, opt)
nQuartets = size(delta, 1);
observedT = oneSampleT(delta);
threshold = tinv(1 - opt.ClusterFormingAlpha / 2, nQuartets - 1);
observed = findSignedClusters(observedT, threshold, timeWindows);

rng(opt.RandomSeed + 40000, 'twister');
maxMassNull = zeros(opt.ClusterPermutations, 1);
for permutation = 1:opt.ClusterPermutations
    signs = 2 * (rand(nQuartets, 1) >= 0.5) - 1;
    permutedT = oneSampleT(delta .* signs);
    permuted = findSignedClusters(permutedT, threshold, timeWindows);
    if ~isempty(permuted)
        maxMassNull(permutation) = max([permuted.mass]);
    end
end
for index = 1:numel(observed)
    observed(index).correctedP = ...
        (1 + nnz(maxMassNull >= observed(index).mass)) / ...
        (opt.ClusterPermutations + 1);
    observed(index).significant = observed(index).correctedP < ...
        opt.ClusterAlpha;
end
C = struct();
C.test = ['Two-sided paired cluster-mass sign-flip test; each quartet ' ...
    'receives one sign across its complete time course.'];
C.clusterFormingAlpha = opt.ClusterFormingAlpha;
C.clusterFormingThresholdT = threshold;
C.familywiseAlpha = opt.ClusterAlpha;
C.permutations = opt.ClusterPermutations;
C.observedT = observedT;
C.observed = observed;
C.maxAbsoluteClusterMassNull = maxMassNull;
end

function statistic = oneSampleT(data)
n = size(data, 1);
standardError = std(data, 0, 1) / sqrt(n);
statistic = mean(data, 1) ./ standardError;
statistic(~isfinite(statistic)) = 0;
end

function clusters = findSignedClusters(statistic, threshold, timeWindows)
template = struct('startBin', [], 'endBin', [], 'startMs', [], ...
    'endMs', [], 'direction', '', 'mass', [], 'correctedP', [], ...
    'significant', []);
clusters = repmat(template, 0, 1);
clusters = appendClusters(clusters, statistic > threshold, statistic, ...
    timeWindows, 'target > distractor');
clusters = appendClusters(clusters, statistic < -threshold, -statistic, ...
    timeWindows, 'distractor > target');
if ~isempty(clusters)
    [~, order] = sort([clusters.startBin]);
    clusters = clusters(order);
end
end

function clusters = appendClusters(clusters, mask, massStatistic, ...
        timeWindows, direction)
transitions = diff([false mask false]);
starts = find(transitions == 1);
ends = find(transitions == -1) - 1;
for index = 1:numel(starts)
    row = numel(clusters) + 1;
    clusters(row).startBin = starts(index);
    clusters(row).endBin = ends(index);
    clusters(row).startMs = timeWindows(starts(index), 1);
    clusters(row).endMs = timeWindows(ends(index), 2);
    clusters(row).direction = direction;
    clusters(row).mass = sum(massStatistic(starts(index):ends(index)));
    clusters(row).correctedP = NaN;
    clusters(row).significant = false;
end
end

function printClusters(cluster)
if isempty(cluster.observed)
    fprintf('  No supra-threshold target-distractor clusters.\n');
    return;
end
for index = 1:numel(cluster.observed)
    C = cluster.observed(index);
    fprintf('  %s cluster %g-%g ms: mass %.2f, corrected p=%.4g%s.\n', ...
        C.direction, C.startMs, C.endMs, C.mass, C.correctedP, ...
        significanceLabel(C.significant));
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
targetColor = [0.82 0.22 0.12];
distractorColor = [0.16 0.43 0.72];
deltaColor = [0.08 0.48 0.30];
time = OUT.timeCentersMs;
S = OUT.summary;
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [70 50 1400 900], 'Name', ...
    sprintf('%s capsule-orientation decoding over time', OUT.area), ...
    'NumberTitle', 'off');
tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

top = nexttile;
hold(top, 'on');
fillSEM(top, time, S.TargetAxialScore', S.TargetSEM', targetColor, 0.18);
fillSEM(top, time, S.DistractorAxialScore', S.DistractorSEM', ...
    distractorColor, 0.16);
hTarget = plot(top, time, S.TargetAxialScore, '-', ...
    'Color', targetColor, 'LineWidth', 2.4);
hDistractor = plot(top, time, S.DistractorAxialScore, '-', ...
    'Color', distractorColor, 'LineWidth', 2.4);
xline(top, 0, '-', 'Color', [0.20 0.21 0.22], 'LineWidth', 1.3);
yline(top, 0, ':', 'Color', [0.35 0.36 0.37]);
shadeLateWindow(top);
xlim(top, OUT.options.TimeRangeMs);
ylabel(top, 'Cross-validated axial score');
title(top, 'Target and distractor capsule-orientation decoding', ...
    'FontWeight', 'bold');
legend(top, [hTarget hDistractor], {'Target orientation', ...
    'Distractor orientation'}, 'Location', 'northwest', 'Box', 'off');
R = OUT.originalBroadWindowSummary;
C = OUT.originalBroadWindowComparison;
if ~isempty(R)
    text(top, 0.99, 0.96, sprintf(['Separate pooled 300-500 ms fit: ' ...
        'T %.3f, D %.3f'], ...
        R.AxialScore(R.DecodedObject == "target"), ...
        R.AxialScore(R.DecodedObject == "distractor")), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', 'FontSize', 9.5, ...
        'Color', [0.28 0.29 0.30]);
end
formatAxes(top);

bottom = nexttile;
hold(bottom, 'on');
fillSEM(bottom, time, S.TargetAdvantageChangeFromBaseline', ...
    S.DifferenceChangeSEM', deltaColor, 0.18);
hDelta = plot(bottom, time, S.TargetAdvantageChangeFromBaseline, '-', ...
    'Color', deltaColor, 'LineWidth', 2.6);
xline(bottom, 0, '-', 'Color', [0.20 0.21 0.22], 'LineWidth', 1.3);
yline(bottom, 0, ':', 'Color', [0.30 0.31 0.32], 'LineWidth', 1.2);
shadeLateWindow(bottom);
xlim(bottom, OUT.options.TimeRangeMs);
xlabel(bottom, 'Time from stimulus onset (ms)');
ylabel(bottom, {'Change in target advantage'; 'from prestimulus level'});
title(bottom, sprintf(['Stimulus-evoked target advantage | paired two-sided ' ...
    'cluster sign-flip, %d permutations'], ...
    OUT.clusterInference.permutations), ...
    'FontWeight', 'bold');
formatAxes(bottom);
drawSignificantClusters(bottom, OUT.clusterInference.observed);
legend(bottom, hDelta, {'Target - distractor'}, ...
    'Location', 'northwest', 'Box', 'off');
if ~isempty(C)
    text(bottom, 0.99, 0.96, sprintf(['Separate pooled 300-500 ms fit: ' ...
        'raw T-D %.3f, p=%.3g'], C.TargetMinusDistractorScore, ...
        C.SignFlipP), 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'FontSize', 9.5, 'Color', [0.28 0.29 0.30]);
end

sgtitle(sprintf(['%s global capsule orientation, trial-baseline corrected | ' ...
    '%s sites: N=%d, %d quartets | %g-ms windows, %g-ms step | ' ...
    '%dx%d-fold quartet CV'], ...
    OUT.area, OUT.siteSelectionLabel, numel(OUT.siteIndexLocal), ...
    numel(unique(OUT.quartet)), ...
    OUT.options.WindowWidthMs, OUT.options.StepMs, ...
    OUT.options.NumRepeats, OUT.options.NumOuterFolds), ...
    'FontWeight', 'bold');
end

function fillSEM(ax, time, center, sem, color, alpha)
fill(ax, [time fliplr(time)], ...
    [center - sem fliplr(center + sem)], color, ...
    'FaceAlpha', alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function shadeLateWindow(ax)
yl = ylim(ax);
handle = patch(ax, [300 500 500 300], [yl(1) yl(1) yl(2) yl(2)], ...
    [0.88 0.89 0.90], 'FaceAlpha', 0.22, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
uistack(handle, 'bottom');
ylim(ax, yl);
end

function drawSignificantClusters(ax, clusters)
clusters = clusters([clusters.significant]);
if isempty(clusters)
    return;
end
yl = ylim(ax);
span = diff(yl);
for index = 1:numel(clusters)
    y = yl(2) - (0.05 + 0.07 * (index - 1)) * span;
    color = [0.55 0.08 0.10];
    if strcmp(clusters(index).direction, 'distractor > target')
        color = [0.08 0.28 0.58];
    end
    plot(ax, [clusters(index).startMs clusters(index).endMs], [y y], ...
        '-', 'Color', color, 'LineWidth', 5, 'HandleVisibility', 'off');
    text(ax, mean([clusters(index).startMs clusters(index).endMs]), ...
        y - 0.02 * span, sprintf('p=%.3g', clusters(index).correctedP), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', 9, 'Color', color);
end
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 11, 'Layer', 'top');
end
