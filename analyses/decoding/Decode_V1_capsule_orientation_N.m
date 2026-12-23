function OUT = Decode_V1_capsule_orientation_N(varargin)
%DECODE_V1_CAPSULE_ORIENTATION_N Decode target and distractor axes from V1.
%
% Axial orientation is represented by [cos(2 theta), sin(2 theta)]. Ridge
% regression is evaluated with nested, quartet-held-out cross-validation.
% Dynamic curve/background response masks are compared with mask-only
% controls so geometry carried by the mask is visible explicitly.

p = inputParser;
p.addParameter('ResponseWindow', [300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && x(1) < x(2));
p.addParameter('SNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('BackgroundMinEdgeDistanceDeg', [0 2 5], ...
    @(x) isnumeric(x) && isvector(x) && all(isfinite(x)) && all(x >= 0));
p.addParameter('MinimumBackgroundSitesPerQuartet', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('PixelsPerDegree', [], ...
    @(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0));
p.addParameter('Days', [1 2], ...
    @(x) isnumeric(x) && isvector(x) && ~isempty(x));
p.addParameter('OnlyCorrect', true, @(x) islogical(x) && isscalar(x));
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
p.addParameter('RandomSeed', 210926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ChunkTrials', 100, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
opt.LambdaFactors = unique(double(opt.LambdaFactors(:)'));
opt.BackgroundMinEdgeDistanceDeg = unique( ...
    double(opt.BackgroundMinEdgeDistanceDeg(:)'), 'stable');

cfg = config();
geometryFile = fullfile(cfg.matDir, 'Tall_V1_lines_N.mat');
coordinateFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
snrFile = fullfile(cfg.matDir, 'SNR_V1_byColor_byWindow.mat');
dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
responseFile = fullfile(dataDir, 'ObjAtt_lines_normMUA.mat');
trialFile = fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat');
required = {geometryFile, coordinateFile, snrFile, responseFile, trialFile};
for fileIndex = 1:numel(required)
    assert(isfile(required{fileIndex}), 'Missing %s.', required{fileIndex});
end

if isempty(opt.PixelsPerDegree)
    calibrationFile = fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
        'BarMap_Nilson.mat');
    assert(isfile(calibrationFile), 'Missing %s.', calibrationFile);
    calibration = load(calibrationFile, 'pixperdeg');
    pixelsPerDegree = double(calibration.pixperdeg);
else
    calibrationFile = '';
    pixelsPerDegree = double(opt.PixelsPerDegree);
end

geometry = load(geometryFile, 'Tall_V1');
coordinates = load(coordinateFile, 'ALLCOORDS');
snrData = load(snrFile, 'SNR');
Tall = geometry.Tall_V1;
assert(numel(Tall) == 384, 'Expected geometry for 384 stimuli.');

snrMatrix = [snrData.SNR.yellowEarly, snrData.SNR.yellowLate, ...
    snrData.SNR.purpleEarly, snrData.SNR.purpleLate];
bestSNR = max(double(snrMatrix), [], 2, 'omitnan');
responsiveMask = isfinite(bestSNR) & bestSNR > opt.SNRThreshold;
responsiveSites = find(responsiveMask);
assert(nnz(responsiveMask) == 190, ...
    'The established V1 responsive-site count changed from 190 to %d.', ...
    nnz(responsiveMask));

[targetAngleByStimulus, distractorAngleByStimulus] = ...
    stimulusAngles(coordinates.ALLCOORDS, 384);
[curveMaskByStimulus, backgroundMaskByStimulus, ...
    nearestEdgeDistanceDeg, maskQC] = stimulusMasks(Tall, ...
    responsiveSites, coordinates.ALLCOORDS, ...
    opt.BackgroundMinEdgeDistanceDeg, pixelsPerDegree);
geometryQC = validateQuartetGeometry(targetAngleByStimulus, ...
    distractorAngleByStimulus, curveMaskByStimulus, ...
    backgroundMaskByStimulus);
eligibleQuartetByDistance = ...
    maskQC.backgroundQuartetSiteCount >= opt.MinimumBackgroundSitesPerQuartet;
nEligibleQuartetsByDistance = sum(eligibleQuartetByDistance, 2);
decodableDistance = nEligibleQuartetsByDistance >= ...
    max(opt.NumOuterFolds, opt.NumInnerFolds + 1);
decodedBackgroundDistanceDeg = ...
    opt.BackgroundMinEdgeDistanceDeg(decodableDistance);
assert(any(decodableDistance), ...
    'No background distance has enough quartets for cross-validation.');
analysisQuartet = find(all(eligibleQuartetByDistance(decodableDistance, :), 1));
assert(numel(analysisQuartet) >= opt.NumOuterFolds, ...
    'Only %d quartets survive the common background-site criterion.', ...
    numel(analysisQuartet));
analysisBackgroundSiteCountRange = nan(nnz(decodableDistance), 3);
decodedRows = find(decodableDistance);
for decodedIndex = 1:numel(decodedRows)
    count = maskQC.backgroundQuartetSiteCount( ...
        decodedRows(decodedIndex), analysisQuartet);
    analysisBackgroundSiteCountRange(decodedIndex, :) = ...
        [min(count) median(count) max(count)];
end
fprintf('Background nearest-edge coverage (minimum %d sites/quartet):\n', ...
    opt.MinimumBackgroundSitesPerQuartet);
for distanceIndex = 1:numel(opt.BackgroundMinEdgeDistanceDeg)
    fprintf('  >=%g deg: %d/96 quartets%s\n', ...
        opt.BackgroundMinEdgeDistanceDeg(distanceIndex), ...
        nEligibleQuartetsByDistance(distanceIndex), ...
        conditionalLabel(decodableDistance(distanceIndex), ...
        ' included', ' insufficient for CV'));
end
fprintf('  Common analysis set: %d quartets.\n', numel(analysisQuartet));

trialSource = matfile(trialFile);
ALLMAT = double(trialSource.ALLMAT);
tb = double(trialSource.tb);
tb = tb(:)';
assert(size(ALLMAT, 2) >= 11, 'Expected the 11-column Nilson ALLMAT format.');
stimulusAll = double(ALLMAT(:, 1));
include = ismember(ALLMAT(:, 11), opt.Days(:)) & ...
    isfinite(stimulusAll) & stimulusAll >= 1 & stimulusAll <= 384 & ...
    stimulusAll == floor(stimulusAll);
if opt.OnlyCorrect
    include = include & ALLMAT(:, 9) == 1;
end
trialIndex = find(include);
stimulus = stimulusAll(include);
quartet = stimulusToQuartet(stimulus);
assert(numel(unique(quartet)) == 96, ...
    'Expected included trials from all 96 quartets.');
useAnalysisQuartet = ismember(quartet, analysisQuartet);
trialIndex = trialIndex(useAnalysisQuartet);
stimulus = stimulus(useAnalysisQuartet);
quartet = quartet(useAnalysisQuartet);

timeMask = tb >= opt.ResponseWindow(1) & tb <= opt.ResponseWindow(2);
timeSamples = find(timeMask);
assert(~isempty(timeSamples), 'Response window does not overlap the data.');
response = readTrialResponses(responseFile, responsiveSites, trialIndex, ...
    timeSamples, opt.ChunkTrials);
curveMask = curveMaskByStimulus(:, stimulus)';
backgroundMask = permute(backgroundMaskByStimulus( ...
    :, stimulus, decodableDistance), [2 1 3]);

targetAngle = targetAngleByStimulus(stimulus);
distractorAngle = distractorAngleByStimulus(stimulus);
targetY = axialVector(targetAngle);
distractorY = axialVector(distractorAngle);

[modelNames, modelLabels] = modelDefinitions( ...
    decodedBackgroundDistanceDeg);
decodedNames = {'target', 'distractor'};
nModels = numel(modelNames);
nTrials = numel(trialIndex);
prediction = nan(nTrials, 2, nModels, 2, opt.NumRepeats);
selectedLambdaFactor = nan(nModels, 2, opt.NumRepeats, ...
    opt.NumOuterFolds);
foldIndex = zeros(nTrials, opt.NumRepeats);

fprintf(['\nV1 capsule-axis decoder: %d trials, %d quartets, %d responsive ' ...
    'sites; sampled window %g-%g ms.\n'], nTrials, ...
    numel(unique(quartet)), numel(responsiveSites), ...
    tb(timeSamples(1)), tb(timeSamples(end)));
timer = tic;
for repeatIndex = 1:opt.NumRepeats
    foldIndex(:, repeatIndex) = groupBalancedFolds(quartet, ...
        opt.NumOuterFolds, opt.RandomSeed + repeatIndex);
    for outerFold = 1:opt.NumOuterFolds
        test = foldIndex(:, repeatIndex) == outerFold;
        train = ~test;
        standardizedResponse = standardizeFromTraining(response, train);
        features = buildFeatureSets(standardizedResponse, curveMask, ...
            backgroundMask);
        trainQuartet = quartet(train);
        innerFold = groupBalancedFolds(trainQuartet, opt.NumInnerFolds, ...
            opt.RandomSeed + 10000 * repeatIndex + outerFold);
        combinedOutcome = [targetY distractorY];
        trainingOutcome = combinedOutcome(train, :);
        for modelIndex = 1:nModels
            X = features{modelIndex};
            lambda = scaledLambdaGrid(X(train, :), opt.LambdaFactors);
            meanSquaredError = nan(opt.NumInnerFolds, numel(lambda), 2);
            for innerIndex = 1:opt.NumInnerFolds
                innerTest = innerFold == innerIndex;
                innerTrain = ~innerTest;
                    pathPrediction = ridgePathPrediction( ...
                        X(train, :), trainingOutcome, ...
                        innerTrain, innerTest, lambda);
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
                prediction(test, :, modelIndex, decodedIndex, repeatIndex) = ...
                    ridgePrediction(X(train, :), ...
                    combinedOutcome(train, columns), ...
                    X(test, :), lambda(lambdaIndex));
                selectedLambdaFactor(modelIndex, decodedIndex, ...
                    repeatIndex, outerFold) = opt.LambdaFactors(lambdaIndex);
            end
        end
        elapsed = toc(timer);
        completed = (repeatIndex - 1) * opt.NumOuterFolds + outerFold;
        total = opt.NumRepeats * opt.NumOuterFolds;
        eta = elapsed * (total / completed - 1);
        fprintf('  repeat %d/%d, outer fold %d/%d complete; ETA %.1f min.\n', ...
            repeatIndex, opt.NumRepeats, outerFold, opt.NumOuterFolds, ...
            eta / 60);
    end
end
assert(all(isfinite(prediction(:))), ...
    'Cross-validated predictions contain non-finite values.');

meanPrediction = mean(prediction, 5);
summary = table();
quartetScore = cell(nModels, 2);
quartetAngularError = cell(nModels, 2);
row = 0;
for modelIndex = 1:nModels
    for decodedIndex = 1:2
        row = row + 1;
        if decodedIndex == 1
            truth = targetAngle;
        else
            truth = distractorAngle;
        end
        metric = orientationMetrics(meanPrediction(:, :, modelIndex, ...
            decodedIndex), truth, quartet, opt.SignFlipSamples, ...
            opt.RandomSeed + 100000 + row);
        quartetScore{modelIndex, decodedIndex} = metric.quartetScore;
        quartetAngularError{modelIndex, decodedIndex} = ...
            metric.quartetAngularErrorDeg;
        summary = [summary; table(string(modelNames{modelIndex}), ...
            string(modelLabels{modelIndex}), string(decodedNames{decodedIndex}), ...
            metric.score, metric.scoreSEM, metric.meanAngularErrorDeg, ...
            metric.angularErrorSEM, metric.medianAngularErrorDeg, ...
            metric.signFlipP, ...
            'VariableNames', {'Model','Input','DecodedObject','AxialScore', ...
            'AxialScoreSEM','MeanAngularErrorDeg','AngularErrorSEM', ...
            'MedianAngularErrorDeg','SignFlipP'})]; %#ok<AGROW>
    end
end

comparison = targetDistractorComparison(quartetScore, modelNames, ...
    modelLabels, opt.SignFlipSamples, opt.RandomSeed + 200000);
maskComparison = activityMaskComparison(quartetScore, decodedNames, ...
    decodedBackgroundDistanceDeg, opt.SignFlipSamples, ...
    opt.RandomSeed + 300000);

OUT = struct();
OUT.description = ['Nested quartet-held-out ridge decoding of target and ' ...
    'distractor capsule axial orientation from V1 activity.'];
OUT.monkey = 'Mr Nilson';
OUT.responseWindowRequested = opt.ResponseWindow;
OUT.responseWindowSampled = [tb(timeSamples(1)) tb(timeSamples(end))];
OUT.options = opt;
OUT.siteIndexLocal = responsiveSites;
OUT.bestSNR = bestSNR(responsiveSites);
OUT.siteInclusion = sprintf(['Maximum historical V1 color-by-window SNR ' ...
    '> %.2f; no orientation or attention-effect selection.'], opt.SNRThreshold);
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.targetAngleDeg = targetAngle;
OUT.distractorAngleDeg = distractorAngle;
OUT.curveMask = curveMask;
OUT.backgroundMask = backgroundMask;
OUT.backgroundMinEdgeDistanceDeg = opt.BackgroundMinEdgeDistanceDeg;
OUT.decodedBackgroundMinEdgeDistanceDeg = decodedBackgroundDistanceDeg;
OUT.minimumBackgroundSitesPerQuartet = ...
    opt.MinimumBackgroundSitesPerQuartet;
OUT.nEligibleQuartetsByDistance = nEligibleQuartetsByDistance;
OUT.decodableDistance = decodableDistance;
OUT.analysisQuartet = analysisQuartet;
OUT.analysisBackgroundSiteCountRange = analysisBackgroundSiteCountRange;
OUT.nearestEdgeDistanceDegBySiteStimulus = nearestEdgeDistanceDeg;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.pixelCalibrationFile = calibrationFile;
OUT.maskDefinition = ['Curve means target or distractor assignment with ' ...
    'overlap excluded. Background masks require a background assignment ' ...
    'and the requested minimum RF-center distance from the nearest capsule ' ...
    'boundary. Response activity is training-standardized before masking.'];
OUT.orientationRepresentation = '[cos(2 theta), sin(2 theta)]';
OUT.crossValidation = sprintf(['%dx%d outer folds with %d inner folds; ' ...
    'complete quartets held out at every level; lambda uses the one-SE rule.'], ...
    opt.NumRepeats, opt.NumOuterFolds, opt.NumInnerFolds);
OUT.modelNames = modelNames;
OUT.modelLabels = modelLabels;
OUT.decodedNames = decodedNames;
OUT.predictionByRepeat = prediction;
OUT.meanPrediction = meanPrediction;
OUT.foldIndex = foldIndex;
OUT.selectedLambdaFactor = selectedLambdaFactor;
OUT.quartetScore = quartetScore;
OUT.quartetAngularErrorDeg = quartetAngularError;
OUT.summary = summary;
OUT.targetDistractorComparison = comparison;
OUT.activityMaskComparison = maskComparison;
OUT.maskQC = maskQC;
OUT.geometryQC = geometryQC;
OUT.sourceFiles = [required {calibrationFile}];

stem = sprintf(['V1_capsule_orientation_decoder_backgroundEdgeDistance_' ...
    '%gto%gms_N'], ...
    opt.ResponseWindow(1), opt.ResponseWindow(2));
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.comparisonFile = fullfile(cfg.resultsDir, ...
    [stem '_target_vs_distractor.csv']);
OUT.maskComparisonFile = fullfile(cfg.resultsDir, ...
    [stem '_activity_vs_mask.csv']);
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
    writetable(comparison, OUT.comparisonFile);
    writetable(maskComparison, OUT.maskComparisonFile);
    set(fig, 'PaperPositionMode', 'auto');
    print(fig, OUT.figurePng, '-dpng', '-r220');
    set(fig, 'PaperOrientation', 'landscape', 'PaperType', 'A4');
    print(fig, OUT.figurePdf, '-dpdf', '-painters', '-bestfit');
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s and %s\n', OUT.figurePng, OUT.figurePdf);
end
if opt.Visible
    OUT.figure = fig;
else
    close(fig);
end

fprintf('\nV1 axial-orientation decoding summary\n');
disp(summary);
fprintf('Target-minus-distractor comparisons\n');
disp(comparison);
fprintf('Activity-minus-mask comparisons\n');
disp(maskComparison);
end

function [targetAngle, distractorAngle] = stimulusAngles(ALLCOORDS, nStimuli)
targetAngle = nan(nStimuli, 1);
distractorAngle = nan(nStimuli, 1);
for stimulus = 1:nStimuli
    coordinates = ALLCOORDS.(sprintf('stim_%d', stimulus));
    targetAngle(stimulus) = endpointAngle(coordinates.s, coordinates.t_fig);
    distractorAngle(stimulus) = ...
        endpointAngle(coordinates.s, coordinates.t_back);
end
assert(all(isfinite(targetAngle)) && all(isfinite(distractorAngle)), ...
    'Capsule angles contain non-finite values.');
end

function angle = endpointAngle(junction, endpoint)
delta = double(endpoint(:) - junction(:));
angle = mod(atan2d(delta(2), delta(1)), 180);
end

function [curve, background, nearestEdgeDistanceDeg, QC] = stimulusMasks( ...
        Tall, sites, ALLCOORDS, minimumDistanceDeg, pixelsPerDegree)
nSites = numel(sites);
nStimuli = numel(Tall);
curve = false(nSites, nStimuli);
background = false(nSites, nStimuli, numel(minimumDistanceDeg));
nearestEdgeDistanceDeg = nan(nSites, nStimuli);
overlapCount = zeros(nStimuli, 1);
for stimulus = 1:nStimuli
    T = Tall(stimulus).T;
    assignment = string(T.assignment(sites));
    overlap = false(nSites, 1);
    if ismember('overlap', T.Properties.VariableNames)
        overlap = logical(T.overlap(sites));
    end
    curve(:, stimulus) = ~overlap & ...
        (assignment == "target" | assignment == "distractor");
    coordinates = ALLCOORDS.(sprintf('stim_%d', stimulus));
    toPixel = @(point) [point(1) + 512, 384 - point(2)];
    junction = toPixel(double(coordinates.s(:))');
    target = toPixel(double(coordinates.t_fig(:))');
    distractor = toPixel(double(coordinates.t_back(:))');
    points = [double(T.x_px(sites)), double(T.y_px(sites))];
    targetCenterlineDistance = pointSegmentDistance(points, junction, target);
    distractorCenterlineDistance = ...
        pointSegmentDistance(points, junction, distractor);
    capsuleRadius = double(Tall(stimulus).widthPx) / 2;
    nearestEdgeDistanceDeg(:, stimulus) = ...
        (min(targetCenterlineDistance, distractorCenterlineDistance) - ...
        capsuleRadius) / pixelsPerDegree;
    originalBackground = ~overlap & assignment == "background";
    for distanceIndex = 1:numel(minimumDistanceDeg)
        background(:, stimulus, distanceIndex) = originalBackground & ...
            nearestEdgeDistanceDeg(:, stimulus) >= ...
            minimumDistanceDeg(distanceIndex);
    end
    overlapCount(stimulus) = nnz(overlap);
end
firstBackground = background(:, :, 1);
assert(~any(curve(:) & firstBackground(:)), ...
    'Curve and background masks overlap.');
QC = struct();
QC.curveSiteCountRange = [min(sum(curve, 1)) median(sum(curve, 1)) ...
    max(sum(curve, 1))];
QC.backgroundMinEdgeDistanceDeg = minimumDistanceDeg;
QC.backgroundSiteCountRange = nan(numel(minimumDistanceDeg), 3);
QC.backgroundQuartetSiteCount = nan(numel(minimumDistanceDeg), 96);
for distanceIndex = 1:numel(minimumDistanceDeg)
    count = sum(background(:, :, distanceIndex), 1);
    QC.backgroundSiteCountRange(distanceIndex, :) = ...
        [min(count) median(count) max(count)];
    for quartet = 1:96
        members = quartetMembers(quartet);
        QC.backgroundQuartetSiteCount(distanceIndex, quartet) = ...
            count(members(1));
    end
end
QC.overlapSiteCountRange = [min(overlapCount) median(overlapCount) ...
    max(overlapCount)];
end

function distance = pointSegmentDistance(points, segmentStart, segmentEnd)
segment = segmentEnd - segmentStart;
segmentLengthSquared = sum(segment.^2);
if segmentLengthSquared == 0
    projection = repmat(segmentStart, size(points, 1), 1);
else
    fraction = ((points - segmentStart) * segment') / segmentLengthSquared;
    fraction = max(0, min(1, fraction));
    projection = segmentStart + fraction .* segment;
end
distance = hypot(points(:, 1) - projection(:, 1), ...
    points(:, 2) - projection(:, 2));
end

function QC = validateQuartetGeometry(target, distractor, curve, background)
maxSwapError = 0;
nCurveMaskMismatch = 0;
nBackgroundMaskMismatch = zeros(1, size(background, 3));
for quartet = 1:96
    members = quartetMembers(quartet);
    referenceCurve = curve(:, members(1));
    for member = members(2:end)
        nCurveMaskMismatch = nCurveMaskMismatch + ...
            nnz(curve(:, member) ~= referenceCurve);
        for distanceIndex = 1:size(background, 3)
            referenceBackground = background(:, members(1), distanceIndex);
            nBackgroundMaskMismatch(distanceIndex) = ...
                nBackgroundMaskMismatch(distanceIndex) + nnz( ...
                background(:, member, distanceIndex) ~= referenceBackground);
        end
    end
    maxSwapError = max([maxSwapError, ...
        axialDifference(target(members(1)), target(members(3))), ...
        axialDifference(target(members(2)), target(members(4))), ...
        axialDifference(target(members(1)), distractor(members(2))), ...
        axialDifference(distractor(members(1)), target(members(2)))]);
end
assert(maxSwapError < 1e-8, 'Target/distractor geometry is not an exact swap.');
assert(nCurveMaskMismatch == 0 && all(nBackgroundMaskMismatch == 0), ...
    'Curve/background union masks change within a quartet.');
QC = struct('maxAxialSwapErrorDeg', maxSwapError, ...
    'nCurveMaskMismatch', nCurveMaskMismatch, ...
    'nBackgroundMaskMismatch', nBackgroundMaskMismatch);
end

function difference = axialDifference(first, second)
difference = abs(mod(2 * (first - second) + 180, 360) - 180) / 2;
end

function response = readTrialResponses(responseFile, sites, trialIndex, ...
        timeSamples, chunkTrials)
source = matfile(responseFile);
[~, nAllTrials, ~] = size(source, 'normMUA');
rowByTrial = zeros(nAllTrials, 1);
rowByTrial(trialIndex) = 1:numel(trialIndex);
response = nan(numel(trialIndex), numel(sites));
fprintf('Reading V1 responses in chunks of %d trials.\n', chunkTrials);
for first = 1:chunkTrials:nAllTrials
    last = min(nAllTrials, first + chunkTrials - 1);
    range = first:last;
    selected = rowByTrial(range) > 0;
    if ~any(selected)
        continue;
    end
    raw = double(source.normMUA(1:512, range, timeSamples));
    average = reshape(mean(raw, 3, 'omitnan'), 512, numel(range));
    average = average(sites, :);
    rows = rowByTrial(range(selected));
    response(rows, :) = average(:, selected)';
end
assert(all(any(isfinite(response), 1)), ...
    'At least one responsive site has no finite trial responses.');
end

function Y = axialVector(angle)
Y = [cosd(2 * double(angle(:))), sind(2 * double(angle(:)))];
end

function [names, labels] = modelDefinitions(minimumDistanceDeg)
names = {'allActivity', 'curveActivity', 'curveMaskOnly'};
labels = {'All responsive activity', 'Curve activity', 'Curve mask only'};
for distanceIndex = 1:numel(minimumDistanceDeg)
    tag = strrep(sprintf('%g', minimumDistanceDeg(distanceIndex)), '.', 'p');
    names{end + 1} = sprintf('background%sdegActivity', tag); %#ok<AGROW>
    names{end + 1} = sprintf('background%sdegMaskOnly', tag); %#ok<AGROW>
    labels{end + 1} = sprintf('Background >=%g deg activity', ...
        minimumDistanceDeg(distanceIndex)); %#ok<AGROW>
    labels{end + 1} = sprintf('Background >=%g deg mask only', ...
        minimumDistanceDeg(distanceIndex)); %#ok<AGROW>
end
end

function standardized = standardizeFromTraining(response, training)
center = mean(response(training, :), 1, 'omitnan');
scale = std(response(training, :), 0, 1, 'omitnan');
scale(~isfinite(scale) | scale <= eps) = 1;
standardized = (response - center) ./ scale;
standardized(~isfinite(standardized)) = 0;
end

function features = buildFeatureSets(response, curveMask, backgroundMask)
features = {response, response .* double(curveMask), double(curveMask)};
for distanceIndex = 1:size(backgroundMask, 3)
    mask = double(backgroundMask(:, :, distanceIndex));
    features{end + 1} = response .* mask; %#ok<AGROW>
    features{end + 1} = mask; %#ok<AGROW>
end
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

function metric = orientationMetrics(prediction, truth, quartet, ...
        nSignFlip, seed)
vectorNorm = hypot(prediction(:, 1), prediction(:, 2));
predictedAngle = mod(0.5 * atan2d(prediction(:, 2), prediction(:, 1)), 180);
score = cosd(2 * (predictedAngle - truth));
error = axialDifference(predictedAngle, truth);
uninformative = ~isfinite(vectorNorm) | vectorNorm <= 1e-12;
score(uninformative) = 0;
error(uninformative) = 45;
quartets = unique(quartet(:));
quartetScore = nan(numel(quartets), 1);
quartetError = nan(numel(quartets), 1);
for index = 1:numel(quartets)
    use = quartet == quartets(index);
    quartetScore(index) = mean(score(use), 'omitnan');
    quartetError(index) = mean(error(use), 'omitnan');
end
metric = struct();
metric.predictedAngleDeg = predictedAngle;
metric.trialScore = score;
metric.trialAngularErrorDeg = error;
metric.quartetScore = quartetScore;
metric.quartetAngularErrorDeg = quartetError;
metric.score = mean(quartetScore);
metric.scoreSEM = std(quartetScore) / sqrt(numel(quartetScore));
metric.meanAngularErrorDeg = mean(quartetError);
metric.angularErrorSEM = std(quartetError) / sqrt(numel(quartetError));
metric.medianAngularErrorDeg = median(error);
metric.signFlipP = signFlipP(quartetScore, nSignFlip, seed);
end

function comparison = targetDistractorComparison(score, names, labels, ...
        nSignFlip, seed)
nModels = numel(names);
model = strings(nModels, 1);
input = strings(nModels, 1);
difference = nan(nModels, 1);
standardError = nan(nModels, 1);
pValue = nan(nModels, 1);
for index = 1:nModels
    delta = score{index, 1} - score{index, 2};
    model(index) = string(names{index});
    input(index) = string(labels{index});
    difference(index) = mean(delta);
    standardError(index) = std(delta) / sqrt(numel(delta));
    pValue(index) = signFlipP(delta, nSignFlip, seed + index);
end
comparison = table(model, input, difference, standardError, pValue, ...
    'VariableNames', {'Model','Input','TargetMinusDistractorScore', ...
    'DifferenceSEM','SignFlipP'});
end

function comparison = activityMaskComparison(score, decodedNames, ...
        minimumDistanceDeg, nSignFlip, seed)
populationNames = "curve";
for distanceIndex = 1:numel(minimumDistanceDeg)
    populationNames(end + 1, 1) = sprintf('background >=%g deg', ...
        minimumDistanceDeg(distanceIndex)); %#ok<AGROW>
end
activityIndex = [2; (4:2:(3 + 2 * numel(minimumDistanceDeg)))'];
maskIndex = activityIndex + 1;
nRows = 2 * numel(decodedNames);
population = strings(nRows, 1);
decodedObject = strings(nRows, 1);
difference = nan(nRows, 1);
standardError = nan(nRows, 1);
pValue = nan(nRows, 1);
row = 0;
for populationIndex = 1:numel(populationNames)
    for decodedIndex = 1:numel(decodedNames)
        row = row + 1;
        delta = score{activityIndex(populationIndex), decodedIndex} - ...
            score{maskIndex(populationIndex), decodedIndex};
        population(row) = populationNames(populationIndex);
        decodedObject(row) = string(decodedNames{decodedIndex});
        difference(row) = mean(delta);
        standardError(row) = std(delta) / sqrt(numel(delta));
        pValue(row) = signFlipP(delta, nSignFlip, seed + row);
    end
end
comparison = table(population, decodedObject, difference, standardError, ...
    pValue, 'VariableNames', {'Population','DecodedObject', ...
    'ActivityMinusMaskScore','DifferenceSEM','SignFlipP'});
end

function pValue = signFlipP(values, nSamples, seed)
values = values(isfinite(values));
observed = mean(values);
rng(seed, 'twister');
null = nan(nSamples, 1);
for sample = 1:nSamples
    signValue = 2 * (rand(numel(values), 1) >= 0.5) - 1;
    null(sample) = mean(values .* signValue);
end
pValue = (1 + nnz(abs(null) >= abs(observed))) / (nSamples + 1);
end

function label = conditionalLabel(condition, trueLabel, falseLabel)
if condition
    label = trueLabel;
else
    label = falseLabel;
end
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

function quartet = stimulusToQuartet(stimulus)
block = floor((stimulus - 1) / 8);
withinBlock = mod(stimulus - 1, 8) + 1;
quartet = 2 * block + 1 + ...
    (withinBlock >= 3 & withinBlock <= 4 | ...
    withinBlock >= 7 & withinBlock <= 8);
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

function fig = makeFigure(OUT, visibility)
summary = OUT.summary;
comparison = OUT.targetDistractorComparison;
colors = [0.82 0.22 0.12; 0.16 0.43 0.72; 0.55 0.58 0.60];
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [60 80 1680 720]);

subplot(1, 2, 1);
backgroundActivity = 4:2:numel(OUT.modelNames);
backgroundMask = backgroundActivity + 1;
activityModel = [1 2 backgroundActivity];
maskModel = [NaN 3 backgroundMask];
nCategory = numel(activityModel);
values = nan(nCategory, 2);
errors = nan(nCategory, 2);
for category = 1:nCategory
    row = find(summary.Model == string(OUT.modelNames{activityModel(category)}) & ...
        summary.DecodedObject == "target");
    values(category, 1) = summary.AxialScore(row);
    errors(category, 1) = summary.AxialScoreSEM(row);
    if isfinite(maskModel(category))
        row = find(summary.Model == string(OUT.modelNames{maskModel(category)}) & ...
            summary.DecodedObject == "target");
        values(category, 2) = summary.AxialScore(row);
        errors(category, 2) = summary.AxialScoreSEM(row);
    end
end
b = bar(values, 'grouped');
b(1).FaceColor = colors(1, :);
b(2).FaceColor = colors(3, :);
b(1).EdgeColor = 'none';
b(2).EdgeColor = 'none';
hold on;
for series = 1:2
    errorbar(b(series).XEndPoints, values(:, series), errors(:, series), ...
        '.k', 'LineWidth', 1.3, 'CapSize', 9);
end
yline(0, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1);
xLabels = cell(nCategory, 1);
xLabels{1} = 'All responsive';
xLabels{2} = 'Curve RFs';
for distanceIndex = 1:numel(OUT.decodedBackgroundMinEdgeDistanceDeg)
    xLabels{distanceIndex + 2} = sprintf('Background >=%g deg', ...
        OUT.decodedBackgroundMinEdgeDistanceDeg(distanceIndex));
end
set(gca, 'XTick', 1:nCategory, 'XTickLabel', xLabels);
ylabel('Cross-validated axial score');
ylim([0 0.9]);
legend({'V1 activity','Mask only'}, 'Location', 'northoutside', ...
    'Orientation', 'horizontal');
title('Target orientation beyond mask geometry');
formatAxes(gca);

subplot(1, 2, 2);
values = nan(numel(activityModel), 2);
errors = nan(numel(activityModel), 2);
for index = 1:numel(activityModel)
    for decoded = 1:2
        row = find(summary.Model == string(OUT.modelNames{activityModel(index)}) & ...
            summary.DecodedObject == string(OUT.decodedNames{decoded}));
        values(index, decoded) = summary.AxialScore(row);
        errors(index, decoded) = summary.AxialScoreSEM(row);
    end
end
b = bar(values, 'grouped');
for decoded = 1:2
    b(decoded).FaceColor = colors(decoded, :);
    b(decoded).EdgeColor = 'none';
end
hold on;
for decoded = 1:2
    x = b(decoded).XEndPoints;
    errorbar(x, values(:, decoded), errors(:, decoded), '.k', ...
        'LineWidth', 1.3, 'CapSize', 9);
end
yline(0, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1);
set(gca, 'XTickLabel', xLabels);
ylabel('Cross-validated axial score');
ylim([0 0.9]);
legend({'Target orientation','Distractor orientation'}, ...
    'Location', 'northoutside', 'Orientation', 'horizontal');
title('Attended versus unattended capsule');
for index = 1:numel(activityModel)
    row = find(comparison.Model == string(OUT.modelNames{activityModel(index)}));
    y = max(values(index, :) + errors(index, :)) + 0.025;
    text(index, y, sprintf('T-D %.2f, p=%.3g', ...
        comparison.TargetMinusDistractorScore(row), comparison.SignFlipP(row)), ...
        'HorizontalAlignment', 'center', 'FontSize', 10);
end
formatAxes(gca);

sgtitle(sprintf(['V1 decoding of global capsule orientation, %g-%g ms | ' ...
    'background distance from nearest edge | %dx%d-fold CV'], ...
    OUT.responseWindowRequested, ...
    OUT.options.NumRepeats, OUT.options.NumOuterFolds), ...
    'FontWeight', 'bold', 'FontSize', 15);
excluded = find(~OUT.decodableDistance);
if ~isempty(excluded)
    note = strings(numel(excluded), 1);
    for index = 1:numel(excluded)
        row = excluded(index);
        note(index) = sprintf(['>=%g deg not decoded: %d quartets had ' ...
            'at least %d sites'], OUT.backgroundMinEdgeDistanceDeg(row), ...
            OUT.nEligibleQuartetsByDistance(row), ...
            OUT.minimumBackgroundSitesPerQuartet);
    end
    annotation(fig, 'textbox', [0.20 0.005 0.60 0.035], ...
        'String', strjoin(cellstr(note), ' | '), 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'FontSize', 10, ...
        'Color', [0.35 0.35 0.35]);
end
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 12, 'Layer', 'top');
end
