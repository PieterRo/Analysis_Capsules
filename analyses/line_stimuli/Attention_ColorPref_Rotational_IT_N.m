function OUT = Attention_ColorPref_Rotational_IT_N(varargin)
%ATTENTION_COLORPREF_ROTATIONAL_IT_N Color by rotational-attention time course.

p = inputParser;
p.addParameter('DirectionHalfWidthDeg', 30, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 90);
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('InteractionWindowMs', [100 400], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < x(2));
p.addParameter('MinTrialsPerCondition', 1, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('SaveOutput', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
positionFile = fullfile(cfg.resultsDir, ...
    'attention_colorpref_timeseries_IT_RFm_N_d20_early_paired.mat');
rotationFile = fullfile(cfg.matDir, ...
    'Attention_TargetSide_DistanceControl_IT_N.mat');
geometryFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
response3File = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
responseFile = fullfile(cfg.matDir, 'Resp_capsules_N_d20.mat');
requiredFiles = {positionFile, rotationFile, geometryFile, ...
    response3File, responseFile};
for fileIndex = 1:numel(requiredFiles)
    assert(isfile(requiredFiles{fileIndex}), 'Missing %s.', ...
        requiredFiles{fileIndex});
end

positionData = load(positionFile, 'OUT');
rotationData = load(rotationFile, 'OUT');
geometryData = load(geometryFile, 'Tall_IT', 'RFrange');
P = positionData.OUT;
A = rotationData.OUT;
Tall = geometryData.Tall_IT;
globalSites = double(geometryData.RFrange(:));
nSites = numel(globalSites);
localSites = (1:nSites)';
assert(nSites == 256 && isequal(double(A.RFrange(:)), globalSites), ...
    'IT geometry and rotational attention model use different site lists.');
assert(numel(P.siteSelection.pColor) == nSites, ...
    'The positional reference lacks the all-site color selection.');

response3Full = load_capsules_struct_exclusion_aware( ...
    response3File, "N", 'cfg', cfg);
response3 = localizeResponse(response3Full, globalSites);
snr = compute_snr_per_color_sites(response3, Tall, localSites, ...
    'Verbose', false);

responseFull = load_capsules_struct_exclusion_aware( ...
    responseFile, "N", 'cfg', cfg);
response = localizeResponse(responseFull, globalSites);
nStimuli = size(response.meanAct, 2);
nBins = size(response.meanAct, 3);
assert(nStimuli == 384 && size(response.timeWindows, 1) == nBins, ...
    'Expected 384 stimuli in the high-resolution response summary.');
timeCentersMs = mean(double(response.timeWindows), 2);

rotationP = double(A.ctrlPLate(:));
betaCos = reshape(double([A.RegressionLate.betaCos]), [], 1);
betaSin = reshape(double([A.RegressionLate.betaSin]), [], 1);
preferenceDeg = mod(atan2d(betaSin, betaCos), 360);
hasPreference = isfinite(preferenceDeg) & hypot(betaCos, betaSin) > 0;
rotationSignificant = isfinite(rotationP) & rotationP < opt.Alpha & ...
    hasPreference;

colorSignificant = logical(P.siteSelection.isColorSig(:));
prefMetric = double(P.siteSelection.prefMetric(:));
prefIsYellow = prefMetric > 0;
candidate = rotationSignificant & colorSignificant;

[Tall, order] = sortTall(Tall, nStimuli);
assert(isequal(order(:), (1:nStimuli)'), ...
    'Tall_IT was expected to already be in stimulus order.');
[isBackground, isYellow, isPurple, isOverlap] = ...
    geometryMasks(Tall, localSites, nStimuli);
baseMask = ~isBackground & (isYellow | isPurple) & ~isOverlap;

baseline = double(snr.muSpont(localSites));
top = max([double(snr.muYellowEarly(localSites)), ...
    double(snr.muYellowLate(localSites)), ...
    double(snr.muPurpleEarly(localSites)), ...
    double(snr.muPurpleLate(localSites))], [], 2);
scale = top - baseline;
scale(~isfinite(scale) | scale <= 0) = NaN;

quartet = stimulusToQuartet((1:nStimuli)');
thetaA = double(A.QuartetTable.targetDirDeg(:));
classSign = ones(nStimuli, 1);
classSign(mod((1:nStimuli)', 2) == 0) = -1;
thetaStimulus = mod(thetaA(quartet) + 180 * (classSign < 0), 360);

candidateRows = find(candidate);
nCandidates = numel(candidateRows);
tcBestPreferred = nan(nCandidates, nBins);
tcBestOpposite = nan(nCandidates, nBins);
tcWorstPreferred = nan(nCandidates, nBins);
tcWorstOpposite = nan(nCandidates, nBins);
nTrialsByCondition = zeros(nCandidates, 4);
nStimuliByCondition = zeros(nCandidates, 4);

for index = 1:nCandidates
    site = candidateRows(index);
    if isvector(response.nTrials)
        nTrials = double(response.nTrials(:))';
    else
        nTrials = double(response.nTrials(site, :));
    end
    nTrials(~isfinite(nTrials) | nTrials < 0) = 0;

    errorDeg = angleDifference(thetaStimulus, preferenceDeg(site));
    preferredDirection = abs(errorDeg) <= opt.DirectionHalfWidthDeg;
    oppositeDirection = abs(abs(errorDeg) - 180) <= ...
        opt.DirectionHalfWidthDeg;
    if prefIsYellow(site)
        preferredColor = isYellow(site, :)';
        oppositeColor = isPurple(site, :)';
    else
        preferredColor = isPurple(site, :)';
        oppositeColor = isYellow(site, :)';
    end

    validGeometry = baseMask(site, :)';
    masks = {validGeometry & preferredColor & preferredDirection, ...
        validGeometry & preferredColor & oppositeDirection, ...
        validGeometry & oppositeColor & preferredDirection, ...
        validGeometry & oppositeColor & oppositeDirection};
    siteResponse = squeeze(double(response.meanAct(site, :, :)));
    for condition = 1:4
        [timeCourse, nTrialsUsed, nStimuliUsed] = weightedTimeCourse( ...
            siteResponse, nTrials, masks{condition});
        timeCourse = (timeCourse - baseline(site)) / scale(site);
        switch condition
            case 1
                tcBestPreferred(index, :) = timeCourse;
            case 2
                tcBestOpposite(index, :) = timeCourse;
            case 3
                tcWorstPreferred(index, :) = timeCourse;
            case 4
                tcWorstOpposite(index, :) = timeCourse;
        end
        nTrialsByCondition(index, condition) = nTrialsUsed;
        nStimuliByCondition(index, condition) = nStimuliUsed;
    end
end

hasAllFour = all(nTrialsByCondition >= opt.MinTrialsPerCondition, 2) & ...
    all(isfinite([tcBestPreferred, tcBestOpposite, ...
    tcWorstPreferred, tcWorstOpposite]), 2);
includedRows = candidateRows(hasAllFour);
tcBestPreferred = tcBestPreferred(hasAllFour, :);
tcBestOpposite = tcBestOpposite(hasAllFour, :);
tcWorstPreferred = tcWorstPreferred(hasAllFour, :);
tcWorstOpposite = tcWorstOpposite(hasAllFour, :);
nTrialsByCondition = nTrialsByCondition(hasAllFour, :);
nStimuliByCondition = nStimuliByCondition(hasAllFour, :);

meanBestPreferred = mean(tcBestPreferred, 1, 'omitnan');
meanBestOpposite = mean(tcBestOpposite, 1, 'omitnan');
meanWorstPreferred = mean(tcWorstPreferred, 1, 'omitnan');
meanWorstOpposite = mean(tcWorstOpposite, 1, 'omitnan');
semBestPreferred = semAcrossSites(tcBestPreferred);
semBestOpposite = semAcrossSites(tcBestOpposite);
semWorstPreferred = semAcrossSites(tcWorstPreferred);
semWorstOpposite = semAcrossSites(tcWorstOpposite);

effectBest = tcBestPreferred - tcBestOpposite;
effectWorst = tcWorstPreferred - tcWorstOpposite;
interactionBySite = effectBest - effectWorst;
meanEffectBest = mean(effectBest, 1, 'omitnan');
meanEffectWorst = mean(effectWorst, 1, 'omitnan');
meanInteraction = mean(interactionBySite, 1, 'omitnan');
semEffectBest = semAcrossSites(effectBest);
semEffectWorst = semAcrossSites(effectWorst);
semInteraction = semAcrossSites(interactionBySite);

pBin = nan(1, nBins);
for bin = 1:nBins
    values = interactionBySite(:, bin);
    values = values(isfinite(values));
    if numel(values) >= 3
        pBin(bin) = oneSampleP(values);
    end
end
[qBin, significantBin] = fdrBh(pBin, opt.Alpha);
windowMask = timeCentersMs >= opt.InteractionWindowMs(1) & ...
    timeCentersMs <= opt.InteractionWindowMs(2);
windowInteraction = mean(interactionBySite(:, windowMask), 2, 'omitnan');
windowInteraction = windowInteraction(isfinite(windowInteraction));
pWindow = oneSampleP(windowInteraction);

fprintf('IT rotational color x attention analysis\n');
fprintf('  Rotation significant: %d / %d sites (p < %.3f).\n', ...
    nnz(rotationSignificant), nSites, opt.Alpha);
fprintf('  Color significant: %d / %d sites (same early paired selection).\n', ...
    nnz(colorSignificant), nSites);
fprintf('  Intersection: %d; all four conditions: %d.\n', ...
    nCandidates, numel(includedRows));
fprintf(['  Window [%g %g] ms: mean interaction %.6g, median %.6g, ' ...
    'signrank p %.4g; FDR bins %d/%d.\n'], ...
    opt.InteractionWindowMs(1), opt.InteractionWindowMs(2), ...
    mean(windowInteraction, 'omitnan'), median(windowInteraction, 'omitnan'), ...
    pWindow, nnz(significantBin), nBins);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.analysisType = 'rotational attention by RF-center color preference';
OUT.params = opt;
OUT.globalSites = globalSites;
OUT.timeCentersMs = timeCentersMs(:);
OUT.rotationPValue = rotationP;
OUT.rotationPreferenceDeg = preferenceDeg;
OUT.rotationSignificant = rotationSignificant;
OUT.colorSignificant = colorSignificant;
OUT.colorPreferenceMetric = prefMetric;
OUT.prefIsYellow = prefIsYellow;
OUT.candidateRows = candidateRows;
OUT.includedRows = includedRows;
OUT.includedSites = globalSites(includedRows);
OUT.tcBestPreferred = tcBestPreferred;
OUT.tcBestOpposite = tcBestOpposite;
OUT.tcWorstPreferred = tcWorstPreferred;
OUT.tcWorstOpposite = tcWorstOpposite;
OUT.meanBestPreferred = meanBestPreferred;
OUT.meanBestOpposite = meanBestOpposite;
OUT.meanWorstPreferred = meanWorstPreferred;
OUT.meanWorstOpposite = meanWorstOpposite;
OUT.semBestPreferred = semBestPreferred;
OUT.semBestOpposite = semBestOpposite;
OUT.semWorstPreferred = semWorstPreferred;
OUT.semWorstOpposite = semWorstOpposite;
OUT.nTrialsByCondition = nTrialsByCondition;
OUT.nStimuliByCondition = nStimuliByCondition;
OUT.interaction = struct('effectBest', effectBest, ...
    'effectWorst', effectWorst, 'interactionBySite', interactionBySite, ...
    'meanEffectBest', meanEffectBest, 'meanEffectWorst', meanEffectWorst, ...
    'semEffectBest', semEffectBest, 'semEffectWorst', semEffectWorst, ...
    'meanInteraction', meanInteraction, 'semInteraction', semInteraction, ...
    'pBin', pBin, 'qBin', qBin, 'significantBin', significantBin, ...
    'windowMs', opt.InteractionWindowMs, 'windowMask', windowMask(:), ...
    'windowInteractionBySite', windowInteraction, ...
    'meanWindow', mean(windowInteraction, 'omitnan'), ...
    'medianWindow', median(windowInteraction, 'omitnan'), ...
    'pWindow', pWindow);
OUT.rotationDefinition = sprintf(['Preferred: target direction within ' ...
    '+/-%g degrees of the fitted direction; opposite: within +/-%g ' ...
    'degrees of the direction 180 degrees away. Direction significance ' ...
    'is the late direction-given-distance F-test.'], ...
    opt.DirectionHalfWidthDeg, opt.DirectionHalfWidthDeg);
OUT.colorDefinition = ['Exactly the early paired-weighted RF-center color ' ...
    'selection and preference from the canonical positional analysis.'];
OUT.responseDefinition = ['Trial-weighted d20 time courses normalized by ' ...
    '(response - spontaneous mean) / (maximum color response - ' ...
    'spontaneous mean), with the same session exclusions as the canonical ' ...
    'positional analysis.'];
OUT.sourceFiles = requiredFiles;
OUT.resultFile = fullfile(cfg.resultsDir, ...
    'attention_colorpref_timeseries_IT_rotational_N_d20_early_paired.mat');
if opt.SaveOutput
    save(OUT.resultFile, 'OUT', '-v7.3');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function R = localizeResponse(R, globalSites)
R.meanAct = R.meanAct(globalSites, :, :);
R.meanSqAct = R.meanSqAct(globalSites, :, :);
if ismatrix(R.nTrials) && size(R.nTrials, 1) >= max(globalSites)
    R.nTrials = R.nTrials(globalSites, :);
end
end

function [Tall, order] = sortTall(Tall, nStimuli)
stimulus = arrayfun(@(x) x.stimNum, Tall(:));
[stimulus, order] = sort(stimulus(:));
assert(isequal(stimulus, (1:nStimuli)'), ...
    'Tall_IT.stimNum must cover 1:%d.', nStimuli);
Tall = Tall(order);
end

function [isBackground, isYellow, isPurple, isOverlap] = ...
        geometryMasks(Tall, sites, nStimuli)
nSites = numel(sites);
isBackground = false(nSites, nStimuli);
isYellow = false(nSites, nStimuli);
isPurple = false(nSites, nStimuli);
isOverlap = false(nSites, nStimuli);
for stimulus = 1:nStimuli
    T = Tall(stimulus).T;
    assignment = lower(string(T.assignment(sites)));
    color = lower(string(T.center_color(sites)));
    isBackground(:, stimulus) = assignment == "background";
    isYellow(:, stimulus) = contains(color, "yellow");
    isPurple(:, stimulus) = contains(color, "purple");
    if ismember('overlap', T.Properties.VariableNames)
        isOverlap(:, stimulus) = logical(T.overlap(sites));
    end
end
end

function [timeCourse, nTrialsUsed, nStimuliUsed] = weightedTimeCourse( ...
        response, nTrials, mask)
mask = logical(mask(:))' & isfinite(nTrials) & nTrials > 0;
nStimuliUsed = nnz(mask);
nTrialsUsed = sum(nTrials(mask));
timeCourse = nan(1, size(response, 2));
if nTrialsUsed <= 0
    return;
end
weight = nTrials(mask)';
values = response(mask, :);
valid = isfinite(values);
numerator = sum(values .* weight .* valid, 1, 'omitnan');
denominator = sum(weight .* valid, 1, 'omitnan');
use = denominator > 0;
timeCourse(use) = numerator(use) ./ denominator(use);
end

function sem = semAcrossSites(values)
sem = std(values, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(values), 1));
end

function p = oneSampleP(values)
values = values(isfinite(values));
if numel(values) < 3
    p = NaN;
elseif exist('signrank', 'file') == 2
    p = signrank(values, 0, 'alpha', 0.05);
else
    [~, p] = ttest(values, 0, 'Alpha', 0.05);
end
end

function [q, significant] = fdrBh(p, alpha)
shape = size(p);
p = double(p(:));
q = nan(size(p));
significant = false(size(p));
valid = isfinite(p);
[sorted, order] = sort(p(valid));
m = numel(sorted);
if m == 0
    q = reshape(q, shape);
    significant = reshape(significant, shape);
    return;
end
rank = (1:m)';
pass = find(sorted <= rank / m * alpha, 1, 'last');
validIndex = find(valid);
if ~isempty(pass)
    significant(validIndex(order(1:pass))) = true;
end
rawQ = min(1, m ./ rank .* sorted);
adjusted = rawQ;
for index = m-1:-1:1
    adjusted(index) = min(rawQ(index), adjusted(index + 1));
end
q(validIndex(order)) = adjusted;
q = reshape(q, shape);
significant = reshape(significant, shape);
end

function difference = angleDifference(angle, reference)
difference = mod(angle - reference + 180, 360) - 180;
end

function quartet = stimulusToQuartet(stimulus)
block = floor((stimulus - 1) / 8);
withinBlock = mod(stimulus - 1, 8) + 1;
quartet = 2 * block + 1 + ...
    (withinBlock >= 3 & withinBlock <= 4 | ...
    withinBlock >= 7 & withinBlock <= 8);
end
