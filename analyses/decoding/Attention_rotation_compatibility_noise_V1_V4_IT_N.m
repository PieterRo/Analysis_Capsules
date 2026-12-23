function OUT = Attention_rotation_compatibility_noise_V1_V4_IT_N(varargin)
%ATTENTION_ROTATION_COMPATIBILITY_NOISE_V1_V4_IT_N Test RF/IT compatibility.
%
% The lower-area site must have p(T-D)<alpha and its RF center must lie on
% the target or distractor capsule. IT sites must show significant added
% rotational tuning in a weighted nested-model F-test. The dependent value
% is the mean product of standardized window-mean responses for one
% lower-area/IT pair and one stimulus.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('NumPermutations', 1000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 160926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinTrialsPerStimulus', 4, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumBins', 8, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 4 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakePolarFigure', true, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('PolarBins', 8, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 8 && x == floor(x) && ...
    mod(x, 2) == 0 && mod(360, x) == 0);
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('NoiseWindow', 'late', ...
    @(x) any(strcmpi(string(x), ["late" "prestim"])));
p.addParameter('LowerSelection', 'significant', ...
    @(x) any(strcmpi(string(x), ["significant" "nonsignificant"])));
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "decoder"])));
p.addParameter('ReuseSavedResult', false, ...
    @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

noiseWindow = lower(string(opt.NoiseWindow));
lowerSelection = lower(string(opt.LowerSelection));
itSelection = lower(string(opt.ITSelection));
if noiseWindow == "late"
    windowIndex = 2;
    requestedWindow = [300 500];
    stem = 'Attention_rotation_compatibility_noise_V1_V4_IT_300to500ms_N';
else
    windowIndex = 1;
    requestedWindow = [-200 0];
    stem = ['Attention_rotation_compatibility_noise_V1_V4_IT_' ...
        'prestim_minus200to0ms_N'];
end
if lowerSelection == "nonsignificant"
    stem = [stem(1:end-2) '_lowerAttentionNonsignificant_N'];
end
if itSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end

cfg = config();
savedResultFile = fullfile(cfg.resultsDir, [stem '.mat']);
if opt.ReuseSavedResult
    assert(isfile(savedResultFile), 'Missing saved result %s.', savedResultFile);
    saved = load(savedResultFile, 'OUT');
    OUT = saved.OUT;
    OUT.polarFigureFile = fullfile(cfg.resultsDir, [stem '_polar.png']);
    OUT.polarFigurePdf = fullfile(cfg.resultsDir, [stem '_polar.pdf']);
    if opt.MakeFigure
        fig = makeFigure(OUT, opt);
        setFigurePaper(fig);
        print(fig, OUT.figureFile, '-dpng', '-r200');
        print(fig, OUT.figurePdf, '-dpdf', '-painters');
        if ~opt.Visible
            close(fig);
        else
            OUT.figure = fig;
        end
        fprintf('Regenerated %s\nRegenerated %s\n', ...
            OUT.figureFile, OUT.figurePdf);
    end
    if opt.MakePolarFigure
        polarFig = makePolarFigure(OUT, opt);
        setFigurePaper(polarFig, [12.5 6.5]);
        print(polarFig, OUT.polarFigureFile, '-dpng', '-r200');
        print(polarFig, OUT.polarFigurePdf, '-dpdf', '-painters');
        if ~opt.Visible
            close(polarFig);
        else
            OUT.polarFigure = polarFig;
        end
        fprintf('Generated %s\nGenerated %s\n', ...
            OUT.polarFigureFile, OUT.polarFigurePdf);
    end
    return;
end
if itSelection == "functional"
    noiseFilename = 'Trial_noise_coupling_V1_V4_ITfunctional_N.mat';
    functionalSelection = IT_functional_inclusion_N();
else
    noiseFilename = 'Trial_noise_coupling_V1_V4_IT_N.mat';
    functionalSelection = [];
end
noiseData = load(fullfile(cfg.repoRoot, 'results', noiseFilename), 'OUT');
v1AttentionData = load(fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_3bin_timeIdx3.mat'), 'OUT');
v4AttentionData = load(fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_V4_N_3bin_timeIdx3.mat'), 'OUT');
v1Geometry = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'Tall_V1');
v4Geometry = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
responseData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');

C = noiseData.OUT;
D = loadAllSiteITAttentionGeometry(cfg);
assert(isequal(double(C.windowSampled(1, :)), [-200 0]) && ...
    isequal(double(C.windowSampled(2, :)), [300 499]), ...
    'The saved trial responses do not contain the expected windows.');
assert(numel(C.stimulus) == size(C.stimulusResidual, 2), ...
    'Trial stimulus labels and residuals are misaligned.');
assert(all(double(D.responseWindowSampled) == [300 499]), ...
    'The IT tuning model does not use the 300-500 ms window.');

rotation = fitITRotationSignificance(responseData.R, D);
rotation.significant = rotation.pValue < opt.Alpha & ...
    isfinite(rotation.preferenceDeg);
rotation.significantFDR = benjaminiHochberg(rotation.pValue, opt.Alpha);

[inNoiseData, itPosition] = ismember(double(D.siteIndexGlobal(:)), ...
    double(C.globalSites(:)));
if isempty(functionalSelection)
    oldDecoder = load(fullfile(cfg.resultsDir, ...
        ['Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat']), 'OUT');
    inFunctionalSelection = ismember(double(D.siteIndexGlobal(:)), ...
        double(oldDecoder.OUT.IT.siteIndexGlobal(:)));
else
    [inFunctionalList, functionalPosition] = ismember( ...
        double(D.siteIndexGlobal(:)), functionalSelection.siteIndexGlobal);
    inFunctionalSelection = false(size(rotation.significant));
    inFunctionalSelection(inFunctionalList) = ...
        functionalSelection.included(functionalPosition(inFunctionalList));
end
useIT = rotation.significant & inNoiseData & inFunctionalSelection;
assert(any(useIT), 'No significant rotational IT sites occur in the noise dataset.');
itRows = itPosition(useIT);
itSites = double(D.siteIndexGlobal(useIT));
itPreference = rotation.preferenceDeg(useIT);

v1 = selectLowerArea(C, 1, v1AttentionData.OUT, ...
    v1Geometry.Tall_V1, opt.Alpha, lowerSelection);
v4 = selectLowerArea(C, 2, v4AttentionData.OUT, ...
    v4Geometry.Tall_V4, opt.Alpha, lowerSelection);
assert(~isempty(v1.rows) && ~isempty(v4.rows), ...
    'No significant lower-area attention sites survived the common site list.');

if noiseWindow == "late"
    noiseResidual = double(C.stimulusResidual(:, :, windowIndex));
    noiseSD = double(C.siteResidualSD(:, windowIndex));
    residualizationText = ['exact-stimulus mean subtracted separately ' ...
        'for each site'];
else
    prestimResponse = double(C.windowMeanResponse(:, :, windowIndex));
    noiseResidual = prestimResponse - mean(prestimResponse, 2);
    noiseSD = std(noiseResidual, 0, 2);
    residualizationText = ['one common prestimulus mean across all ' ...
        'trials subtracted separately for each site'];
end
assert(all(isfinite(noiseResidual(:))), ...
    'A selected noise residual is invalid.');
assert(all(isfinite(noiseSD) & noiseSD > 0), ...
    'A selected residual standard deviation is invalid.');
zResidual = noiseResidual ./ noiseSD;
thetaA = double(D.targetDirectionDegByQuartet(:));

fprintf(['Compatibility analysis (%s): %d significant IT rotation sites ' ...
    '(p<%.3f; %d FDR-significant; IT selection %s).\n'], char(noiseWindow), ...
    nnz(useIT), opt.Alpha, nnz(rotation.significantFDR & inNoiseData & ...
        inFunctionalSelection), char(itSelection));
fprintf('  Lower-area selection %s: V1 %d sites; V4 %d.\n', ...
    char(lowerSelection), numel(v1.rows), numel(v4.rows));

areaInput = {v1, v4};
areaNames = {'V1', 'V4'};
areaResult = repmat(struct(), 2, 1);
for area = 1:2
    fprintf('Building %s-IT stimulus-level residual products.\n', ...
        areaNames{area});
    condition = buildConditionTable(zResidual, double(C.stimulus(:)), ...
        areaInput{area}, itRows, itSites, itPreference, thetaA, ...
        opt.MinTrialsPerStimulus);
    fit = fitCompatibility(condition);
    permutation = permutationTest(condition, itPreference, fit, opt);

    areaResult(area).name = areaNames{area};
    areaResult(area).lowerSites = areaInput{area}.globalSites;
    areaResult(area).itSites = itSites;
    areaResult(area).condition = condition;
    areaResult(area).fit = fit;
    areaResult(area).permutation = permutation;
    fprintf(['  %s-IT: %d pairs, %d pair-stimulus observations; ' ...
        'compatibility beta %.5f, permutation p %.4g.\n'], ...
        areaNames{area}, condition.nPairs, height(condition.data), ...
        fit.beta(3), permutation.compatibilityP);
    fprintf(['    RF on T slope %.5f (p %.4g); RF on D slope %.5f ' ...
        '(p %.4g).\n'], fit.targetSlope, permutation.targetSlopeP, ...
        fit.distractorSlope, permutation.distractorSlopeP);
end

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.noiseWindow = char(noiseWindow);
OUT.lowerSelection = char(lowerSelection);
OUT.ITSelection = char(itSelection);
if ~isempty(functionalSelection)
    OUT.ITFunctionalSelection = functionalSelection;
end
OUT.responseWindow = requestedWindow;
OUT.responseWindowSampled = double(C.windowSampled(windowIndex, :));
OUT.alpha = opt.Alpha;
OUT.ITRotation = rotation;
OUT.selectedITSites = itSites;
OUT.selectedITPreferenceDeg = itPreference;
OUT.area = areaResult;
OUT.options = opt;
OUT.compatibilityDefinition = ['cos(target-direction minus IT-preferred-' ...
    'direction) multiplied by +1 for a lower-area RF on target and -1 ' ...
    'for an RF on distractor.'];
OUT.noiseDefinition = sprintf(['Per-stimulus mean product of standardized ' ...
    '%s responses after %s and division by the residual SD over the ' ...
    'common trial set.'], formatWindowLabel(requestedWindow), ...
    residualizationText);
OUT.figureResidualizationText = residualizationText;
OUT.modelDefinition = ['Weighted pair-fixed-effect regression containing ' ...
    'RF role, IT directional alignment, and their interaction. Random ' ...
    'IT preference rotations provide two-sided permutation p-values.'];
if lowerSelection == "significant"
    lowerDefinition = sprintf(['V1/V4 p(T-D)<%.3f with positive T-D ' ...
        'effect'], opt.Alpha);
else
    lowerDefinition = sprintf('V1/V4 p(T-D)>=%.3f', opt.Alpha);
end
if isempty(functionalSelection)
    itDefinition = 'decoder visual-response selection';
else
    itDefinition = ['functional selection (visual OR attention OR color; ' ...
        'triple-null excluded)'];
end
OUT.selectionDefinition = sprintf(['%s; IT %s, followed by added rotation ' ...
    'F-test p<%.3f, uncorrected.'], lowerDefinition, itDefinition, opt.Alpha);

summary = makeSummaryTable(areaResult);
OUT.summary = summary;
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
OUT.polarFigureFile = fullfile(cfg.resultsDir, [stem '_polar.png']);
OUT.polarFigurePdf = fullfile(cfg.resultsDir, [stem '_polar.pdf']);

fig = [];
polarFig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, opt);
end
if opt.MakePolarFigure
    polarFig = makePolarFigure(OUT, opt);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    if ~isempty(fig)
        setFigurePaper(fig);
        print(fig, OUT.figureFile, '-dpng', '-r200');
        print(fig, OUT.figurePdf, '-dpdf', '-painters');
    end
    fprintf('Saved %s\nSaved %s\n', OUT.resultFile, OUT.summaryFile);
    if ~isempty(fig)
        fprintf('Saved %s\nSaved %s\n', OUT.figureFile, OUT.figurePdf);
    end
    if ~isempty(polarFig)
        setFigurePaper(polarFig, [12.5 6.5]);
        print(polarFig, OUT.polarFigureFile, '-dpng', '-r200');
        print(polarFig, OUT.polarFigurePdf, '-dpdf', '-painters');
        fprintf('Saved %s\nSaved %s\n', ...
            OUT.polarFigureFile, OUT.polarFigurePdf);
    end
end
if ~isempty(fig) && ~opt.Visible
    close(fig);
elseif ~isempty(fig)
    OUT.figure = fig;
end
if ~isempty(polarFig) && ~opt.Visible
    close(polarFig);
elseif ~isempty(polarFig)
    OUT.polarFigure = polarFig;
end
end

function A = selectLowerArea(C, areaIndex, attention, Tall, alpha, selection)
positions = double(C.areaPosition{areaIndex}(:));
globalSites = double(C.areaSites{areaIndex}(:));
assert(isequal(double(C.globalSites(positions)), globalSites), ...
    'Area site positions are misaligned.');
if areaIndex == 1
    localSites = globalSites;
else
    localSites = globalSites - 512;
end
pValue = double(attention.pValueTD(localSites));
dprime = double(attention.dprime(localSites));
if selection == "significant"
    selected = isfinite(pValue) & pValue < alpha & ...
        isfinite(dprime) & dprime > 0;
else
    selected = isfinite(pValue) & pValue >= alpha & isfinite(dprime);
end
A = struct();
A.rows = positions(selected);
A.globalSites = globalSites(selected);
A.localSites = localSites(selected);
A.pValue = pValue(selected);
A.dprime = dprime(selected);
A.role = buildRoleMatrix(Tall, A.localSites);
end

function role = buildRoleMatrix(Tall, localSites)
nSites = numel(localSites);
role = zeros(nSites, 384, 'int8');
for stim = 1:384
    T = Tall(stim).T;
    assignment = string(T.assignment(localSites));
    overlap = false(nSites, 1);
    if ismember('overlap', T.Properties.VariableNames)
        overlap = logical(T.overlap(localSites));
    end
    role(assignment == "target" & ~overlap, stim) = 1;
    role(assignment == "distractor" & ~overlap, stim) = -1;
end
end

function R = fitITRotationSignificance(response, D)
sites = double(D.siteIndexGlobal(:));
nSites = numel(sites);
nQuartets = 96;
window = find(all(abs(double(response.timeWindows) - [300 500]) < 1e-9, 2), 1);
assert(~isempty(window), 'The 300-500 ms response window is absent.');
mu = reshape(double(response.meanAct(sites, :, window)), nSites, 384);
meanSq = reshape(double(response.meanSqAct(sites, :, window)), nSites, 384);
nTrialsAll = double(response.nTrials);
theta = double(D.targetDirectionDegByQuartet(:));
direction = [cosd(theta), sind(theta)];
proximity = double(D.proximityAdvantageBySiteQuartet);

pValue = nan(nSites, 1);
fStat = nan(nSites, 1);
partialR2 = nan(nSites, 1);
coefficient = nan(nSites, 2);
nQuartetsUsed = zeros(nSites, 1);
for site = 1:nSites
    if isvector(nTrialsAll)
        nTrials = double(nTrialsAll(:))';
    else
        nTrials = double(nTrialsAll(sites(site), :));
    end
    variance = max(meanSq(site, :) - mu(site, :).^2, 0);
    varianceOfMean = nan(1, 384);
    validStim = nTrials > 1 & isfinite(variance);
    varianceOfMean(validStim) = variance(validStim) ./ ...
        (nTrials(validStim) - 1);
    y = nan(nQuartets, 1);
    yVariance = nan(nQuartets, 1);
    for quartet = 1:nQuartets
        members = quartetMembers(quartet);
        pairA = members([1 3]);
        pairB = members([2 4]);
        y(quartet) = mean(mu(site, pairA)) - mean(mu(site, pairB));
        yVariance(quartet) = 0.25 * sum(varianceOfMean(members));
    end

    prox = proximity(site, :)';
    hasProximity = logical(D.hasRFcenter(site)) & any(isfinite(prox));
    if hasProximity
        prox = standardizeFinite(prox);
        reduced = [ones(nQuartets, 1), prox];
        full = [reduced, direction];
    else
        reduced = ones(nQuartets, 1);
        full = [reduced, direction];
    end
    valid = isfinite(y) & isfinite(yVariance) & yVariance >= 0 & ...
        all(isfinite(full), 2);
    nQuartetsUsed(site) = nnz(valid);
    if nnz(valid) <= size(full, 2)
        continue;
    end
    positiveVariance = yVariance(valid & yVariance > 0);
    if isempty(positiveVariance)
        varianceFloor = 1e-6;
    else
        varianceFloor = max(median(positiveVariance) * 1e-3, 1e-6);
    end
    weight = 1 ./ max(yVariance(valid), varianceFloor);
    fit = nestedWeightedFit(y(valid), weight, reduced(valid, :), ...
        full(valid, :), 2);
    pValue(site) = fit.pValue;
    fStat(site) = fit.fStat;
    partialR2(site) = fit.partialR2;
    coefficient(site, :) = fit.fullCoefficient(end-1:end)';
end

preference = nan(nSites, 1);
validCoefficient = all(isfinite(coefficient), 2) & ...
    hypot(coefficient(:, 1), coefficient(:, 2)) > 0;
preference(validCoefficient) = mod(atan2d( ...
    coefficient(validCoefficient, 2), ...
    coefficient(validCoefficient, 1)), 360);

R = struct();
R.siteIndexGlobal = sites;
R.pValue = pValue;
R.fStat = fStat;
R.partialRSquared = partialR2;
R.preferenceDeg = preference;
R.directionCoefficient = coefficient;
R.nQuartets = nQuartetsUsed;
R.testDefinition = ['Weighted nested-model F-test for adding cosine and ' ...
    'sine target-direction terms beyond intercept and nearest-curve ' ...
    'proximity when an RF center is available.'];
end

function D = loadAllSiteITAttentionGeometry(cfg)
source = load(fullfile(cfg.matDir, ...
    'Attention_TargetSide_DistanceControl_IT_N.mat'), 'OUT');
source = source.OUT;
D = struct();
D.siteIndexGlobal = double(source.RFrange(:));
D.targetDirectionDegByQuartet = ...
    double(source.QuartetTable.targetDirDeg(:));
D.proximityAdvantageBySiteQuartet = double(source.targetAdvPx);
D.hasRFcenter = any(isfinite(D.proximityAdvantageBySiteQuartet), 2);
D.responseWindowSampled = [300 499];
assert(numel(D.siteIndexGlobal) == 256 && ...
    isequal(size(D.proximityAdvantageBySiteQuartet), [256 96]) && ...
    numel(D.targetDirectionDegByQuartet) == 96, ...
    'The all-site IT attention geometry has unexpected dimensions.');
end

function fit = nestedWeightedFit(y, weight, reduced, full, addedDF)
sqrtWeight = sqrt(weight);
betaReduced = (reduced .* sqrtWeight) \ (y .* sqrtWeight);
betaFull = (full .* sqrtWeight) \ (y .* sqrtWeight);
resReduced = y - reduced * betaReduced;
resFull = y - full * betaFull;
rssReduced = sum(weight .* resReduced.^2);
rssFull = sum(weight .* resFull.^2);
dfError = numel(y) - size(full, 2);
improvement = max(0, rssReduced - rssFull);
if dfError > 0 && rssFull > 0
    fStat = (improvement / addedDF) / (rssFull / dfError);
    pValue = 1 - fcdf(fStat, addedDF, dfError);
else
    fStat = NaN;
    pValue = NaN;
end
fit = struct('fullCoefficient', betaFull, 'fStat', fStat, ...
    'pValue', pValue, 'partialR2', improvement / rssReduced);
end

function x = standardizeFinite(x)
valid = isfinite(x);
scale = std(x(valid), 0);
if ~(isfinite(scale) && scale > 0)
    x(:) = NaN;
else
    x(valid) = (x(valid) - mean(x(valid))) ./ scale;
end
end

function C = buildConditionTable(zResidual, trialStimulus, lower, itRows, ...
        itSites, preference, thetaA, minTrials)
nLower = numel(lower.rows);
nIT = numel(itRows);
nStimuli = 384;
stimulusTrials = cell(nStimuli, 1);
for stim = 1:nStimuli
    stimulusTrials{stim} = find(trialStimulus == stim);
end
classSign = ones(nStimuli, 1);
classSign(mod((1:nStimuli)', 2) == 0) = -1;
quartet = stimulusToQuartet((1:nStimuli)');
thetaStimulus = mod(thetaA(quartet) + 180 * (classSign < 0), 360);
alignment = cosd(thetaStimulus - preference(:)');

nMax = nIT * nnz(lower.role ~= 0);
pairID = zeros(nMax, 1);
lowerSite = zeros(nMax, 1);
itSite = zeros(nMax, 1);
itIndex = zeros(nMax, 1);
stimulus = zeros(nMax, 1);
quartetValue = zeros(nMax, 1);
thetaDeg = zeros(nMax, 1);
rfRole = zeros(nMax, 1);
itAlignment = zeros(nMax, 1);
compatibility = zeros(nMax, 1);
residualProduct = zeros(nMax, 1);
nTrials = zeros(nMax, 1);
last = 0;

for stim = 1:nStimuli
    trials = stimulusTrials{stim};
    if numel(trials) < minTrials
        continue;
    end
    useLower = find(lower.role(:, stim) ~= 0);
    if isempty(useLower)
        continue;
    end
    crossProduct = zResidual(lower.rows(useLower), trials) * ...
        zResidual(itRows, trials)' / numel(trials);
    nBlock = numel(useLower) * nIT;
    rows = last + (1:nBlock);
    pairMatrix = useLower(:) + (0:nIT-1) * nLower;
    lowerMatrix = repmat(lower.globalSites(useLower), 1, nIT);
    itMatrix = repmat(itSites(:)', numel(useLower), 1);
    itIndexMatrix = repmat(1:nIT, numel(useLower), 1);
    roleMatrix = repmat(double(lower.role(useLower, stim)), 1, nIT);
    alignMatrix = repmat(alignment(stim, :), numel(useLower), 1);

    pairID(rows) = pairMatrix(:);
    lowerSite(rows) = lowerMatrix(:);
    itSite(rows) = itMatrix(:);
    itIndex(rows) = itIndexMatrix(:);
    stimulus(rows) = stim;
    quartetValue(rows) = quartet(stim);
    thetaDeg(rows) = thetaStimulus(stim);
    rfRole(rows) = roleMatrix(:);
    itAlignment(rows) = alignMatrix(:);
    compatibility(rows) = roleMatrix(:) .* alignMatrix(:);
    residualProduct(rows) = crossProduct(:);
    nTrials(rows) = numel(trials);
    last = rows(end);
end

names = {'pairID','lowerSite','itSite','itIndex','stimulus','quartet', ...
    'thetaDeg','rfRole','itAlignment','compatibility', ...
    'residualProduct','nTrials'};
values = {pairID, lowerSite, itSite, itIndex, stimulus, quartetValue, ...
    thetaDeg, rfRole, itAlignment, compatibility, residualProduct, nTrials};
for k = 1:numel(values)
    values{k} = values{k}(1:last);
end
T = table(values{:}, 'VariableNames', names);
C = struct();
C.data = T;
C.nLowerSites = nLower;
C.nITSites = nIT;
C.nPairs = numel(unique(T.pairID));
C.nStimuli = numel(unique(T.stimulus));
C.lowerSites = lower.globalSites;
C.itSites = itSites;
C.preferenceDeg = preference;
end

function F = fitCompatibility(condition)
T = condition.data;
y = double(T.residualProduct);
X = [double(T.rfRole), double(T.itAlignment), double(T.compatibility)];
w = double(T.nTrials);
pair = double(T.pairID);
[yc, Xc] = withinPairCenter(y, X, w, pair);
beta = weightedRegression(Xc, yc, w);

Z = Xc(:, 1:2);
yPartial = yc - Z * weightedRegression(Z, yc, w);
xPartial = Xc(:, 3) - Z * weightedRegression(Z, Xc(:, 3), w);
partialSlope = weightedRegression(xPartial, yPartial, w);
assert(abs(partialSlope - beta(3)) < 1e-10, ...
    'Partial-regression and full-model compatibility slopes differ.');

[targetSlope, targetPlot] = roleSlope(T, 1);
[distractorSlope, distractorPlot] = roleSlope(T, -1);
pairBeta = nan(condition.nPairs, 3);
for id = 1:condition.nPairs
    use = pair == id;
    if nnz(use) > 6 && rank(Xc(use, :)) == 3
        pairBeta(id, :) = weightedRegression( ...
            Xc(use, :), yc(use), w(use))';
    end
end

F = struct();
F.betaNames = {'RFRole','ITAlignment','Compatibility'};
F.beta = beta;
F.pairBeta = pairBeta;
F.targetSlope = targetSlope;
F.distractorSlope = distractorSlope;
F.partialCompatibilityX = xPartial;
F.partialCompatibilityY = yPartial;
F.pairID = pair;
F.weights = w;
F.targetPlot = targetPlot;
F.distractorPlot = distractorPlot;
end

function [slope, plotData] = roleSlope(T, roleValue)
use = double(T.rfRole) == roleValue;
y = double(T.residualProduct(use));
x = double(T.itAlignment(use));
w = double(T.nTrials(use));
pair = double(T.pairID(use));
[yc, xc] = withinPairCenter(y, x, w, pair);
slope = weightedRegression(xc, yc, w);
plotData = struct('x', xc, 'y', yc, 'pairID', pair, 'weights', w);
end

function [yc, Xc] = withinPairCenter(y, X, w, pair)
nPair = max(pair);
sumWeight = accumarray(pair, w, [nPair 1], @sum, 0);
meanY = accumarray(pair, w .* y, [nPair 1], @sum, 0) ./ sumWeight;
yc = y - meanY(pair);
Xc = nan(size(X));
for column = 1:size(X, 2)
    meanX = accumarray(pair, w .* X(:, column), ...
        [nPair 1], @sum, 0) ./ sumWeight;
    Xc(:, column) = X(:, column) - meanX(pair);
end
end

function beta = weightedRegression(X, y, w)
sqrtWeight = sqrt(w(:));
beta = (X .* sqrtWeight) \ (y .* sqrtWeight);
end

function P = permutationTest(condition, preference, observed, opt)
T = condition.data;
nPerm = opt.NumPermutations;
nullCompatibility = nan(nPerm, 1);
nullTarget = nan(nPerm, 1);
nullDistractor = nan(nPerm, 1);
oldState = rng;
cleanup = onCleanup(@() rng(oldState));
rng(opt.RandomSeed, 'twister');
timer = tic;
lastReport = 0;
fprintf('  Running %d random IT-preference rotations.\n', nPerm);
for permutation = 1:nPerm
    shiftedPreference = preference(:) + 360 * rand(numel(preference), 1);
    alignment = cosd(double(T.thetaDeg) - ...
        shiftedPreference(double(T.itIndex)));
    role = double(T.rfRole);
    X = [role, alignment, role .* alignment];
    y = double(T.residualProduct);
    w = double(T.nTrials);
    pair = double(T.pairID);
    [yc, Xc] = withinPairCenter(y, X, w, pair);
    beta = weightedRegression(Xc, yc, w);
    nullCompatibility(permutation) = beta(3);
    nullTarget(permutation) = permutationRoleSlope(T, alignment, 1);
    nullDistractor(permutation) = permutationRoleSlope(T, alignment, -1);

    elapsed = toc(timer);
    if elapsed - lastReport >= 30 || permutation == nPerm
        eta = elapsed * (nPerm / permutation - 1);
        fprintf('    permutations %d/%d; elapsed %.0f s, ETA %.0f s.\n', ...
            permutation, nPerm, elapsed, eta);
        lastReport = elapsed;
    end
end
P = struct();
P.compatibilityNull = nullCompatibility;
P.targetSlopeNull = nullTarget;
P.distractorSlopeNull = nullDistractor;
P.compatibilityP = permutationP(observed.beta(3), nullCompatibility);
P.targetSlopeP = permutationP(observed.targetSlope, nullTarget);
P.distractorSlopeP = permutationP(observed.distractorSlope, nullDistractor);
P.nullDefinition = ['Each permutation independently rotates every selected ' ...
    'IT site''s preferred direction by a uniform random angle while ' ...
    'preserving responses, RF roles, trials, and site-pair structure.'];
end

function slope = permutationRoleSlope(T, alignment, roleValue)
use = double(T.rfRole) == roleValue;
y = double(T.residualProduct(use));
x = alignment(use);
w = double(T.nTrials(use));
pair = double(T.pairID(use));
[yc, xc] = withinPairCenter(y, x, w, pair);
slope = weightedRegression(xc, yc, w);
end

function pValue = permutationP(observed, null)
pValue = (1 + nnz(abs(null) >= abs(observed))) / (numel(null) + 1);
end

function T = makeSummaryTable(area)
Area = string({area.name})';
NLowerSites = arrayfun(@(x) numel(x.lowerSites), area);
NITSites = arrayfun(@(x) numel(x.itSites), area);
NSitePairs = arrayfun(@(x) x.condition.nPairs, area);
NPairStimulusObservations = arrayfun(@(x) height(x.condition.data), area);
CompatibilityBeta = arrayfun(@(x) x.fit.beta(3), area);
CompatibilityPermutationP = arrayfun(@(x) x.permutation.compatibilityP, area);
RFOnTargetSlope = arrayfun(@(x) x.fit.targetSlope, area);
RFOnTargetPermutationP = arrayfun(@(x) x.permutation.targetSlopeP, area);
RFOnDistractorSlope = arrayfun(@(x) x.fit.distractorSlope, area);
RFOnDistractorPermutationP = arrayfun(@(x) x.permutation.distractorSlopeP, area);
T = table(Area, NLowerSites, NITSites, NSitePairs, ...
    NPairStimulusObservations, CompatibilityBeta, ...
    CompatibilityPermutationP, RFOnTargetSlope, ...
    RFOnTargetPermutationP, RFOnDistractorSlope, ...
    RFOnDistractorPermutationP);
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
windowText = formatWindowLabel(OUT.responseWindow);
lowerText = lowerSelectionLabel(OUT);
fig = figure('Color', 'w', 'Position', [80 80 1320 850], ...
    'Visible', visibility);
colors = [0.78 0.26 0.14; 0.22 0.48 0.72];
for area = 1:2
    result = OUT.area(area);
    axCompatibility = subplot(2, 2, 2 * area - 1);
    drawBinned(axCompatibility, result.fit.partialCompatibilityX, ...
        result.fit.partialCompatibilityY, result.fit.pairID, ...
        opt.NumBins, colors(1, :));
    hold(axCompatibility, 'on');
    xFit = xlim(axCompatibility);
    plot(axCompatibility, xFit, result.fit.beta(3) * xFit, '-', ...
        'Color', [0.13 0.17 0.18], 'LineWidth', 2.2);
    xline(axCompatibility, 0, ':', 'Color', [0.55 0.57 0.58]);
    yline(axCompatibility, 0, ':', 'Color', [0.55 0.57 0.58]);
    xlabel(axCompatibility, 'Compatibility (partial residual)');
    ylabel(axCompatibility, 'Noise-product residual');
    title(axCompatibility, sprintf(['%s-IT pooled compatibility\n' ...
        'beta = %.4f, permutation p = %.3g'], result.name, ...
        result.fit.beta(3), result.permutation.compatibilityP));
    formatAxes(axCompatibility);

    axRole = subplot(2, 2, 2 * area);
    hold(axRole, 'on');
    hTarget = drawBinned(axRole, result.fit.targetPlot.x, ...
        result.fit.targetPlot.y, result.fit.targetPlot.pairID, ...
        opt.NumBins, colors(1, :));
    hDistractor = drawBinned(axRole, result.fit.distractorPlot.x, ...
        result.fit.distractorPlot.y, result.fit.distractorPlot.pairID, ...
        opt.NumBins, colors(2, :));
    xline(axRole, 0, ':', 'Color', [0.55 0.57 0.58], ...
        'HandleVisibility', 'off');
    yline(axRole, 0, ':', 'Color', [0.55 0.57 0.58], ...
        'HandleVisibility', 'off');
    xlabel(axRole, ...
        'IT antipreferred \leftarrow alignment \rightarrow IT preferred');
    ylabel(axRole, 'Pair-centred residual product');
    title(axRole, sprintf(['%s-IT split by RF role\n' ...
        'T slope %.4f (p=%.3g), D slope %.4f (p=%.3g)'], ...
        result.name, result.fit.targetSlope, ...
        result.permutation.targetSlopeP, result.fit.distractorSlope, ...
        result.permutation.distractorSlopeP));
    legend(axRole, [hTarget hDistractor], {'RF on target','RF on distractor'}, ...
        'Location', 'best', 'Box', 'off');
    formatAxes(axRole);
end
sgtitle(sprintf(['Attention-geometry compatibility of noise coupling | ' ...
    '%d significant rotational IT sites | %s | %s'], ...
    numel(OUT.selectedITSites), windowText, lowerText), ...
    'FontWeight', 'bold');
residualizationText = figureResidualizationText(OUT);
annotation(fig, 'textbox', [0.08 0.005 0.84 0.045], ...
    'String', sprintf(['Points are equal-pair binned means +/- SEM; %s. ' ...
    'P-values randomly rotate each IT preferred direction.'], ...
    residualizationText), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11, 'Color', [0.28 0.30 0.31]);
end

function fig = makePolarFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
windowText = formatWindowLabel(OUT.responseWindow);
lowerText = lowerSelectionLabel(OUT);
summary = cell(2, 2);
allLimits = [];
for area = 1:2
    plotData = {OUT.area(area).fit.targetPlot, ...
        OUT.area(area).fit.distractorPlot};
    for roleIndex = 1:2
        summary{area, roleIndex} = polarRoleSummary( ...
            plotData{roleIndex}, opt.NumBins);
        allLimits = [allLimits; ...
            summary{area, roleIndex}.average(:) - ...
            summary{area, roleIndex}.sem(:); ...
            summary{area, roleIndex}.average(:) + ...
            summary{area, roleIndex}.sem(:)]; %#ok<AGROW>
    end
end
maxAbs = max(abs(allLimits), [], 'omitnan');
if ~(isfinite(maxAbs) && maxAbs > 0)
    maxAbs = 0.05;
end
zeroRadius = 1.12 * maxAbs;
rLimits = [0, zeroRadius + 1.12 * maxAbs];
colors = [0.82 0.25 0.12; 0.20 0.48 0.76];

fig = figure('Color', 'w', 'Position', [80 100 1260 650], ...
    'Visible', visibility);
positions = [0.06 0.17 0.40 0.61; 0.55 0.17 0.40 0.61];
thetaCircle = deg2rad((0:360)');
for area = 1:2
    ax = polaraxes('Parent', fig, 'Position', positions(area, :));
    hold(ax, 'on');
    polarplot(ax, thetaCircle, zeroRadius * ones(size(thetaCircle)), ':', ...
        'Color', [0.42 0.44 0.45], 'LineWidth', 1.5, ...
        'HandleVisibility', 'off');
    handles = gobjects(2, 1);
    for roleIndex = 1:2
        S = summary{area, roleIndex};
        theta = linspace(pi, 0, numel(S.center))';
        radius = zeroRadius + S.average(:);
        handles(roleIndex) = polarplot(ax, theta, radius, 'o-', ...
            'Color', colors(roleIndex, :), ...
            'MarkerFaceColor', colors(roleIndex, :), ...
            'MarkerEdgeColor', 'w', 'MarkerSize', 6, 'LineWidth', 2.3);
        if roleIndex == 1
            polarplot(ax, 2 * pi - theta, radius, '-', ...
                'Color', colors(roleIndex, :), 'LineWidth', 2.3, ...
                'HandleVisibility', 'off');
            interior = abs(sin(theta)) > 1e-10;
            polarplot(ax, 2 * pi - theta(interior), radius(interior), 'o', ...
                'LineStyle', 'none', 'Color', colors(roleIndex, :), ...
                'MarkerFaceColor', colors(roleIndex, :), ...
                'MarkerEdgeColor', 'w', 'MarkerSize', 6, ...
                'HandleVisibility', 'off');
        else
            polarplot(ax, 2 * pi - theta, radius, 'o-', ...
                'Color', colors(roleIndex, :), ...
                'MarkerFaceColor', colors(roleIndex, :), ...
                'MarkerEdgeColor', 'w', 'MarkerSize', 6, ...
                'LineWidth', 2.3, 'HandleVisibility', 'off');
        end
        for bin = 1:numel(S.center)
            polarplot(ax, [theta(bin) theta(bin)], ...
                zeroRadius + S.average(bin) + [-S.sem(bin) S.sem(bin)], ...
                '-', 'Color', colors(roleIndex, :), 'LineWidth', 1.2, ...
                'HandleVisibility', 'off');
            isRedEndpoint = roleIndex == 1 && ...
                abs(sin(theta(bin))) <= 1e-10;
            if ~isRedEndpoint
                polarplot(ax, 2 * pi - [theta(bin) theta(bin)], ...
                    zeroRadius + S.average(bin) + ...
                    [-S.sem(bin) S.sem(bin)], '-', ...
                    'Color', colors(roleIndex, :), 'LineWidth', 1.2, ...
                    'HandleVisibility', 'off');
            end
        end
    end
    ax.ThetaZeroLocation = 'right';
    ax.ThetaDir = 'counterclockwise';
    ax.ThetaTick = [0 90 180 270];
    ax.ThetaTickLabel = {'preferred','middle','antipreferred','middle'};
    ax.RLim = rLimits;
    ax.RTick = zeroRadius + [-maxAbs 0 maxAbs];
    ax.RTickLabel = {sprintf('%.3f', -maxAbs), 'zero', ...
        sprintf('+%.3f', maxAbs)};
    ax.RAxisLocation = 135;
    ax.GridAlpha = 0.22;
    ax.FontSize = 12;
    title(ax, sprintf(['%s-IT | line-plot alignment bins, mirrored\n' ...
        'outside zero circle = positive residual coupling'], ...
        OUT.area(area).name), 'FontSize', 15, 'FontWeight', 'bold');
    legend(ax, handles, {'RF on target','RF on distractor'}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal', ...
        'Box', 'off');
end
annotation(fig, 'textbox', [0.10 0.945 0.80 0.04], ...
    'String', sprintf('%s noise coupling | %s', windowText, lowerText), ...
    'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 19, ...
    'FontWeight', 'bold', 'Color', [0.10 0.12 0.13]);
annotation(fig, 'textbox', [0.09 0.015 0.82 0.055], ...
    'String', ['Each point is one of the eight bins from the line plot, ' ...
    'computed once and mirrored only for display. Whiskers = SEM across ' ...
    'site pairs; the mirrored half is not counted as additional data.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11, 'Color', [0.28 0.30 0.31]);
end

function S = polarRoleSummary(plotData, nBins)
S = binnedPairSummary(plotData.x, plotData.y, plotData.pairID, nBins);
end

function text = formatWindowLabel(window)
text = sprintf('%g to %g ms', window(1), window(2));
end

function text = figureResidualizationText(OUT)
if isfield(OUT, 'figureResidualizationText')
    text = OUT.figureResidualizationText;
else
    text = 'exact-stimulus mean subtracted separately for each site';
end
end

function text = lowerSelectionLabel(OUT)
if isfield(OUT, 'lowerSelection') && ...
        strcmpi(OUT.lowerSelection, 'nonsignificant')
    text = 'V1/V4 attention p >= 0.05';
else
    text = 'V1/V4 attention p < 0.05, T > D';
end
end

function setFigurePaper(fig, paperSize)
if nargin < 2
    paperSize = [13.2 8.5];
end
set(fig, 'PaperUnits', 'inches', ...
    'PaperPosition', [0 0 paperSize], 'PaperSize', paperSize);
end

function handle = drawBinned(ax, x, y, pair, nBins, color)
S = binnedPairSummary(x, y, pair, nBins);
handle = errorbar(ax, S.center, S.average, S.sem, 'o-', ...
    'Color', color, 'MarkerFaceColor', color, 'MarkerEdgeColor', 'w', ...
    'LineWidth', 2, 'MarkerSize', 6);
end

function S = binnedPairSummary(x, y, pair, nBins)
valid = isfinite(x) & isfinite(y) & isfinite(pair);
x = x(valid);
y = y(valid);
pair = pair(valid);
edges = linspace(min(x), max(x), nBins + 1);
centers = 0.5 * (edges(1:end-1) + edges(2:end));
[~, ~, pairIndex] = unique(pair, 'sorted');
binIndex = discretize(x, edges);
nPair = max(pairIndex);
use = isfinite(binIndex);
linearIndex = pairIndex(use) + (binIndex(use) - 1) * nPair;
sumY = accumarray(linearIndex, y(use), [nPair * nBins 1], @sum, 0);
count = accumarray(linearIndex, 1, [nPair * nBins 1], @sum, 0);
byPair = reshape(sumY, nPair, nBins) ./ reshape(count, nPair, nBins);
byPair(count == 0) = NaN;
average = mean(byPair, 1, 'omitnan');
n = sum(isfinite(byPair), 1);
sem = std(byPair, 0, 1, 'omitnan') ./ sqrt(n);
S = struct('center', centers, 'average', average, 'sem', sem, ...
    'nPairs', n);
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 12, 'Layer', 'top');
end

function significant = benjaminiHochberg(pValue, q)
pValue = double(pValue(:));
significant = false(size(pValue));
valid = isfinite(pValue);
[pSorted, order] = sort(pValue(valid));
m = numel(pSorted);
pass = find(pSorted <= (1:m)' / m * q, 1, 'last');
if isempty(pass)
    return;
end
validIndex = find(valid);
significant(validIndex(order(1:pass))) = true;
end

function quartet = stimulusToQuartet(stimulus)
quartet = nan(size(stimulus));
block = floor((stimulus - 1) / 8);
withinBlock = mod(stimulus - 1, 8) + 1;
quartet(:) = 2 * block + 1 + ...
    (withinBlock >= 3 & withinBlock <= 4 | withinBlock >= 7 & withinBlock <= 8);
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
