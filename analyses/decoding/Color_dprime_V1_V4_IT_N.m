function OUT = Color_dprime_V1_V4_IT_N(varargin)
%COLOR_DPRIME_V1_V4_IT_N Balanced site-level Nilson color contrasts.

p = inputParser;
p.addParameter('DirectionWidthDeg', 60, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 180);
p.addParameter('DistanceAdvantageDeg', 3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('MinPairs', 8, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
if itSelection == "functional"
    populationName = 'Population_coupling_V1_V4_ITfunctional_N.mat';
    colorDecoderName = [ ...
        'Color_configuration_decoder_elastic_net_CV_IT_' ...
        'combined_ITfunctional_N.mat'];
else
    populationName = 'Population_coupling_V1_V4_IT_N.mat';
    colorDecoderName = [ ...
        'Color_configuration_decoder_elastic_net_CV_IT_' ...
        'combined_respSNR0p7_N.mat'];
end
popData = load(fullfile(cfg.repoRoot, 'results', populationName), 'OUT');
responseData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
colorDecoderData = load(fullfile(cfg.resultsDir, colorDecoderName), 'OUT');
modelData = load(fullfile(cfg.resultsDir, ...
    'Integrated_color_tuning_IT_nearest_direction_300to500ms_N.mat'), ...
    'OUT');
calibration = load(fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat'), 'pixperdeg');
P = popData.OUT;
R = responseData.R;
D = colorDecoderData.OUT.IT;
M = modelData.OUT.primary;
assert(all(double(R.timeWindows(3, :)) == [300 500]) && ...
    numel(R.nTrials) == 384, ...
    'Expected late response moments for 384 stimuli.');

sites = double(P.globalSites(:));
nSites = numel(sites);
mu = reshape(double(R.meanAct(sites, :, 3)), nSites, 384);
meanSq = reshape(double(R.meanSqAct(sites, :, 3)), nSites, 384);
variance = max(meanSq - mu.^2, 0);
nTrials = double(R.nTrials(:));
signedLocal = nan(nSites, 1);
localPairs = zeros(nSites, 1);

for area = 1:2
    if area == 1
        geometry = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), ...
            'Tall_V1');
        Tall = geometry.Tall_V1;
        localSites = double(P.areaSites{1}(:));
    else
        geometry = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), ...
            'Tall_V4');
        Tall = geometry.Tall_V4;
        localSites = double(P.areaSites{2}(:)) - 512;
    end
    rows = P.areaPosition{area};
    nAreaSites = numel(rows);
    colored = zeros(nAreaSites, 384);
    available = false(nAreaSites, 384);
    for stim = 1:384
        T = Tall(stim).T;
        assert(ismember('center_color', T.Properties.VariableNames), ...
            'Stimulus %d lacks RF-center color labels.', stim);
        labels = string(T.center_color(localSites));
        colored(labels == "yellowArm", stim) = 1;
        colored(labels == "purple", stim) = -1;
        role = string(T.assignment(localSites));
        available(:, stim) = ...
            (role == "target" | role == "distractor") & ...
            ~logical(T.overlap(localSites));
    end
    for areaSite = 1:nAreaSites
        row = rows(areaSite);
        pairDifference = nan(192, 1);
        pairVariance = nan(192, 1);
        for pair = 1:192
            block = floor((pair - 1) / 4);
            offset = mod(pair - 1, 4) + 1;
            stimA = 8 * block + offset;
            stimB = stimA + 4;
            if ~available(areaSite, stimA) || ...
                    ~available(areaSite, stimB) || ...
                    colored(areaSite, stimA) == 0 || ...
                    colored(areaSite, stimB) ~= ...
                    -colored(areaSite, stimA) || ...
                    min(nTrials([stimA stimB])) < 4
                continue;
            end
            yellow = stimA;
            purple = stimB;
            if colored(areaSite, stimA) < 0
                yellow = stimB;
                purple = stimA;
            end
            pairDifference(pair) = mu(row, yellow) - mu(row, purple);
            pairVariance(pair) = 0.5 * ...
                (variance(row, yellow) + variance(row, purple));
        end
        use = isfinite(pairDifference) & isfinite(pairVariance);
        localPairs(row) = nnz(use);
        if localPairs(row) >= opt.MinPairs
            denominator = sqrt(mean(pairVariance(use)));
            if denominator > 0
                signedLocal(row) = mean(pairDifference(use)) / denominator;
            end
        end
    end
end

itSites = double(P.areaSites{3}(:));
[foundIT, itDecoderRow] = ismember(itSites, ...
    double(D.siteIndexGlobal(:)));
assert(all(foundIT) && numel(D.colorDirectionDegByQuartet) == 96, ...
    'The selected IT sites are missing from the combined color decoder.');
direction = nan(numel(itSites), 1);
proximity = nan(numel(itSites), 1);
nDirection = zeros(numel(itSites), 1);
nProximity = zeros(numel(itSites), 1);
thetaA = double(D.colorDirectionDegByQuartet(:));
preference = double(D.fullDataDirectionPreferenceDeg(itDecoderRow));
directionAmplitude = double(D.fullDataDirectionAmplitude(itDecoderRow));
nearestCoefficient = double( ...
    D.fullDataNearestCurveCoefficient(itDecoderRow));
localContrast = double(D.localColorContrastBySiteQuartet(itDecoderRow, :));
hasLocal = logical(D.hasLocalColorGeometry(itDecoderRow));
thresholdPx = opt.DistanceAdvantageDeg * double(calibration.pixperdeg);
for site = 1:numel(itSites)
    globalRow = P.areaPosition{3}(site);
    directionSign = zeros(96, 1);
    if isfinite(preference(site)) && directionAmplitude(site) > 0
        errorDeg = mod(thetaA - preference(site) + 180, 360) - 180;
        directionSign(abs(errorDeg) <= ...
            opt.DirectionWidthDeg / 2) = 1;
        directionSign(abs(abs(errorDeg) - 180) <= ...
            opt.DirectionWidthDeg / 2) = -1;
    end
    [direction(site), nDirection(site)] = quartetDprime( ...
        mu(globalRow, :), variance(globalRow, :), ...
        nTrials, directionSign, opt.MinPairs);

    proximitySign = zeros(96, 1);
    if hasLocal(site) && isfinite(nearestCoefficient(site)) && ...
            nearestCoefficient(site) ~= 0
        advantage = localContrast(site, :)';
        use = isfinite(advantage) & abs(advantage) >= thresholdPx;
        proximitySign(use) = sign( ...
            nearestCoefficient(site) * advantage(use));
    end
    [proximity(site), nProximity(site)] = quartetDprime( ...
        mu(globalRow, :), variance(globalRow, :), ...
        nTrials, proximitySign, opt.MinPairs);
end

[mapped, modelRow] = ismember(itSites, double(M.siteIndexGlobal(:)));
phenotype = repmat("unclassified", numel(itSites), 1);
phenotype(~hasLocal) = "direction_no_RF";
for site = find(hasLocal(:) & mapped(:))'
    if ~isfinite(M.fullCVRSquared(modelRow(site))) || ...
            M.fullCVRSquared(modelRow(site)) <= 0
        phenotype(site) = "unclassified";
    elseif M.dominantBlock(modelRow(site)) == 1
        phenotype(site) = "nearest_curve";
    else
        phenotype(site) = "direction";
    end
end

colorStrength = abs(signedLocal);
itSelected = maximumAvailable(direction, proximity);
colorStrength(P.areaPosition{3}) = abs(itSelected);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.ITSelection = char(itSelection);
OUT.globalSites = sites;
OUT.responseWindow = [300 500];
OUT.colorStrengthDprime = colorStrength;
OUT.signedYellowMinusPurpleDprime = signedLocal;
OUT.nComplementaryPairs = localPairs;
OUT.ITDirectionDprime = direction;
OUT.ITProximityDprime = proximity;
OUT.ITSelectedDprime = itSelected;
OUT.ITPhenotype = phenotype;
OUT.ITNDirectionQuartets = nDirection;
OUT.ITNProximityQuartets = nProximity;
OUT.directionWidthDeg = opt.DirectionWidthDeg;
OUT.distanceAdvantageDeg = opt.DistanceAdvantageDeg;
OUT.minPairs = opt.MinPairs;
OUT.V1V4Definition = ['Absolute yellow-minus-purple d-prime from ' ...
    'equal-weight complementary stimulus pairs with RF on a colored ' ...
    'curve; pooled within-stimulus trial SD.'];
OUT.ITDefinition = ['Absolute preference-aligned color direction or local ' ...
    'nearest-curve d-prime, target-balanced within quartet. The maximum ' ...
    'available value is used, or the sole available value. Cross-validated ' ...
    'R-squared is not an inclusion criterion.'];
OUT.caveat = ['Color d-primes are exploratory; IT fitted preferences ' ...
    'and response contrasts overlap in data. IT phenotypes are retained ' ...
    'for description but do not determine inclusion. V1/V4 local color ' ...
    'and IT relational color have different definitions.'];

fprintf('Late color d-prime finite: V1 %d/%d, V4 %d/%d, IT %d/%d.\n', ...
    nnz(isfinite(colorStrength(P.areaPosition{1}))), ...
    numel(P.areaPosition{1}), ...
    nnz(isfinite(colorStrength(P.areaPosition{2}))), ...
    numel(P.areaPosition{2}), ...
    nnz(isfinite(colorStrength(P.areaPosition{3}))), ...
    numel(P.areaPosition{3}));
fprintf('IT phenotypes: direction %d, nearest %d, unclassified %d.\n', ...
    nnz(phenotype == "direction" | phenotype == "direction_no_RF"), ...
    nnz(phenotype == "nearest_curve"), ...
    nnz(phenotype == "unclassified"));
if opt.SaveOutputs
    if itSelection == "functional"
        filename = 'Color_dprime_V1_V4_ITfunctional_N.mat';
    else
        filename = 'Color_dprime_V1_V4_IT_N.mat';
    end
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', filename);
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function selected = maximumAvailable(first, second)
selected = nan(size(first));
firstValid = isfinite(first);
secondValid = isfinite(second);
selected(firstValid & ~secondValid) = first(firstValid & ~secondValid);
selected(~firstValid & secondValid) = second(~firstValid & secondValid);
both = firstValid & secondValid;
selected(both) = max(first(both), second(both));
end

function [dprime, nQuartets] = quartetDprime( ...
        mu, variance, nTrials, signA, minQuartets)
delta = nan(numel(signA), 1);
pooledVariance = nan(numel(signA), 1);
for q = find(signA(:) ~= 0)'
    members = quartetMembers(q);
    if any(nTrials(members) < 4) || ...
            any(~isfinite(mu(members))) || ...
            any(~isfinite(variance(members)))
        continue;
    end
    pairA = members([1 4]);
    pairB = members([2 3]);
    if signA(q) > 0
        preferred = pairA;
        opposite = pairB;
    else
        preferred = pairB;
        opposite = pairA;
    end
    delta(q) = mean(mu(preferred)) - mean(mu(opposite));
    pooledVariance(q) = 0.5 * ...
        (mean(variance(preferred)) + mean(variance(opposite)));
end
use = isfinite(delta) & isfinite(pooledVariance);
nQuartets = nnz(use);
dprime = NaN;
if nQuartets >= minQuartets
    denominator = sqrt(mean(pooledVariance(use)));
    if denominator > 0
        dprime = mean(delta(use)) / denominator;
    end
end
end

function members = quartetMembers(q)
block = floor((q - 1) / 2);
if mod(q, 2) == 1
    offsets = [1 2 5 6];
else
    offsets = [3 4 7 8];
end
members = 8 * block + offsets;
end
