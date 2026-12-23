function OUT = Attention_dprime_rotational_proximity_IT_N(varargin)
%ATTENTION_DPRIME_ROTATIONAL_PROXIMITY_IT_N Direction and RF-distance contrasts.

p = inputParser;
p.addParameter('DirectionWidthDeg', 60, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 180);
p.addParameter('DistanceAdvantageDeg', 3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('MinQuartets', 8, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
if itSelection == "functional"
    decoderName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_N.mat'];
else
    decoderName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat'];
end
decoderData = load(fullfile(cfg.resultsDir, decoderName), 'OUT');
modelData = load(fullfile(cfg.resultsDir, ...
    'Attention_proximity_midpoint_vs_nearest_curve_IT_300to500ms_N.mat'), ...
    'OUT');
responseData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
historicalData = load(fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_IT_N_3bin_timeIdx3.mat'), 'OUT');
calibration = load(fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat'), 'pixperdeg');

D = decoderData.OUT.IT;
M = modelData.OUT;
R = responseData.R;
sites = double(D.siteIndexGlobal(:));
nSites = numel(sites);
nQuartets = numel(D.targetDirectionDegByQuartet);
assert(nQuartets == 96 && all(sites >= 769 & sites <= 1024), ...
    'Expected 96 Nilson quartets and IT sites 769:1024.');
windowIdx = find(all(abs(double(R.timeWindows) - [300 500]) < 1e-9, 2), 1);
assert(~isempty(windowIdx), 'Late response moments are absent.');
mu = reshape(double(R.meanAct(sites, :, windowIdx)), nSites, 384);
meanSq = reshape(double(R.meanSqAct(sites, :, windowIdx)), nSites, 384);
variance = max(meanSq - mu.^2, 0);
nTrials = double(R.nTrials(:));
assert(numel(nTrials) == 384 && all(nTrials >= 0), ...
    'Expected one trial count per stimulus.');

pixelsPerDegree = double(calibration.pixperdeg);
distanceThresholdPx = opt.DistanceAdvantageDeg * pixelsPerDegree;
thetaA = double(D.targetDirectionDegByQuartet(:));
preference = double(D.fullDataDirectionPreferenceDeg(:));
directionAmplitude = double(D.fullDataDirectionAmplitude(:));
proximityCoefficient = double(D.fullDataProximityCoefficient(:));
proximityAdvantage = double(D.proximityAdvantageBySiteQuartet);
hasRFcenter = logical(D.hasRFcenter(:));

rotationalDprime = nan(nSites, 1);
rotationalDelta = nan(nSites, 1);
rotationalSD = nan(nSites, 1);
nRotationalQuartets = zeros(nSites, 1);
proximityDprime = nan(nSites, 1);
proximityDelta = nan(nSites, 1);
proximitySD = nan(nSites, 1);
nProximityQuartets = zeros(nSites, 1);

for site = 1:nSites
    directionSign = zeros(nQuartets, 1);
    if isfinite(preference(site)) && directionAmplitude(site) > 0
        errorDeg = mod(thetaA - preference(site) + 180, 360) - 180;
        directionSign(abs(errorDeg) <= opt.DirectionWidthDeg / 2) = 1;
        directionSign(abs(abs(errorDeg) - 180) <= ...
            opt.DirectionWidthDeg / 2) = -1;
    end
    [rotationalDprime(site), rotationalDelta(site), ...
        rotationalSD(site), nRotationalQuartets(site)] = ...
        conditionDprime(mu(site, :), variance(site, :), ...
        nTrials, directionSign, opt.MinQuartets);

    proximitySign = zeros(nQuartets, 1);
    if hasRFcenter(site) && isfinite(proximityCoefficient(site)) && ...
            proximityCoefficient(site) ~= 0
        advantage = proximityAdvantage(site, :)';
        use = isfinite(advantage) & ...
            abs(advantage) >= distanceThresholdPx;
        proximitySign(use) = sign(proximityCoefficient(site) * ...
            advantage(use));
    end
    [proximityDprime(site), proximityDelta(site), ...
        proximitySD(site), nProximityQuartets(site)] = ...
        conditionDprime(mu(site, :), variance(site, :), ...
        nTrials, proximitySign, opt.MinQuartets);
end

modelDirectionIdx = find(strcmp(M.modelNames, 'Direction'), 1);
modelProximityIdx = find(strcmp(M.modelNames, 'NearestCurve'), 1);
assert(~isempty(modelDirectionIdx) && ~isempty(modelProximityIdx), ...
    'The IT cross-validated model comparison lacks required models.');
[mapped, modelRow] = ismember(sites, double(M.siteIndexGlobal(:)));
phenotype = repmat("unclassified", nSites, 1);
phenotype(~hasRFcenter) = "rotational_no_RF";
for site = find(mapped(:))'
    directionR2 = double(M.cvRSquaredByModel(modelRow(site), ...
        modelDirectionIdx));
    proximityR2 = double(M.cvRSquaredByModel(modelRow(site), ...
        modelProximityIdx));
    if ~(isfinite(directionR2) && isfinite(proximityR2)) || ...
            max(directionR2, proximityR2) <= 0
        phenotype(site) = "unclassified";
    elseif directionR2 >= proximityR2
        phenotype(site) = "rotational";
    else
        phenotype(site) = "proximity";
    end
end

selectedDprime = maximumAvailable(rotationalDprime, proximityDprime);

coefficient = double(D.finalCoefficient(:));
feature = double(D.fullDataFeatureMatrix);
decoderContribution = mean(abs(feature .* coefficient'), 1)';
historicalDprime = double(historicalData.OUT.dprime(sites - 768));

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.region = 'IT';
OUT.ITSelection = char(itSelection);
OUT.globalSites = sites;
OUT.responseWindow = [300 500];
OUT.directionWidthDeg = opt.DirectionWidthDeg;
OUT.distanceAdvantageDeg = opt.DistanceAdvantageDeg;
OUT.distanceAdvantagePx = distanceThresholdPx;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.minQuartets = opt.MinQuartets;
OUT.rotationalDprime = rotationalDprime;
OUT.rotationalDelta = rotationalDelta;
OUT.rotationalPooledSD = rotationalSD;
OUT.nRotationalQuartets = nRotationalQuartets;
OUT.proximityDprime = proximityDprime;
OUT.proximityDelta = proximityDelta;
OUT.proximityPooledSD = proximitySD;
OUT.nProximityQuartets = nProximityQuartets;
OUT.phenotype = phenotype;
OUT.selectedAttentionDprime = selectedDprime;
OUT.decoderContribution = decoderContribution;
OUT.historicalAttentionDprime = historicalDprime;
OUT.directionPreferenceDeg = preference;
OUT.proximityCoefficient = proximityCoefficient;
OUT.directionDefinition = ['Preference-aligned color-balanced class A versus ' ...
    'class B late response for quartets where the preferred target ' ...
    'direction lies within a 60-degree window; opposite class is 180 ' ...
    'degrees away.'];
OUT.proximityDefinition = ['Preference-aligned color-balanced class A ' ...
    'versus class B late response for quartets with absolute nearest-curve ' ...
    'target-distance advantage above the degree threshold.'];
OUT.dprimeDefinition = ['Equal-quartet mean preferred-minus-opposite ' ...
    'response divided by pooled within-stimulus trial SD.'];
OUT.phenotypeDefinition = ['Direction or nearest-curve model with higher ' ...
    'positive cross-validated R-squared; no RF means rotational only.'];
OUT.selectedDprimeDefinition = ['Maximum available preference-aligned ' ...
    'rotational or nearest-curve d-prime; one available value is used ' ...
    'directly. Cross-validated R-squared is not an inclusion criterion.'];
OUT.selectionCaveat = ['Fitted preferences and response contrasts use ' ...
    'overlapping data, so these site-level d-primes are exploratory.'];

fprintf('IT attention contrasts: %d decoder sites.\n', nSites);
fprintf('  Rotational finite %d; proximity finite %d; selected finite %d.\n', ...
    nnz(isfinite(rotationalDprime)), ...
    nnz(isfinite(proximityDprime)), ...
    nnz(isfinite(selectedDprime)));
fprintf('  Phenotypes: rotational %d (including no RF), proximity %d, ', ...
    nnz(phenotype == "rotational" | ...
    phenotype == "rotational_no_RF"), ...
    nnz(phenotype == "proximity"));
fprintf('unclassified %d.\n', nnz(phenotype == "unclassified"));
fprintf('  Historical d-prime finite %d; decoder contribution nonzero %d.\n', ...
    nnz(isfinite(historicalDprime)), nnz(decoderContribution > 1e-8));

if opt.SaveOutputs
    if itSelection == "functional"
        filename = 'Attention_dprime_rotational_proximity_ITfunctional_N.mat';
    else
        filename = 'Attention_dprime_rotational_proximity_IT_N.mat';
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

function [dprime, delta, pooledSD, nQuartetsUsed] = ...
        conditionDprime(mu, variance, nTrials, preferenceSign, minQuartets)
deltaByQuartet = nan(numel(preferenceSign), 1);
varianceByQuartet = nan(numel(preferenceSign), 1);
for q = find(preferenceSign(:) ~= 0)'
    members = quartetMembers(q);
    if any(nTrials(members) < 4) || ...
            any(~isfinite(mu(members))) || ...
            any(~isfinite(variance(members)))
        continue;
    end
    pairA = members([1 3]);
    pairB = members([2 4]);
    if preferenceSign(q) > 0
        preferred = pairA;
        opposite = pairB;
    else
        preferred = pairB;
        opposite = pairA;
    end
    deltaByQuartet(q) = mean(mu(preferred)) - mean(mu(opposite));
    varianceByQuartet(q) = 0.5 * ...
        (mean(variance(preferred)) + mean(variance(opposite)));
end
use = isfinite(deltaByQuartet) & isfinite(varianceByQuartet);
nQuartetsUsed = nnz(use);
dprime = NaN;
delta = NaN;
pooledSD = NaN;
if nQuartetsUsed < minQuartets
    return;
end
delta = mean(deltaByQuartet(use));
pooledSD = sqrt(mean(varianceByQuartet(use)));
if pooledSD > 0
    dprime = delta / pooledSD;
end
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
