function OUT = Analyze_CompNat_Visual_Responsiveness(varargin)
% Compare visible-animal responses with pooled spontaneous activity.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();

parser = inputParser;
addParameter(parser, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
addParameter(parser, 'ReferenceThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
parse(parser, varargin{:});
opt = parser.Results;
metadataDir = fullfile(char(opt.OutputRoot), 'metadata');
responseFile = fullfile(metadataDir, 'comp_nat_responses_3window_raw_N.mat');
visibilityFile = fullfile(metadataDir, 'comp_nat_rf_visible_object_N.mat');
assert(exist(responseFile, 'file') == 2, 'Missing %s.', responseFile);
assert(exist(visibilityFile, 'file') == 2, 'Missing %s.', visibilityFile);

S = load(responseFile, 'OUT');
G = load(visibilityFile, 'OUT');
R = S.OUT;
V = G.OUT;
assert(strcmp(R.signalSource, 'raw ALLMUA') && R.onlyCorrect, ...
    'Expected correct-trial raw ALLMUA responses.');
assert(isequal(double(R.timeWindows), [-200 0; 40 240; 300 500]), ...
    'Response windows differ from the Comp4 definition.');
[nSites, nStimuli, nWindows] = size(R.meanAct);
assert(nSites == 1024 && nStimuli == 160 && nWindows == 3 && ...
    isequal(size(V.visibleClass), [nSites nStimuli]), ...
    'Response and visibility dimensions disagree.');

muSpont = nan(nSites, 1);
sdSpont = nan(nSites, 1);
nSpontObservations = zeros(nSites, 1);
for site = 1:nSites
    weights = double(squeeze(R.nObservations(site,:,1))).';
    means = double(squeeze(R.meanAct(site,:,1))).';
    meanSquares = double(squeeze(R.meanSqAct(site,:,1))).';
    valid = weights > 0 & isfinite(means) & isfinite(meanSquares);
    nSpontObservations(site) = sum(weights(valid));
    if nSpontObservations(site) <= 1
        continue;
    end
    muSpont(site) = sum(weights(valid) .* means(valid)) / ...
        nSpontObservations(site);
    secondMoment = sum(weights(valid) .* meanSquares(valid)) / ...
        nSpontObservations(site);
    populationVariance = max(0, secondMoment - muSpont(site)^2);
    sdSpont(site) = sqrt(populationVariance * ...
        nSpontObservations(site) / (nSpontObservations(site) - 1));
end

metrics = struct();
objectNames = {'crocodile', 'monkey'};
windowNames = {'early', 'late'};
for objectClass = 1:2
    objectName = objectNames{objectClass};
    group = V.visibleClass == objectClass;
    for window = 1:2
        [mu, nTrials, nStimuliUsed] = weightedGroupMean( ...
            R, group, window + 1);
        windowName = windowNames{window};
        metrics.(objectName).(['mu' upperFirst(windowName)]) = mu;
        metrics.(objectName).(['nTrials' upperFirst(windowName)]) = nTrials;
        metrics.(objectName).(['nStimuli' upperFirst(windowName)]) = ...
            nStimuliUsed;
        metrics.(objectName).(windowName) = ...
            (mu - muSpont) ./ sdSpont;
    end
end

crocodileEarly = metrics.crocodile.early;
crocodileLate = metrics.crocodile.late;
monkeyEarly = metrics.monkey.early;
monkeyLate = metrics.monkey.late;
fourScores = [crocodileEarly crocodileLate monkeyEarly monkeyLate];
maxFour = rowMaximum(fourScores);
[~, bestIndex] = max(fourScores, [], 2, 'omitnan');
conditionNames = ["crocodile early"; "crocodile late"; ...
    "monkey early"; "monkey late"];
bestCondition = conditionNames(bestIndex);
bestCondition(~isfinite(maxFour)) = "none";

itSites = (769:1024).';
nPairs = nStimuli / 2;
pairScores = nan(numel(itSites), nPairs, 2);
pairNTrials = zeros(numel(itSites), nPairs, 2);
for pair = 1:nPairs
    stimuli = [2*pair-1, 2*pair];
    for window = 1:2
        values = double(R.meanAct(itSites,stimuli,window+1));
        weights = double(R.nObservations(itSites,stimuli,window+1));
        valid = weights > 0 & isfinite(values);
        values(~valid) = 0;
        weights(~valid) = 0;
        pairNTrials(:,pair,window) = sum(weights, 2);
        mu = sum(weights .* values, 2) ./ ...
            pairNTrials(:,pair,window);
        mu(pairNTrials(:,pair,window) == 0) = NaN;
        pairScores(:,pair,window) = ...
            (mu - muSpont(itSites)) ./ sdSpont(itSites);
    end
end
pairScoresFlat = reshape(pairScores, numel(itSites), []);
maxITPair = rowMaximum(pairScoresFlat);
[~, bestITPairIndex] = max(pairScoresFlat, [], 2, 'omitnan');
bestITPair = mod(bestITPairIndex - 1, nPairs) + 1;
bestITPairWindow = ceil(bestITPairIndex / nPairs);
bestITPair(~isfinite(maxITPair)) = NaN;
bestITPairWindow(~isfinite(maxITPair)) = NaN;

site = (1:nSites).';
area = repmat("unknown", nSites, 1);
area(1:512) = "V1";
area(513:768) = "V4";
area(769:1024) = "IT";
itPairMax = nan(nSites, 1);
itPairMax(itSites) = maxITPair;
siteTable = table(site, area, V.inBounds, muSpont, sdSpont, ...
    nSpontObservations, crocodileEarly, crocodileLate, ...
    monkeyEarly, monkeyLate, maxFour, bestCondition, itPairMax, ...
    'VariableNames', {'site', 'area', 'hasInBoundsRF', 'muSpont', ...
    'sdSpont', 'nSpontObservations', 'crocodileEarly', ...
    'crocodileLate', 'monkeyEarly', 'monkeyLate', ...
    'maxFour', 'bestCondition', 'itPairMax'});

areaNames = ["V1"; "V4"; "IT"];
nAreaSites = zeros(3, 1);
nInBoundsRF = zeros(3, 1);
nValidFour = zeros(3, 1);
nAboveReference = zeros(3, 1);
medianMaxFour = nan(3, 1);
for areaIndex = 1:3
    select = area == areaNames(areaIndex);
    nAreaSites(areaIndex) = nnz(select);
    nInBoundsRF(areaIndex) = nnz(select & V.inBounds);
    nValidFour(areaIndex) = nnz(select & isfinite(maxFour));
    nAboveReference(areaIndex) = nnz(select & ...
        maxFour > opt.ReferenceThreshold);
    medianMaxFour(areaIndex) = median(maxFour(select), 'omitnan');
end
summary = table(areaNames, nAreaSites, nInBoundsRF, nValidFour, ...
    nAboveReference, medianMaxFour);

OUT = struct();
OUT.description = ['Visible-animal early/late response relative to pooled ' ...
    'spontaneous mean and SD, matching the Comp4 four-way maximum. ' ...
    'IT pair scores pool both foreground-switch images of each geometry ' ...
    'and are exploratory, not a four-condition inclusion rule.'];
OUT.siteTable = siteTable;
OUT.summary = summary;
OUT.metrics = metrics;
OUT.itPairScores = pairScores;
OUT.itPairNTrials = pairNTrials;
OUT.itPairStimuli = reshape(1:nStimuli, 2, nPairs).';
OUT.itMaxPair = maxITPair;
OUT.itBestPair = bestITPair;
OUT.itBestPairWindow = bestITPairWindow;
OUT.referenceThreshold = opt.ReferenceThreshold;
OUT.thresholdAppliesToITPairMax = false;
OUT.timeWindows = R.timeWindows;
OUT.sampledTimeWindows = R.sampledTimeWindows;
OUT.sourceResponseFile = responseFile;
OUT.sourceVisibilityFile = visibilityFile;
OUT.rfProvenanceNote = V.rfProvenanceNote;

if exist(metadataDir, 'dir') ~= 7
    mkdir(metadataDir);
end
outputFile = fullfile(metadataDir, ...
    'comp_nat_visual_responsiveness_object_windows_N.mat');
save(outputFile, 'OUT', '-v7.3');
OUT.outputFile = outputFile;
fprintf('CompNat visual responsiveness: max of crocodile/monkey x early/late.\n');
disp(summary);
fprintf('IT pair metric: %d finite site maxima across %d pairs x 2 windows.\n', ...
    nnz(isfinite(maxITPair)), nPairs);
fprintf('Saved %s\n', outputFile);
end


function [mu, nTrials, nStimuli] = weightedGroupMean(R, group, window)
nSites = size(R.meanAct, 1);
mu = nan(nSites, 1);
nTrials = zeros(nSites, 1);
nStimuli = zeros(nSites, 1);
for site = 1:nSites
    response = double(squeeze(R.meanAct(site,:,window))).';
    weights = double(squeeze(R.nObservations(site,:,window))).';
    valid = group(site,:).' & weights > 0 & isfinite(response);
    nTrials(site) = sum(weights(valid));
    nStimuli(site) = nnz(valid);
    if nTrials(site) > 0
        mu(site) = sum(weights(valid) .* response(valid)) / nTrials(site);
    end
end
end


function value = rowMaximum(values)
value = max(values, [], 2, 'omitnan');
value(all(~isfinite(values), 2)) = NaN;
end


function value = upperFirst(value)
value = [upper(value(1)) value(2:end)];
end
