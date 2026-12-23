function OUT = Population_coupling_V1_V4_IT_N(varargin)
%POPULATION_COUPLING_V1_V4_IT_N Local and cross-area Nilson MUA coupling.
% Uses the trial intersection of the existing V1, V4, and IT decoders.
% The focal MUA is unsmoothed; the population is smoothed and z-scored.

p = inputParser;
p.addParameter('GaussianHalfWidthMs', 12, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('ChunkTrials', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
vData = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat'), ...
    'OUT');
if itSelection == "functional"
    itDecoderName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_N.mat'];
else
    itDecoderName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat'];
end
iData = load(fullfile(cfg.resultsDir, itDecoderName), 'OUT');
regionNames = {'V1', 'V4', 'IT'};
areaSites = {double(vData.OUT.V1.siteIndexGlobal(:)), ...
    double(vData.OUT.V4.siteIndexGlobal(:)), ...
    double(iData.OUT.IT.siteIndexGlobal(:))};
trialIndex = intersect(intersect(double(vData.OUT.V1.trialIndex(:)), ...
    double(vData.OUT.V4.trialIndex(:))), ...
    double(iData.OUT.IT.trialIndex(:)));
assert(~isempty(trialIndex), 'The three decoder trial lists do not overlap.');

globalSites = vertcat(areaSites{:});
nSites = numel(globalSites);
areaPosition = cell(1, 3);
start = 1;
for area = 1:3
    areaPosition{area} = start:(start + numel(areaSites{area}) - 1);
    start = start + numel(areaSites{area});
end
assert(numel(unique(globalSites)) == nSites && ...
    all(areaSites{1} >= 1 & areaSites{1} <= 512) && ...
    all(areaSites{2} >= 513 & areaSites{2} <= 768) && ...
    all(areaSites{3} >= 769 & areaSites{3} <= 1024), ...
    'The area site lists must be unique and in the expected ranges.');

m = matfile(fullfile(cfg.dataRoot, 'Mr Nilson', ...
    'ObjAtt_lines_MUA_trials.mat'));
tb = double(m.tb);
tb = tb(:)';
ALLMAT = double(m.ALLMAT);
[nChannels, nAllTrials, nTimes] = size(m, 'ALLMUA');
assert(nChannels >= max(globalSites) && nTimes == numel(tb) && ...
    size(ALLMAT, 1) == nAllTrials && max(trialIndex) <= nAllTrials, ...
    'ALLMUA, ALLMAT, site list, and trial list disagree.');
stimulus = ALLMAT(trialIndex, 1);
assert(all(stimulus >= 1 & stimulus <= 384 & ...
    stimulus == floor(stimulus)), 'Invalid stimulus number.');

geometryV1 = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'Tall_V1');
geometryV4 = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
onCurve = true(nSites, 384);
for stim = 1:384
    T1 = geometryV1.Tall_V1(stim).T;
    T4 = geometryV4.Tall_V4(stim).T;
    v1Sites = areaSites{1};
    v4Sites = areaSites{2} - 512;
    roleV1 = string(T1.assignment(v1Sites));
    roleV4 = string(T4.assignment(v4Sites));
    onCurve(areaPosition{1}, stim) = ...
        (roleV1 == "target" | roleV1 == "distractor") & ...
        ~logical(T1.overlap(v1Sites));
    onCurve(areaPosition{2}, stim) = ...
        (roleV4 == "target" | roleV4 == "distractor") & ...
        ~logical(T4.overlap(v4Sites));
end

window = [-200 0; 300 500];
timeMask = [tb >= window(1, 1) & tb <= window(1, 2); ...
    tb >= window(2, 1) & tb <= window(2, 2)];
earlyMask = tb >= 50 & tb <= 150;
assert(sum(timeMask(1, :)) == 201 && sum(timeMask(2, :)) == 200 && ...
    sum(earlyMask) == 101, 'Expected 1-ms response samples.');

sampleMs = median(diff(tb));
assert(all(abs(diff(tb) - sampleMs) < 1e-9) && sampleMs > 0, ...
    'Expected a regularly sampled tb.');
sigmaMs = opt.GaussianHalfWidthMs / sqrt(2 * log(2));
radius = ceil(4 * sigmaMs / sampleMs);
lagMs = (-radius:radius) * sampleMs;
kernel = exp(-0.5 * (lagMs / sigmaMs).^2);
kernel = kernel / sum(kernel);
edgeScale = conv2(ones(1, nTimes), kernel, 'same');

nTrials = numel(trialIndex);
smoothSum = zeros(nSites, 1);
smoothSquareSum = zeros(nSites, 1);
baselineResponse = nan(nSites, nTrials);
earlyResponse = nan(nSites, nTrials);
analysisTimer = tic;
fprintf(['Population coupling: %d common trials; V1 %d, V4 %d, IT %d ' ...
    'sites.\n'], nTrials, cellfun(@numel, areaSites));
fprintf('  Pass 1: estimating smoothed site means and early responses.\n');
for first = 1:opt.ChunkTrials:nTrials
    rows = first:min(first + opt.ChunkTrials - 1, nTrials);
    raw = readTrials(m, globalSites, trialIndex(rows));
    assert(all(isfinite(raw(:))), ...
        'Non-finite ALLMUA in selected trial chunk %d.', first);
    smooth = smoothTrials(raw, kernel, edgeScale);
    flat = reshape(smooth, nSites, []);
    smoothSum = smoothSum + sum(flat, 2);
    smoothSquareSum = smoothSquareSum + sum(flat.^2, 2);
    baselineResponse(:, rows) = mean(raw(:, :, timeMask(1, :)), 3);
    earlyResponse(:, rows) = mean(raw(:, :, earlyMask), 3);
    reportProgress('means', rows(end), nTrials, toc(analysisTimer), ...
        opt.ChunkTrials);
end
smoothMean = smoothSum / (nTrials * nTimes);
smoothSD = sqrt(max(smoothSquareSum / (nTrials * nTimes) - ...
    smoothMean.^2, 0));
assert(all(smoothSD > 0), 'A smoothed site has zero variance.');

moment = repmat(emptyMoments(nSites), 2, 3);
fprintf('  Pass 2: accumulating paired coupling moments.\n');
for first = 1:opt.ChunkTrials:nTrials
    rows = first:min(first + opt.ChunkTrials - 1, nTrials);
    raw = readTrials(m, globalSites, trialIndex(rows));
    smooth = smoothTrials(raw, kernel, edgeScale);
    z = (smooth - reshape(smoothMean, [], 1, 1)) ./ ...
        reshape(smoothSD, [], 1, 1);
    for chunkTrial = 1:numel(rows)
        xTrial = reshape(raw(:, chunkTrial, :), nSites, nTimes);
        zTrial = reshape(z(:, chunkTrial, :), nSites, nTimes);
        for w = 1:2
            if w == 1
                active = true(nSites, 1);
            else
                active = onCurve(:, stimulus(rows(chunkTrial)));
            end
            xWindow = xTrial(:, timeMask(w, :));
            zWindow = zTrial(:, timeMask(w, :));
            for population = 1:3
                popSites = areaPosition{population};
                popSites = popSites(active(popSites));
                nPop = numel(popSites);
                if nPop == 0
                    continue;
                end
                populationSum = sum(zWindow(popSites, :), 1);
                for source = 1:3
                    sourceSites = areaPosition{source};
                    sourceSites = sourceSites(active(sourceSites));
                    if isempty(sourceSites) || ...
                            (source == population && nPop < 2)
                        continue;
                    end
                    y = repmat(populationSum, numel(sourceSites), 1);
                    contributingSites = nPop;
                    if source == population
                        y = y - zWindow(sourceSites, :);
                        contributingSites = nPop - 1;
                    end
                    moment(w, population) = addMoments( ...
                        moment(w, population), sourceSites, ...
                        xWindow(sourceSites, :), y, contributingSites);
                end
            end
        end
    end
    reportProgress('moments', rows(end), nTrials, toc(analysisTimer), ...
        opt.ChunkTrials);
end

sensoryDifference = earlyResponse - baselineResponse;
[sensoryDprime, sensoryMeanDifference, sensoryWithinStimSD, ...
    nStimuliUsed] = sensoryDprimeBySite( ...
    sensoryDifference, stimulus, onCurve);

coupling = repmat(struct('r', [], 'moments', []), 2, 3);
for w = 1:2
    for population = 1:3
        finished = finishMoments(moment(w, population));
        coupling(w, population).r = finished.r;
        coupling(w, population).moments = finished;
    end
end

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.ITSelection = char(itSelection);
OUT.regionNames = regionNames;
OUT.areaSites = areaSites;
OUT.areaPosition = areaPosition;
OUT.globalSites = globalSites;
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.windowRequested = window;
OUT.windowSampled = [-200 0; 300 499];
OUT.earlyWindowSampled = [50 150];
OUT.gaussianHalfWidthMs = opt.GaussianHalfWidthMs;
OUT.gaussianSigmaMs = sigmaMs;
OUT.zScoreReference = 'smoothed trace, common trials and all times';
OUT.populationSignal = ['Sum of smoothed z-scored active population sites; ' ...
    'focal site omitted for local coupling.'];
OUT.sourceSignal = 'unsmoothed ALLMUA';
OUT.lateMask = ['V1/V4 site must have RF on target or distractor curve ' ...
    'without overlap; all selected IT sites remain active.'];
OUT.stimulusMeanSubtracted = false;
OUT.coupling = coupling;
OUT.sensoryDprime = sensoryDprime;
OUT.sensoryMeanDifference = sensoryMeanDifference;
OUT.sensoryWithinStimSD = sensoryWithinStimSD;
OUT.nStimuliUsed = nStimuliUsed;
OUT.sensoryDefinition = ['Equal-stimulus-weight early (50-150 ms) minus ' ...
    'prestimulus (-200-0 ms) mean, divided by pooled within-stimulus ' ...
    'trial-difference SD; stimulus needs at least four repeats. ' ...
    'V1/V4 use on-curve stimuli; IT uses all stimuli.'];

fprintf('  Sensory d-prime finite: V1 %d/%d, V4 %d/%d, IT %d/%d.\n', ...
    sum(isfinite(sensoryDprime(areaPosition{1}))), ...
    numel(areaPosition{1}), ...
    sum(isfinite(sensoryDprime(areaPosition{2}))), ...
    numel(areaPosition{2}), ...
    sum(isfinite(sensoryDprime(areaPosition{3}))), ...
    numel(areaPosition{3}));
windowNames = {'Prestim', 'Late'};
for w = 1:2
    fprintf('  %s coupling medians (source -> population):\n', ...
        windowNames{w});
    for source = 1:3
        medians = nan(1, 3);
        for population = 1:3
            medians(population) = median( ...
                coupling(w, population).r(areaPosition{source}), 'omitnan');
        end
        fprintf('    %s: V1 %.3f, V4 %.3f, IT %.3f\n', ...
            regionNames{source}, medians);
    end
end

if opt.SaveOutputs
    if itSelection == "functional"
        filename = 'Population_coupling_V1_V4_ITfunctional_N.mat';
    else
        filename = 'Population_coupling_V1_V4_IT_N.mat';
    end
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', filename);
    save(OUT.resultFile, 'OUT', '-v7.3');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function raw = readTrials(m, globalSites, selectedTrials)
firstTrial = selectedTrials(1);
lastTrial = selectedTrials(end);
block = double(m.ALLMUA(1:1024, firstTrial:lastTrial, :));
raw = block(globalSites, selectedTrials - firstTrial + 1, :);
end

function smooth = smoothTrials(raw, kernel, edgeScale)
[nSites, nTrials, nTimes] = size(raw);
smooth = zeros(nSites, nTrials, nTimes);
for tr = 1:nTrials
    trace = reshape(raw(:, tr, :), nSites, nTimes);
    smooth(:, tr, :) = reshape(conv2(trace, kernel, 'same') ./ ...
        edgeScale, nSites, 1, nTimes);
end
end

function M = emptyMoments(nSites)
M = struct('n', zeros(nSites, 1), ...
    'sumX', zeros(nSites, 1), 'sumX2', zeros(nSites, 1), ...
    'sumY', zeros(nSites, 1), 'sumY2', zeros(nSites, 1), ...
    'sumXY', zeros(nSites, 1), 'nTrials', zeros(nSites, 1), ...
    'populationSiteCount', zeros(nSites, 1));
end

function M = addMoments(M, site, x, y, nPopulationSites)
M.n(site) = M.n(site) + size(x, 2);
M.sumX(site) = M.sumX(site) + sum(x, 2);
M.sumX2(site) = M.sumX2(site) + sum(x.^2, 2);
M.sumY(site) = M.sumY(site) + sum(y, 2);
M.sumY2(site) = M.sumY2(site) + sum(y.^2, 2);
M.sumXY(site) = M.sumXY(site) + sum(x .* y, 2);
M.nTrials(site) = M.nTrials(site) + 1;
M.populationSiteCount(site) = ...
    M.populationSiteCount(site) + nPopulationSites;
end

function M = finishMoments(M)
M.meanX = M.sumX ./ M.n;
M.meanX2 = M.sumX2 ./ M.n;
M.meanY = M.sumY ./ M.n;
M.meanY2 = M.sumY2 ./ M.n;
M.meanXY = M.sumXY ./ M.n;
covXY = M.meanXY - M.meanX .* M.meanY;
varX = M.meanX2 - M.meanX.^2;
varY = M.meanY2 - M.meanY.^2;
M.r = covXY ./ sqrt(varX .* varY);
M.r(M.n < 2 | varX <= 0 | varY <= 0) = NaN;
M.meanPopulationSiteCount = M.populationSiteCount ./ M.nTrials;
end

function [dprime, meanDifference, withinStimSD, nStimuliUsed] = ...
        sensoryDprimeBySite(difference, stimulus, onCurve)
nSites = size(difference, 1);
nStimuli = size(onCurve, 2);
rowsByStimulus = cell(nStimuli, 1);
for stim = 1:nStimuli
    rowsByStimulus{stim} = find(stimulus == stim);
end
dprime = nan(nSites, 1);
meanDifference = nan(nSites, 1);
withinStimSD = nan(nSites, 1);
nStimuliUsed = zeros(nSites, 1);
for site = 1:nSites
    mu = nan(nStimuli, 1);
    variance = nan(nStimuli, 1);
    for stim = find(onCurve(site, :))
        rows = rowsByStimulus{stim};
        if numel(rows) < 4
            continue;
        end
        trialDifference = difference(site, rows);
        mu(stim) = mean(trialDifference);
        variance(stim) = var(trialDifference, 0);
    end
    use = isfinite(mu) & isfinite(variance);
    nStimuliUsed(site) = nnz(use);
    if nStimuliUsed(site) < 10
        continue;
    end
    meanDifference(site) = mean(mu(use));
    withinStimSD(site) = sqrt(mean(variance(use)));
    if withinStimSD(site) > 0
        dprime(site) = meanDifference(site) / withinStimSD(site);
    end
end
end

function reportProgress(stage, nDone, nTotal, elapsedSec, chunkTrials)
if mod(ceil(nDone / chunkTrials), 10) ~= 0 && nDone ~= nTotal
    return;
end
if strcmp(stage, 'means')
    fractionDone = 0.5 * nDone / nTotal;
else
    fractionDone = 0.5 + 0.5 * nDone / nTotal;
end
if elapsedSec >= 120
    etaSec = elapsedSec * (1 / fractionDone - 1);
    fprintf('    %s %d/%d; elapsed %.1f min, ETA %.1f min\n', ...
        stage, nDone, nTotal, elapsedSec / 60, etaSec / 60);
else
    fprintf('    %s %d/%d\n', stage, nDone, nTotal);
end
end
