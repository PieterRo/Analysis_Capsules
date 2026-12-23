function OUT = V4_population_coupling_N(varargin)
%V4_POPULATION_COUPLING_N Correlate each Nilson V4 MUA site with other V4 sites.
% The prestimulus population is fixed. In the late window, both the focal
% site and population sites must be on the target or distractor curve.

p = inputParser;
p.addParameter('GaussianHalfWidthMs', 12, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('ChunkTrials', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
decoderFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
decoder = load(decoderFile, 'OUT');
globalSites = double(decoder.OUT.V4.siteIndexGlobal(:));
trialIndex = sort(double(decoder.OUT.V4.trialIndex(:)));
assert(numel(unique(globalSites)) == numel(globalSites) && ...
    all(globalSites >= 513 & globalSites <= 768), ...
    'The decoder V4 site list must contain unique channels 513:768.');
assert(numel(unique(trialIndex)) == numel(trialIndex), ...
    'The decoder trial list contains duplicates.');

dataFile = fullfile(cfg.dataRoot, 'Mr Nilson', ...
    'ObjAtt_lines_MUA_trials.mat');
m = matfile(dataFile);
tb = double(m.tb);
tb = tb(:)';
ALLMAT = double(m.ALLMAT);
[nChannels, nAllTrials, nTimes] = size(m, 'ALLMUA');
assert(nChannels >= max(globalSites) && nTimes == numel(tb), ...
    'ALLMUA dimensions do not match sites and tb.');
assert(all(trialIndex >= 1 & trialIndex <= nAllTrials) && ...
    all(trialIndex == floor(trialIndex)), 'Invalid decoder trial indices.');
assert(size(ALLMAT, 1) == nAllTrials, ...
    'ALLMAT and ALLMUA trial counts differ.');

geom = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
stimulus = ALLMAT(trialIndex, 1);
assert(all(stimulus >= 1 & stimulus <= numel(geom.Tall_V4) & ...
    stimulus == floor(stimulus)), 'Invalid stimulus numbers.');
localSites = globalSites - 512;
onCurve = false(numel(globalSites), numel(geom.Tall_V4));
for stim = 1:size(onCurve, 2)
    T = geom.Tall_V4(stim).T;
    role = string(T.assignment(localSites));
    onCurve(:, stim) = (role == "target" | role == "distractor") & ...
        ~logical(T.overlap(localSites));
end

window = [-200 0; 300 500];
timeMask = [tb >= window(1, 1) & tb <= window(1, 2); ...
    tb >= window(2, 1) & tb <= window(2, 2)];
assert(all(sum(timeMask, 2) > 0), 'One or both windows are absent from tb.');

% A 12-ms Gaussian half-width at half-height matches the reported scale.
sigmaMs = opt.GaussianHalfWidthMs / sqrt(2 * log(2));
sampleMs = median(diff(tb));
assert(all(abs(diff(tb) - sampleMs) < 1e-9) && sampleMs > 0, ...
    'Expected a regularly sampled tb.');
radius = ceil(4 * sigmaMs / sampleMs);
lagMs = (-radius:radius) * sampleMs;
kernel = exp(-0.5 * (lagMs / sigmaMs).^2);
kernel = kernel / sum(kernel);
edgeScale = conv2(ones(1, nTimes), kernel, 'same');

nSites = numel(globalSites);
nSelectedTrials = numel(trialIndex);
smoothSum = zeros(nSites, 1);
smoothSquareSum = zeros(nSites, 1);
smoothN = 0;

fprintf('V4 coupling: %d sites, %d trials; estimating smoothed means.\n', ...
    nSites, nSelectedTrials);
analysisTimer = tic;
for first = 1:opt.ChunkTrials:nSelectedTrials
    rows = first:min(first + opt.ChunkTrials - 1, nSelectedTrials);
    raw = readTrials(m, localSites, trialIndex(rows));
    assert(all(isfinite(raw(:))), ...
        'Non-finite ALLMUA in selected trial chunk %d.', first);
    smooth = smoothTrials(raw, kernel, edgeScale);
    smoothSum = smoothSum + sum(reshape(smooth, nSites, []), 2);
    smoothSquareSum = smoothSquareSum + ...
        sum(reshape(smooth.^2, nSites, []), 2);
    smoothN = smoothN + numel(rows) * nTimes;
    if toc(analysisTimer) >= 120 && ...
            (mod(ceil(first / opt.ChunkTrials), 10) == 0 || ...
            rows(end) == nSelectedTrials)
        reportProgress('means', rows(end), nSelectedTrials, ...
            toc(analysisTimer), 0.5);
    end
end
smoothMean = smoothSum / smoothN;
smoothSD = sqrt(max(smoothSquareSum / smoothN - smoothMean.^2, 0));
assert(all(smoothSD > 0), 'One or more smoothed sites have zero variance.');

moment = repmat(emptyMoments(nSites), 2, 1);
fprintf('V4 coupling: accumulating paired moments.\n');
for first = 1:opt.ChunkTrials:nSelectedTrials
    rows = first:min(first + opt.ChunkTrials - 1, nSelectedTrials);
    raw = readTrials(m, localSites, trialIndex(rows));
    smooth = smoothTrials(raw, kernel, edgeScale);
    z = (smooth - reshape(smoothMean, [], 1, 1)) ./ ...
        reshape(smoothSD, [], 1, 1);
    for chunkTrial = 1:numel(rows)
        x = raw(:, chunkTrial, :);
        x = reshape(x, nSites, nTimes);
        zTrial = z(:, chunkTrial, :);
        zTrial = reshape(zTrial, nSites, nTimes);
        for w = 1:2
            if w == 1
                active = true(nSites, 1);
            else
                active = onCurve(:, stimulus(rows(chunkTrial)));
            end
            if nnz(active) < 2
                continue;
            end
            xWindow = x(active, timeMask(w, :));
            zWindow = zTrial(active, timeMask(w, :));
            population = sum(zWindow, 1) - zWindow;
            moment(w) = addMoments(moment(w), find(active), ...
                xWindow, population);
            moment(w).nTrials(active) = moment(w).nTrials(active) + 1;
            moment(w).otherSiteCount(active) = ...
                moment(w).otherSiteCount(active) + nnz(active) - 1;
        end
    end
    if mod(ceil(first / opt.ChunkTrials), 10) == 0 || ...
            rows(end) == nSelectedTrials
        elapsed = toc(analysisTimer);
        if elapsed >= 120
            reportProgress('moments', rows(end), nSelectedTrials, ...
                elapsed, 0.5);
        else
            fprintf('  trials %d/%d\n', rows(end), nSelectedTrials);
        end
    end
end

OUT = struct();
OUT.description = ['Pearson coupling of unsmoothed V4 MUA with the ' ...
    'leave-one-out sum of smoothed, per-site z-scored V4 MUA.'];
OUT.monkey = 'Mr Nilson';
OUT.globalSites = globalSites;
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.gaussianHalfWidthMs = opt.GaussianHalfWidthMs;
OUT.gaussianSigmaMs = sigmaMs;
OUT.zScoreReference = 'smoothed trace, all selected trials and times';
OUT.stimulusMeanSubtracted = false;
OUT.windowRequested = window;
OUT.windowSampled = [tb(find(timeMask(1, :), 1, 'first')) ...
    tb(find(timeMask(1, :), 1, 'last')); ...
    tb(find(timeMask(2, :), 1, 'first')) ...
    tb(find(timeMask(2, :), 1, 'last'))];
OUT.prestim = finishMoments(moment(1));
OUT.lateOnCurve = finishMoments(moment(2));

fprintf('  Prestim: %d sites with r; late on-curve: %d sites with r.\n', ...
    nnz(isfinite(OUT.prestim.r)), nnz(isfinite(OUT.lateOnCurve.r)));
fprintf('  Median r: prestim %.3f, late %.3f.\n', ...
    median(OUT.prestim.r, 'omitnan'), ...
    median(OUT.lateOnCurve.r, 'omitnan'));

if opt.SaveOutputs
    outFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_population_coupling_N.mat');
    save(outFile, 'OUT');
    OUT.resultFile = outFile;
    fprintf('Saved %s\n', outFile);
end
end

function reportProgress(stage, nDone, nTotal, elapsedSec, stageWeight)
if strcmp(stage, 'means')
    fractionDone = stageWeight * nDone / nTotal;
else
    fractionDone = stageWeight + stageWeight * nDone / nTotal;
end
etaSec = elapsedSec * (1 / fractionDone - 1);
fprintf('  %s %d/%d; elapsed %.1f min, ETA %.1f min\n', ...
    stage, nDone, nTotal, elapsedSec / 60, etaSec / 60);
end

function raw = readTrials(m, localSites, selectedTrials)
firstTrial = min(selectedTrials);
lastTrial = max(selectedTrials);
block = double(m.ALLMUA(513:768, firstTrial:lastTrial, :));
raw = block(localSites, selectedTrials - firstTrial + 1, :);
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
    'otherSiteCount', zeros(nSites, 1));
end

function M = addMoments(M, site, x, y)
nSamples = size(x, 2);
M.n(site) = M.n(site) + nSamples;
M.sumX(site) = M.sumX(site) + sum(x, 2);
M.sumX2(site) = M.sumX2(site) + sum(x.^2, 2);
M.sumY(site) = M.sumY(site) + sum(y, 2);
M.sumY2(site) = M.sumY2(site) + sum(y.^2, 2);
M.sumXY(site) = M.sumXY(site) + sum(x .* y, 2);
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
M.meanOtherSiteCount = M.otherSiteCount ./ M.nTrials;
end
