function OUT = Compare_V4_choristers_soloists_N(varargin)
%COMPARE_V4_CHORISTERS_SOLOISTS_N Relate V4 coupling to attention and response quality.

p = inputParser;
p.addParameter('ChunkTrials', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
couplingData = load(fullfile(cfg.repoRoot, 'results', ...
    'V4_population_coupling_N.mat'), 'OUT');
coupling = couplingData.OUT;
attentionData = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_V4_fullFisher_minSites20_quartetCentered_N.mat'), ...
    'OUT');
attention = attentionData.OUT;

sites = double(coupling.globalSites(:));
prestimR = double(coupling.prestim.r(:));
[found, idx] = ismember(sites, double(attention.globalSites(:)));
assert(all(found) && all(isfinite(prestimR)), ...
    'Coupling sites must match finite attention-summary sites.');
dprime = double(attention.attentionDprime(idx));
pooledSD = double(attention.pooledAttentionSD(idx));
deltaNormalized = dprime .* pooledSD;
bestSNR = double(attention.bestSNR(idx));
assert(all(isfinite(dprime) & isfinite(deltaNormalized) & ...
    isfinite(bestSNR)), 'Missing attention or SNR values for selected sites.');

nSites = numel(sites);
nQuartile = floor(nSites / 4);
[~, rank] = sort(prestimR);
soloists = rank(1:nQuartile);
choristers = rank(end - nQuartile + 1:end);

geom = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
localSites = sites - 512;
onCurve = false(nSites, numel(geom.Tall_V4));
for stim = 1:size(onCurve, 2)
    T = geom.Tall_V4(stim).T;
    role = string(T.assignment(localSites));
    onCurve(:, stim) = (role == "target" | role == "distractor") & ...
        ~logical(T.overlap(localSites));
end

m = matfile(fullfile(cfg.dataRoot, 'Mr Nilson', ...
    'ObjAtt_lines_MUA_trials.mat'));
tb = double(m.tb);
timeSamples = find(tb >= 300 & tb <= 500);
earlySamples = find(tb >= 50 & tb <= 150);
assert(~isempty(timeSamples) && tb(timeSamples(1)) == 300 && ...
    ~isempty(earlySamples) && tb(earlySamples(1)) == 50, ...
    'The late response window is missing.');
trialIndex = double(coupling.trialIndex(:));
stimulus = double(coupling.stimulus(:));
assert(issorted(trialIndex) && numel(trialIndex) == numel(stimulus), ...
    'Expected sorted coupling trials and aligned stimulus numbers.');
trialResponse = nan(nSites, numel(trialIndex));
earlyResponse = nan(nSites, numel(trialIndex));

fprintf('V4 response repeatability: reading %d trials for %d sites.\n', ...
    numel(trialIndex), nSites);
analysisTimer = tic;
for first = 1:opt.ChunkTrials:numel(trialIndex)
    rows = first:min(first + opt.ChunkTrials - 1, numel(trialIndex));
    firstTrial = trialIndex(rows(1));
    lastTrial = trialIndex(rows(end));
    block = double(m.ALLMUA(513:768, firstTrial:lastTrial, timeSamples));
    raw = block(localSites, trialIndex(rows) - firstTrial + 1, :);
    assert(all(isfinite(raw(:))), ...
        'Non-finite late MUA in trial chunk %d.', first);
    trialResponse(:, rows) = mean(raw, 3);
    earlyBlock = double(m.ALLMUA(513:768, firstTrial:lastTrial, ...
        earlySamples));
    earlyRaw = earlyBlock(localSites, ...
        trialIndex(rows) - firstTrial + 1, :);
    assert(all(isfinite(earlyRaw(:))), ...
        'Non-finite early MUA in trial chunk %d.', first);
    earlyResponse(:, rows) = mean(earlyRaw, 3);
    if mod(ceil(first / opt.ChunkTrials), 10) == 0 || ...
            rows(end) == numel(trialIndex)
        elapsed = toc(analysisTimer);
        if elapsed >= 120
            fractionDone = rows(end) / numel(trialIndex);
            fprintf('  %d/%d trials; elapsed %.1f min, ETA %.1f min\n', ...
                rows(end), numel(trialIndex), elapsed / 60, ...
                elapsed * (1 / fractionDone - 1) / 60);
        else
            fprintf('  trials %d/%d\n', rows(end), numel(trialIndex));
        end
    end
end

% Alternate repeats within each stimulus so both halves span the recording.
[splitHalfR, nRepeatableStimuli] = ...
    splitHalfReliability(trialResponse, stimulus, onCurve);
[earlySplitHalfR, nEarlyRepeatableStimuli] = ...
    splitHalfReliability(earlyResponse, stimulus, onCurve);
assert(isequal(nRepeatableStimuli, nEarlyRepeatableStimuli), ...
    'Early and late split halves used different stimulus sets.');

metricName = {'Attention d-prime', 'Normalized T-D response', ...
    'Best sensory SNR', 'Early response split-half r'};
metric = [dprime, deltaNormalized, bestSNR, earlySplitHalfR];
groupMedian = nan(2, size(metric, 2));
pRankSum = nan(1, size(metric, 2));
for k = 1:size(metric, 2)
    low = metric(soloists, k);
    high = metric(choristers, k);
    low = low(isfinite(low));
    high = high(isfinite(high));
    groupMedian(:, k) = [median(low); median(high)];
    pRankSum(k) = ranksum(low, high);
end

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.region = 'V4';
OUT.globalSites = sites;
OUT.prestimCoupling = prestimR;
OUT.soloistSiteIndex = soloists;
OUT.choristerSiteIndex = choristers;
OUT.nPerGroup = nQuartile;
OUT.groupDefinition = 'bottom/top 25% by prestimulus coupling';
OUT.attentionDprime = dprime;
OUT.pooledAttentionSD = pooledSD;
OUT.normalizedTargetMinusDistractor = deltaNormalized;
OUT.bestSensorySNR = bestSNR;
OUT.splitHalfR = splitHalfR;
OUT.earlySplitHalfR = earlySplitHalfR;
OUT.nRepeatableStimuli = nRepeatableStimuli;
OUT.splitHalfDefinition = ['Correlation of alternate-trial mean 300-499 ms ' ...
    'responses across on-curve stimuli with at least four repeats.'];
OUT.earlySplitHalfDefinition = ['Correlation of alternate-trial mean ' ...
    '50-150 ms responses across the same on-curve stimuli.'];
OUT.responseWindowSampled = [tb(timeSamples(1)), tb(timeSamples(end))];
OUT.earlyWindowSampled = [tb(earlySamples(1)), tb(earlySamples(end))];
OUT.metricName = metricName;
OUT.groupMedian = groupMedian;
OUT.pRankSum = pRankSum;
OUT.trialIndex = trialIndex;

fprintf('  Soloists / choristers: %d / %d sites.\n', ...
    nQuartile, nQuartile);
for k = 1:numel(metricName)
    fprintf('  %s: median %.3f vs %.3f; rank-sum p = %.3g\n', ...
        metricName{k}, groupMedian(1, k), groupMedian(2, k), ...
        pRankSum(k));
end
fprintf('  Late split-half r: median %.3f vs %.3f; rank-sum p = %.3g\n', ...
    median(splitHalfR(soloists)), median(splitHalfR(choristers)), ...
    ranksum(splitHalfR(soloists), splitHalfR(choristers)));
fprintf('  Pooled attention SD: median %.3f vs %.3f; rank-sum p = %.3g\n', ...
    median(pooledSD(soloists)), median(pooledSD(choristers)), ...
    ranksum(pooledSD(soloists), pooledSD(choristers)));
fprintf('  Repeatable on-curve stimuli/site: median %d, range %d-%d.\n', ...
    median(nRepeatableStimuli), min(nRepeatableStimuli), ...
    max(nRepeatableStimuli));

if opt.MakeFigure
    fig = makeFigure(OUT, metric);
    OUT.figureFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_choristers_soloists_N.png');
    print(fig, OUT.figureFile, '-dpng', '-r180');
    fprintf('Saved %s\n', OUT.figureFile);
end
if opt.SaveOutputs
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_choristers_soloists_N.mat');
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function [splitHalfR, nRepeatableStimuli] = splitHalfReliability( ...
        trialResponse, stimulus, onCurve)
nSites = size(trialResponse, 1);
halfA = nan(nSites, size(onCurve, 2));
halfB = nan(nSites, size(onCurve, 2));
for stim = 1:size(onCurve, 2)
    rows = find(stimulus == stim);
    if numel(rows) < 4
        continue;
    end
    active = onCurve(:, stim);
    halfA(active, stim) = mean(trialResponse(active, rows(1:2:end)), 2);
    halfB(active, stim) = mean(trialResponse(active, rows(2:2:end)), 2);
end
splitHalfR = nan(nSites, 1);
nRepeatableStimuli = zeros(nSites, 1);
for site = 1:nSites
    use = isfinite(halfA(site, :)) & isfinite(halfB(site, :));
    nRepeatableStimuli(site) = nnz(use);
    if nRepeatableStimuli(site) >= 10
        splitHalfR(site) = corr(halfA(site, use)', halfB(site, use)');
    end
end
end

function fig = makeFigure(OUT, metric)
fig = figure('Color', 'w', 'Position', [100 100 1120 780]);
for k = 1:size(metric, 2)
    ax = subplot(2, 2, k);
    hold(ax, 'on');
    for g = 1:2
        if g == 1
            idx = OUT.soloistSiteIndex;
            color = [0.31 0.51 0.61];
        else
            idx = OUT.choristerSiteIndex;
            color = [0.79 0.36 0.24];
        end
        values = metric(idx, k);
        use = isfinite(values);
        idx = idx(use);
        values = values(use);
        x = g + 0.12 * sin(double(OUT.globalSites(idx)) * 2.4);
        scatter(ax, x, values, 33, color, 'filled', ...
            'MarkerFaceAlpha', 0.72);
        plot(ax, [g - 0.23, g + 0.23], ...
            OUT.groupMedian(g, k) * [1 1], '-', ...
            'Color', [0.12 0.12 0.12], 'LineWidth', 2.3);
    end
    xlim(ax, [0.55 2.45]);
    set(ax, 'XTick', [1 2], 'XTickLabel', {'Soloists', 'Choristers'}, ...
        'FontSize', 12, 'Layer', 'top');
    ylabel(ax, OUT.metricName{k});
    title(ax, sprintf('Medians %.3f vs %.3f | p = %.2g', ...
        OUT.groupMedian(1, k), OUT.groupMedian(2, k), ...
        OUT.pRankSum(k)));
    grid(ax, 'on');
    box(ax, 'off');
end
sgtitle(sprintf(['Nilson V4: bottom vs top prestimulus coupling quartile ' ...
    '(%d sites each)'], OUT.nPerGroup), 'FontWeight', 'bold');
end
