function OUT = Match_V4_coupling_on_sensory_dprime_N(varargin)
%MATCH_V4_COUPLING_ON_SENSORY_DPRIME_N Match low/high-coupling V4 sites.

p = inputParser;
p.addParameter('SensoryCaliperSD', 0.2, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('ChunkTrials', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
previousData = load(fullfile(cfg.repoRoot, 'results', ...
    'V4_choristers_soloists_N.mat'), 'OUT');
previous = previousData.OUT;
sites = double(previous.globalSites(:));
trialIndex = double(previous.trialIndex(:));
couplingData = load(fullfile(cfg.repoRoot, 'results', ...
    'V4_population_coupling_N.mat'), 'OUT');
coupling = couplingData.OUT;
assert(isequal(sites, double(coupling.globalSites(:))) && ...
    isequal(trialIndex, double(coupling.trialIndex(:))), ...
    'Coupling and comparison site/trial lists differ.');
stimulus = double(coupling.stimulus(:));

geom = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
nSites = numel(sites);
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
baselineSamples = find(tb >= -200 & tb <= 0);
earlySamples = find(tb >= 50 & tb <= 150);
assert(numel(baselineSamples) == 201 && ...
    numel(earlySamples) == 101, ...
    'Expected 1-ms samples in the sensory d-prime windows.');
baselineResponse = nan(nSites, numel(trialIndex));
earlyResponse = nan(nSites, numel(trialIndex));

fprintf('Sensory d-prime: reading %d trials for %d V4 sites.\n', ...
    numel(trialIndex), nSites);
analysisTimer = tic;
for first = 1:opt.ChunkTrials:numel(trialIndex)
    rows = first:min(first + opt.ChunkTrials - 1, numel(trialIndex));
    firstTrial = trialIndex(rows(1));
    lastTrial = trialIndex(rows(end));
    baseBlock = double(m.ALLMUA(513:768, firstTrial:lastTrial, ...
        baselineSamples));
    earlyBlock = double(m.ALLMUA(513:768, firstTrial:lastTrial, ...
        earlySamples));
    selected = trialIndex(rows) - firstTrial + 1;
    baseRaw = baseBlock(localSites, selected, :);
    earlyRaw = earlyBlock(localSites, selected, :);
    assert(all(isfinite(baseRaw(:))) && all(isfinite(earlyRaw(:))), ...
        'Non-finite sensory MUA in trial chunk %d.', first);
    baselineResponse(:, rows) = mean(baseRaw, 3);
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

difference = earlyResponse - baselineResponse;
sensoryDprime = nan(nSites, 1);
sensoryMeanDifference = nan(nSites, 1);
sensoryWithinStimSD = nan(nSites, 1);
nStimuliUsed = zeros(nSites, 1);
for site = 1:nSites
    stimulusMean = nan(size(onCurve, 2), 1);
    stimulusVariance = nan(size(onCurve, 2), 1);
    for stim = find(onCurve(site, :))
        rows = find(stimulus == stim);
        if numel(rows) < 4
            continue;
        end
        trialDifference = difference(site, rows);
        stimulusMean(stim) = mean(trialDifference);
        stimulusVariance(stim) = var(trialDifference, 0);
    end
    use = isfinite(stimulusMean) & isfinite(stimulusVariance);
    nStimuliUsed(site) = nnz(use);
    if nStimuliUsed(site) < 10
        continue;
    end
    sensoryMeanDifference(site) = mean(stimulusMean(use));
    sensoryWithinStimSD(site) = sqrt(mean(stimulusVariance(use)));
    if sensoryWithinStimSD(site) > 0
        sensoryDprime(site) = ...
            sensoryMeanDifference(site) / sensoryWithinStimSD(site);
    end
end
assert(all(isfinite(sensoryDprime)), ...
    'A selected V4 site has no finite sensory d-prime.');
assert(isequal(nStimuliUsed, previous.nRepeatableStimuli(:)), ...
    'Sensory d-prime and split-half used different stimulus sets.');

low = double(previous.soloistSiteIndex(:));
high = double(previous.choristerSiteIndex(:));
sensorySD = std(sensoryDprime);
assert(sensorySD > 0, 'Sensory d-prime has zero between-site SD.');
caliper = opt.SensoryCaliperSD * sensorySD;
distance = abs(sensoryDprime(low) - sensoryDprime(high)');
cost = distance / sensorySD;
cost(cost > opt.SensoryCaliperSD) = 10 * opt.SensoryCaliperSD;
[pairs, unassignedLow, unassignedHigh] = ...
    matchpairs(cost, opt.SensoryCaliperSD);
pairLow = low(pairs(:, 1));
pairHigh = high(pairs(:, 2));
assert(all(abs(sensoryDprime(pairLow) - sensoryDprime(pairHigh)) ...
    <= caliper + 1e-10), 'Matching violated the sensory caliper.');
assert(numel(unique(pairLow)) == numel(pairLow) && ...
    numel(unique(pairHigh)) == numel(pairHigh), ...
    'A site was reused in matching.');

metricNames = {'Sensory d-prime', 'Prestimulus coupling', ...
    'Attention d-prime', 'Normalized T-D response', ...
    'Pooled attention SD', 'Sensory SNR', ...
    'Early split-half r', 'On-curve stimulus count'};
metric = [sensoryDprime, previous.prestimCoupling(:), ...
    previous.attentionDprime(:), ...
    previous.normalizedTargetMinusDistractor(:), ...
    previous.pooledAttentionSD(:), previous.bestSensorySNR(:), ...
    previous.earlySplitHalfR(:), nStimuliUsed];
groupMedian = nan(2, size(metric, 2));
pPaired = nan(1, size(metric, 2));
pairDifference = nan(numel(pairLow), size(metric, 2));
for k = 1:size(metric, 2)
    groupMedian(:, k) = [median(metric(pairLow, k)); ...
        median(metric(pairHigh, k))];
    pairDifference(:, k) = metric(pairHigh, k) - metric(pairLow, k);
    if numel(pairLow) >= 3
        pPaired(k) = signrank(metric(pairHigh, k), metric(pairLow, k));
    end
end

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.region = 'V4';
OUT.globalSites = sites;
OUT.trialIndex = trialIndex;
OUT.sensoryDprime = sensoryDprime;
OUT.sensoryMeanDifference = sensoryMeanDifference;
OUT.sensoryWithinStimSD = sensoryWithinStimSD;
OUT.nStimuliUsed = nStimuliUsed;
OUT.sensoryDefinition = ['Equal-stimulus-weight mean paired trial difference ' ...
    '(50-150 ms minus -200-0 ms), divided by pooled within-stimulus ' ...
    'trial-difference SD. RF must lie on a nonoverlapping curve; ' ...
    'stimulus needs at least four repeats.'];
OUT.sensoryWindowSampled = [tb(earlySamples(1)), tb(earlySamples(end))];
OUT.baselineWindowSampled = ...
    [tb(baselineSamples(1)), tb(baselineSamples(end))];
OUT.sensoryCaliperSD = opt.SensoryCaliperSD;
OUT.sensoryCaliperRaw = caliper;
OUT.pairLowSiteIndex = pairLow;
OUT.pairHighSiteIndex = pairHigh;
OUT.unassignedLowSiteIndex = low(unassignedLow);
OUT.unassignedHighSiteIndex = high(unassignedHigh);
OUT.metricNames = metricNames;
OUT.metric = metric;
OUT.groupMedian = groupMedian;
OUT.pPaired = pPaired;
OUT.pairDifference = pairDifference;

fprintf('  Sensory d-prime range %.3f to %.3f; SD %.3f.\n', ...
    min(sensoryDprime), max(sensoryDprime), sensorySD);
fprintf('  Caliper %.3f raw (%.2f SD): %d / %d pairs retained.\n', ...
    caliper, opt.SensoryCaliperSD, numel(pairLow), numel(low));
if ~isempty(pairLow)
    fprintf('  Median sensory gap %.3f; max %.3f.\n', ...
        median(abs(pairDifference(:, 1))), ...
        max(abs(pairDifference(:, 1))));
    for k = 1:numel(metricNames)
        fprintf('  %s: low %.3f, high %.3f, paired p %.3g\n', ...
            metricNames{k}, groupMedian(1, k), groupMedian(2, k), ...
            pPaired(k));
    end
end

if opt.MakeFigure && ~isempty(pairLow)
    fig = makeFigure(OUT);
    OUT.figureFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_coupling_sensoryDprime_matched_N.png');
    print(fig, OUT.figureFile, '-dpng', '-r180');
    fprintf('Saved %s\n', OUT.figureFile);
end
if opt.SaveOutputs
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_coupling_sensoryDprime_matched_N.mat');
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [100 100 1120 800]);
displayMetric = [1 2 3 4];
for panel = 1:numel(displayMetric)
    k = displayMetric(panel);
    ax = subplot(2, 2, panel);
    hold(ax, 'on');
    low = OUT.metric(OUT.pairLowSiteIndex, k);
    high = OUT.metric(OUT.pairHighSiteIndex, k);
    for pair = 1:numel(low)
        plot(ax, [1 2], [low(pair), high(pair)], '-', ...
            'Color', [0.73 0.73 0.73], 'LineWidth', 0.8);
    end
    scatter(ax, ones(size(low)), low, 38, [0.31 0.51 0.61], ...
        'filled', 'MarkerFaceAlpha', 0.82);
    scatter(ax, 2 * ones(size(high)), high, 38, ...
        [0.79 0.36 0.24], 'filled', 'MarkerFaceAlpha', 0.82);
    plot(ax, [0.78 1.22], OUT.groupMedian(1, k) * [1 1], ...
        '-k', 'LineWidth', 2.2);
    plot(ax, [1.78 2.22], OUT.groupMedian(2, k) * [1 1], ...
        '-k', 'LineWidth', 2.2);
    xlim(ax, [0.55 2.45]);
    set(ax, 'XTick', [1 2], 'XTickLabel', ...
        {'Soloists', 'Choristers'}, 'FontSize', 12, 'Layer', 'top');
    ylabel(ax, OUT.metricNames{k});
    if panel <= 2
        title(ax, sprintf('Matched medians %.3f vs %.3f', ...
            OUT.groupMedian(1, k), OUT.groupMedian(2, k)));
    else
        title(ax, sprintf('Medians %.3f vs %.3f | paired p = %.2g', ...
            OUT.groupMedian(1, k), OUT.groupMedian(2, k), ...
            OUT.pPaired(k)));
    end
    box(ax, 'off');
    grid(ax, 'on');
end
sgtitle(sprintf(['Nilson V4: coupling groups matched on early sensory ' ...
    'd-prime (%d pairs)'], numel(OUT.pairLowSiteIndex)), ...
    'FontWeight', 'bold');
end
