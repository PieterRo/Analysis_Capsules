function OUT = Match_V4_coupling_on_SNR_N(varargin)
%MATCH_V4_COUPLING_ON_SNR_N Match low/high-coupling V4 sites by sensory SNR.

p = inputParser;
p.addParameter('SNRCaliperSD', 0.2, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
data = load(fullfile(cfg.repoRoot, 'results', ...
    'V4_choristers_soloists_N.mat'), 'OUT');
source = data.OUT;
sites = double(source.globalSites(:));
snr = double(source.bestSensorySNR(:));
low = double(source.soloistSiteIndex(:));
high = double(source.choristerSiteIndex(:));
assert(all(isfinite(snr)) && numel(low) == numel(high) && ...
    isempty(intersect(low, high)), 'Invalid V4 SNR or coupling groups.');

snrSD = std(snr);
assert(snrSD > 0, 'Sensory SNR has zero between-site SD.');
caliper = opt.SNRCaliperSD * snrSD;
distance = abs(snr(low) - snr(high)');
cost = distance / snrSD;
cost(cost > opt.SNRCaliperSD) = 10 * opt.SNRCaliperSD;
[pairs, unassignedLow, unassignedHigh] = ...
    matchpairs(cost, opt.SNRCaliperSD);
pairLow = low(pairs(:, 1));
pairHigh = high(pairs(:, 2));
assert(all(abs(snr(pairLow) - snr(pairHigh)) <= caliper + 1e-10), ...
    'Matching violated the SNR caliper.');
assert(numel(unique(pairLow)) == numel(pairLow) && ...
    numel(unique(pairHigh)) == numel(pairHigh), ...
    'A V4 site was reused in matching.');

metricNames = {'Sensory SNR', 'Prestimulus coupling', ...
    'Attention d-prime', 'Normalized T-D response', ...
    'Pooled attention SD', 'Early response split-half r', ...
    'On-curve stimulus count'};
metric = [snr, source.prestimCoupling(:), ...
    source.attentionDprime(:), ...
    source.normalizedTargetMinusDistractor(:), ...
    source.pooledAttentionSD(:), source.earlySplitHalfR(:), ...
    source.nRepeatableStimuli(:)];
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
OUT.snrDefinition = ['Maximum early/late yellow/purple on-curve ' ...
    '(mean evoked minus spontaneous mean) / spontaneous SD.'];
OUT.snrCaliperSD = opt.SNRCaliperSD;
OUT.snrCaliperRaw = caliper;
OUT.pairLowSiteIndex = pairLow;
OUT.pairHighSiteIndex = pairHigh;
OUT.unassignedLowSiteIndex = low(unassignedLow);
OUT.unassignedHighSiteIndex = high(unassignedHigh);
OUT.metricNames = metricNames;
OUT.metric = metric;
OUT.groupMedian = groupMedian;
OUT.pPaired = pPaired;
OUT.pairDifference = pairDifference;

fprintf('V4 SNR matching: %.3f SNR caliper (%.2f SD), %d/%d pairs.\n', ...
    caliper, opt.SNRCaliperSD, numel(pairLow), numel(low));
if ~isempty(pairLow)
    fprintf('  Median SNR gap %.3f; maximum gap %.3f.\n', ...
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
        'V4_coupling_SNR_matched_N.png');
    print(fig, OUT.figureFile, '-dpng', '-r180');
    fprintf('Saved %s\n', OUT.figureFile);
end
if opt.SaveOutputs
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_coupling_SNR_matched_N.mat');
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [100 100 1120 800]);
for panel = 1:4
    ax = subplot(2, 2, panel);
    low = OUT.metric(OUT.pairLowSiteIndex, panel);
    high = OUT.metric(OUT.pairHighSiteIndex, panel);
    hold(ax, 'on');
    for pair = 1:numel(low)
        plot(ax, [1 2], [low(pair), high(pair)], '-', ...
            'Color', [0.73 0.73 0.73], 'LineWidth', 0.8);
    end
    scatter(ax, ones(size(low)), low, 38, [0.31 0.51 0.61], ...
        'filled', 'MarkerFaceAlpha', 0.82);
    scatter(ax, 2 * ones(size(high)), high, 38, ...
        [0.79 0.36 0.24], 'filled', 'MarkerFaceAlpha', 0.82);
    plot(ax, [0.78 1.22], OUT.groupMedian(1, panel) * [1 1], ...
        '-k', 'LineWidth', 2.2);
    plot(ax, [1.78 2.22], OUT.groupMedian(2, panel) * [1 1], ...
        '-k', 'LineWidth', 2.2);
    xlim(ax, [0.55 2.45]);
    set(ax, 'XTick', [1 2], 'XTickLabel', ...
        {'Soloists', 'Choristers'}, 'FontSize', 12, 'Layer', 'top');
    ylabel(ax, OUT.metricNames{panel});
    if panel <= 2
        title(ax, sprintf('Matched medians %.3f vs %.3f', ...
            OUT.groupMedian(1, panel), OUT.groupMedian(2, panel)));
    else
        title(ax, sprintf('Medians %.3f vs %.3f | paired p = %.2g', ...
            OUT.groupMedian(1, panel), OUT.groupMedian(2, panel), ...
            OUT.pPaired(panel)));
    end
    grid(ax, 'on');
    box(ax, 'off');
end
sgtitle(sprintf('Nilson V4: prestimulus coupling groups matched on SNR (%d pairs)', ...
    numel(OUT.pairLowSiteIndex)), 'FontWeight', 'bold');
end
