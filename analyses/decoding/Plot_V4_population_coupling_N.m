function H = Plot_V4_population_coupling_N()
%PLOT_V4_POPULATION_COUPLING_N Plot Nilson V4 site-coupling distributions.

cfg = config();
resultFile = fullfile(cfg.repoRoot, 'results', ...
    'V4_population_coupling_N.mat');
data = load(resultFile, 'OUT');
R = data.OUT;
pre = R.prestim.r(:);
late = R.lateOnCurve.r(:);
assert(numel(pre) == numel(R.globalSites) && numel(late) == numel(pre), ...
    'The two windows must have one correlation per V4 site.');

pre = pre(isfinite(pre));
late = late(isfinite(late));
allR = [pre; late];
assert(~isempty(pre) && ~isempty(late), 'No finite correlations to plot.');
binWidth = 0.025;
edges = (floor(min(allR) / binWidth):ceil(max(allR) / binWidth)) * ...
    binWidth;
if numel(edges) < 2
    edges = [min(allR) - binWidth / 2, min(allR) + binWidth / 2];
end
countsPre = histcounts(pre, edges);
countsLate = histcounts(late, edges);
yMax = 1.15 * max([countsPre, countsLate]);

fig = figure('Color', 'w', 'Position', [100 100 1150 500]);
axPre = subplot(1, 2, 1);
plotPanel(axPre, pre, edges, yMax, [0.27 0.48 0.56], ...
    sprintf('Before stimulus: %g to %g ms', R.windowSampled(1, :)));
axLate = subplot(1, 2, 2);
plotPanel(axLate, late, edges, yMax, [0.76 0.36 0.25], ...
    sprintf('On curve: %g to %g ms', R.windowSampled(2, :)));
sgtitle(sprintf('Nilson V4 population coupling across %d sites', ...
    numel(R.globalSites)), 'FontWeight', 'bold');

figureFile = fullfile(cfg.repoRoot, 'results', ...
    'V4_population_coupling_N.png');
print(fig, figureFile, '-dpng', '-r180');
H = struct('figure', fig, 'axPre', axPre, 'axLate', axLate, ...
    'resultFile', resultFile, 'figureFile', figureFile);
fprintf('Saved %s\n', figureFile);
end

function plotPanel(ax, values, edges, yMax, color, panelTitle)
histogram(ax, values, edges, 'FaceColor', color, ...
    'EdgeColor', 'w', 'FaceAlpha', 0.9);
hold(ax, 'on');
xline(ax, 0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.3);
medianR = median(values);
xline(ax, medianR, '-', 'Color', [0.12 0.12 0.12], 'LineWidth', 2);
title(ax, sprintf('%s | N = %d | median r = %.3f', ...
    panelTitle, numel(values), medianR));
xlabel(ax, 'Correlation with other V4 sites, r');
ylabel(ax, 'Number of sites');
xlim(ax, [edges(1), edges(end)]);
ylim(ax, [0, yMax]);
box(ax, 'off');
grid(ax, 'on');
set(ax, 'FontSize', 12, 'Layer', 'top');
end
