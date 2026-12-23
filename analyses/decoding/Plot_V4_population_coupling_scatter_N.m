function H = Plot_V4_population_coupling_scatter_N()
%PLOT_V4_POPULATION_COUPLING_SCATTER_N Compare coupling across windows.

cfg = config();
resultFile = fullfile(cfg.repoRoot, 'results', ...
    'V4_population_coupling_N.mat');
data = load(resultFile, 'OUT');
R = data.OUT;
pre = R.prestim.r(:);
late = R.lateOnCurve.r(:);
use = isfinite(pre) & isfinite(late);
pre = pre(use);
late = late(use);
assert(numel(pre) >= 3, 'Need at least three matched V4 sites.');

[r, p] = corr(pre, late, 'Type', 'Pearson');
coeff = polyfit(pre, late, 1);
xFit = linspace(min(pre), max(pre), 100);
yFit = polyval(coeff, xFit);

fig = figure('Color', 'w', 'Position', [100 100 760 650]);
ax = axes(fig);
scatter(ax, pre, late, 42, [0.76 0.36 0.25], 'filled', ...
    'MarkerFaceAlpha', 0.7, 'MarkerEdgeColor', 'w', ...
    'MarkerEdgeAlpha', 0.5);
hold(ax, 'on');
plot(ax, xFit, yFit, '-', 'Color', [0.15 0.24 0.28], ...
    'LineWidth', 2.5);
xlabel(ax, sprintf('Before stimulus (%g to %g ms), r', ...
    R.windowSampled(1, :)));
ylabel(ax, sprintf('On curve (%g to %g ms), r', ...
    R.windowSampled(2, :)));
title(ax, sprintf(['V4 population coupling across %d sites\n' ...
    'Pearson r = %.3f, R^2 = %.3f, p = %.2g'], ...
    numel(pre), r, r^2, p));
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 13, 'Layer', 'top');

figureFile = fullfile(cfg.repoRoot, 'results', ...
    'V4_population_coupling_scatter_N.png');
print(fig, figureFile, '-dpng', '-r180');
H = struct('figure', fig, 'axes', ax, 'resultFile', resultFile, ...
    'figureFile', figureFile, 'r', r, 'p', p, 'nSites', numel(pre));
fprintf('Saved %s\n', figureFile);
end
