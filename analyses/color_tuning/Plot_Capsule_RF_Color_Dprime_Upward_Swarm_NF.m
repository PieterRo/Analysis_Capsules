function OUT = Plot_Capsule_RF_Color_Dprime_Upward_Swarm_NF(varargin)
%PLOT_CAPSULE_RF_COLOR_DPRIME_UPWARD_SWARM_NF One-sided pooled site swarms.

p = inputParser;
p.addParameter('DataPath', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('Loose', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
cutoff = 0.5;

cfg = config();
dataPath = char(opt.DataPath);
if isempty(dataPath)
    dataPath = fullfile(cfg.resultsDir, 'Capsule_RF_color_dprime_early', ...
        'Capsule_RF_color_dprime_early_sites_NF.csv');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fileparts(dataPath);
end
assert(exist(dataPath, 'file') == 2, 'Site table not found: %s', dataPath);
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

T = readtable(dataPath);
required = {'Monkey', 'Area', 'YellowMinusPurpleDprime', 'PairedP'};
assert(all(ismember(required, T.Properties.VariableNames)), ...
    'Site table lacks required columns.');
monkeys = string(T.Monkey);
areas = string(T.Area);
values = double(T.YellowMinusPurpleDprime);
pValues = double(T.PairedP);
areaNames = {'V1', 'V4', 'IT'};
assert(all(isfinite(values)) && ...
    all(ismember(monkeys, ["Nilson" "Figaro"])) && ...
    all(ismember(areas, string(areaNames))), ...
    'Site table contains nonfinite values or unexpected groups.');

if opt.Loose
    densities = cell(3, 1);
    for iArea = 1:3
        x = values(areas == areaNames{iArea});
        x = max(-cutoff, min(cutoff, x));
        densities{iArea} = sum(exp(-0.5 * ((x - x') / 0.035).^2), 2);
    end
    maxDensity = max(cellfun(@max, densities));
end

if opt.Loose
    figurePosition = [80 80 700 560];
    axesPosition = [0.20 0.21 0.72 0.69];
else
    figurePosition = [80 80 1050 560];
    axesPosition = [0.15 0.21 0.80 0.69];
end
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', figurePosition);
ax = axes(fig, 'Position', axesPosition);
hold(ax, 'on');
xline(ax, 0, 'Color', [0.45 0.45 0.45], 'LineWidth', 0.8);

OUT = table('Size', [3 8], ...
    'VariableTypes', {'string', 'double', 'double', 'double', 'double', ...
    'double', 'double', 'double'}, ...
    'VariableNames', {'Area', 'NSites', 'NNilson', 'NFigaro', ...
    'NSignificant', 'NLeftCapped', 'NRightCapped', 'MaxOffsetPixels'});
labels = cell(3, 1);
for iArea = 1:3
    area = areaNames{iArea};
    use = areas == area;
    x = values(use);
    pValue = pValues(use);
    significant = isfinite(pValue) & pValue < 0.05;
    yBase = 4 - iArea;
    if opt.Loose
        [xDisplay, yOffset] = looseUpward( ...
            x, densities{iArea}, maxDensity, 20261015 + iArea, cutoff);
        y = yBase + yOffset;
        yPixels = yOffset * 125;
        markerSize = 21 * 1.3^2;
    else
        xDisplay = x;
        yPixels = packUpward(x, 350, 3.0);
        y = yBase + yPixels / 125;
        markerSize = 5;
    end
    assert(max(y - yBase) < 0.95, ...
        '%s swarm would overlap the row above (%.1f px).', ...
        area, max(yPixels));

    if opt.Loose
        baselineLimits = [-0.6 0.6];
    else
        baselineLimits = [-1.2 1.2];
    end
    plot(ax, baselineLimits, [yBase yBase], '-', ...
        'Color', [0.82 0.82 0.82], 'LineWidth', 0.6);
    scatter(ax, xDisplay(~significant), y(~significant), markerSize, ...
        [0.72 0.74 0.76], 'filled');
    scatter(ax, xDisplay(significant & x < 0), y(significant & x < 0), ...
        markerSize, [0.45 0.26 0.62], 'filled');
    scatter(ax, xDisplay(significant & x > 0), y(significant & x > 0), ...
        markerSize, [0.74 0.53 0.02], 'filled');

    quartiles = prctile(x, [25 50 75]);
    summaryY = yBase - 0.13;
    plot(ax, quartiles([1 3]), [summaryY summaryY], '-', ...
        'Color', [0.16 0.16 0.16], 'LineWidth', 2.2);
    plot(ax, quartiles(2), summaryY, 'd', 'MarkerSize', 5, ...
        'MarkerFaceColor', [0.16 0.16 0.16], ...
        'MarkerEdgeColor', [0.16 0.16 0.16]);

    OUT.Area(iArea) = string(area);
    OUT.NSites(iArea) = numel(x);
    OUT.NNilson(iArea) = nnz(use & monkeys == "Nilson");
    OUT.NFigaro(iArea) = nnz(use & monkeys == "Figaro");
    OUT.NSignificant(iArea) = nnz(significant);
    OUT.NLeftCapped(iArea) = nnz(x < -cutoff);
    OUT.NRightCapped(iArea) = nnz(x > cutoff);
    OUT.MaxOffsetPixels(iArea) = max(yPixels);
    if opt.Loose
        if OUT.NLeftCapped(iArea) > 0
            text(ax, -cutoff, yBase + max(yOffset(x < -cutoff)) + 0.09, ...
                sprintf('n=%d', OUT.NLeftCapped(iArea)), ...
                'HorizontalAlignment', 'center', 'FontSize', 8, ...
                'Color', [0.30 0.30 0.30]);
        end
        if OUT.NRightCapped(iArea) > 0
            text(ax, cutoff, yBase + max(yOffset(x > cutoff)) + 0.09, ...
                sprintf('n=%d', OUT.NRightCapped(iArea)), ...
                'HorizontalAlignment', 'center', 'FontSize', 8, ...
                'Color', [0.30 0.30 0.30]);
        end
    end
    assert(OUT.NSites(iArea) == OUT.NNilson(iArea) + OUT.NFigaro(iArea), ...
        '%s pooled count differs from monkey-specific counts.', area);
    labels{iArea} = sprintf('%s   n = %d', area, numel(x));
end

set(ax, 'YTick', 1:3, 'YTickLabel', flipud(labels), ...
    'FontName', 'Arial', 'FontSize', 11, ...
    'TickDir', 'out', 'Box', 'off');
if opt.Loose
    xlim(ax, [-0.6 0.6]);
    set(ax, 'XTick', [-0.5 -0.25 0 0.25 0.5], ...
        'XTickLabel', {'< -0.5', '-0.25', '0', '0.25', '> 0.5'});
else
    xlim(ax, [-1.2 1.2]);
    set(ax, 'XTick', -1:0.5:1);
end
ylim(ax, [0.75 3.98]);
xlabel(ax, 'Yellow - purple d'' at RF');
if opt.Loose
    plotTitle = 'Capsule color at RF | Nilson + Figaro | 40-240 ms | grouped tails';
else
    plotTitle = 'Capsule color at RF | Nilson + Figaro | 40-240 ms';
end
title(ax, plotTitle, ...
    'FontWeight', 'normal');

h = gobjects(1, 4);
h(1) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.72 0.74 0.76], ...
    'MarkerEdgeColor', 'none');
h(2) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.45 0.26 0.62], ...
    'MarkerEdgeColor', 'none');
h(3) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.74 0.53 0.02], ...
    'MarkerEdgeColor', 'none');
h(4) = plot(ax, nan, nan, '-d', 'Color', [0.16 0.16 0.16], ...
    'MarkerFaceColor', [0.16 0.16 0.16]);
legend(ax, h, {'Not significant', 'Purple, p < 0.05', ...
    'Yellow, p < 0.05', 'Median and middle 50%'}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontSize', 9);

if opt.Loose
    basename = 'Capsule_RF_color_dprime_early_loose_swarm_capped05_pooled_NF';
else
    basename = 'Capsule_RF_color_dprime_early_upward_swarm_pooled_NF';
end
basePath = fullfile(outputDir, basename);
set(fig, 'PaperPositionMode', 'auto');
print(fig, [basePath '.svg'], '-dsvg');
print(fig, [basePath '.png'], '-dpng', '-r180');
close(fig);
disp(OUT);
end

function [xDisplay, yOffset] = looseUpward(x, density, maxDensity, seed, cutoff)
% Display-only jitter; the site d-primes and summaries remain unchanged.
x = x(:);
n = numel(x);
stream = RandStream('mt19937ar', 'Seed', seed);
u = rand(stream, n, 1);
v = rand(stream, n, 1);
height = 0.75 * ((density - 1) / (maxDensity - 1)).^0.58;
yOffset = height .* (0.05 + 0.95 * u);
xDisplay = x + 0.012 * (v - 0.5);
middle = x >= -cutoff & x <= cutoff;
xDisplay(middle) = max(-cutoff + 0.012, ...
    min(cutoff - 0.012, xDisplay(middle)));
for side = [-1 1]
    capped = side * x > cutoff;
    xDisplay(capped) = side * cutoff;
    yOffset(capped) = 0.06 + (0:nnz(capped)-1)' * 0.07;
end
end

function yPixels = packUpward(x, pixelsPerUnit, markerDiameterPixels)
% Place each site at the lowest nonoverlapping height, without changing d'.
x = x(:);
xPixels = x * pixelsPerUnit;
yPixels = zeros(size(x));
[~, order] = sort(xPixels);
for i = 1:numel(order)
    current = order(i);
    earlier = order(1:i-1);
    dx = abs(xPixels(current) - xPixels(earlier));
    nearby = earlier(dx < markerDiameterPixels);
    dx = dx(dx < markerDiameterPixels);
    clearance = sqrt(markerDiameterPixels^2 - dx.^2);
    candidate = 0;
    while true
        collision = abs(candidate - yPixels(nearby)) < clearance - 1e-8;
        if ~any(collision)
            break;
        end
        candidate = min(yPixels(nearby(collision)) + clearance(collision)) + 1e-6;
    end
    yPixels(current) = candidate;
end
end
