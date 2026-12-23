function OUT = Plot_Capsule_RF_Color_Dprime_Beeswarm_Pooled_NF(varargin)
%PLOT_CAPSULE_RF_COLOR_DPRIME_BEESWARM_POOLED_NF Pooled site-level color d-primes.

p = inputParser;
p.addParameter('DataPath', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
opt = p.Results;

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

OUT = table('Size', [3 6], ...
    'VariableTypes', {'string', 'double', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'Area', 'NSites', 'NNilson', 'NFigaro', ...
    'NSignificant', 'MedianDprime'});
figureAll = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [90 90 1200 530]);
for iArea = 1:3
    area = areaNames{iArea};
    use = areas == area;
    y = values(use);
    pValue = pValues(use);
    nNilson = nnz(use & monkeys == "Nilson");
    nFigaro = nnz(use & monkeys == "Figaro");
    assert(numel(y) == nNilson + nFigaro && nNilson > 0 && nFigaro > 0, ...
        '%s pooled counts do not match the monkey-specific counts.', area);
    OUT.Area(iArea) = string(area);
    OUT.NSites(iArea) = numel(y);
    OUT.NNilson(iArea) = nNilson;
    OUT.NFigaro(iArea) = nFigaro;
    OUT.NSignificant(iArea) = nnz(isfinite(pValue) & pValue < 0.05);
    OUT.MedianDprime(iArea) = median(y);

    ax = axes(figureAll, 'Position', ...
        [0.075 + (iArea - 1) * 0.306, 0.20, 0.265, 0.68]);
    plotArea(ax, y, pValue, area, iArea == 1);

    figureSingle = figure('Visible', 'off', 'Color', 'w', ...
        'Position', [90 90 470 530]);
    axSingle = axes(figureSingle, 'Position', [0.17 0.20 0.74 0.68]);
    plotArea(axSingle, y, pValue, area, true);
    saveFigure(figureSingle, fullfile(outputDir, sprintf( ...
        'Capsule_RF_color_dprime_early_beeswarm_%s_pooled_NF', area)));
    close(figureSingle);
end
annotation(figureAll, 'textbox', [0.14 0.93 0.75 0.05], ...
    'String', 'Capsule color at RF | Nilson + Figaro | 40-240 ms', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontName', 'Arial', 'FontSize', 12);
saveFigure(figureAll, fullfile(outputDir, ...
    'Capsule_RF_color_dprime_early_beeswarm_pooled_NF'));
close(figureAll);
disp(OUT);
end

function plotArea(ax, y, pValue, area, showYAxis)
hold(ax, 'on');
yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.8);
significant = isfinite(pValue) & pValue < 0.05;
colors = repmat([0.74 0.75 0.76], numel(y), 1);
colors(significant & y < 0, :) = repmat([0.45 0.26 0.62], ...
    nnz(significant & y < 0), 1);
colors(significant & y > 0, :) = repmat([0.74 0.53 0.02], ...
    nnz(significant & y > 0), 1);
points = swarmchart(ax, ones(size(y)), y, 18, colors, 'filled');
points.XJitterWidth = 0.62;
points.MarkerFaceAlpha = 0.85;
points.MarkerEdgeAlpha = 0.85;

q = prctile(y, [25 50 75]);
iqrWidth = q(3) - q(1);
lowWhisker = min(y(y >= q(1) - 1.5 * iqrWidth));
highWhisker = max(y(y <= q(3) + 1.5 * iqrWidth));
boxX = 1.58;
boxWidth = 0.24;
plot(ax, [boxX boxX], [lowWhisker highWhisker], 'k-', 'LineWidth', 0.9);
plot(ax, boxX + [-0.055 0.055], [lowWhisker lowWhisker], ...
    'k-', 'LineWidth', 0.9);
plot(ax, boxX + [-0.055 0.055], [highWhisker highWhisker], ...
    'k-', 'LineWidth', 0.9);
rectangle(ax, 'Position', [boxX - boxWidth / 2, q(1), ...
    boxWidth, q(3) - q(1)], 'FaceColor', [1 1 1], ...
    'EdgeColor', 'k', 'LineWidth', 1);
plot(ax, boxX + [-boxWidth / 2 boxWidth / 2], ...
    [q(2) q(2)], 'k-', 'LineWidth', 1.5);

xlim(ax, [0.58 1.82]);
ylim(ax, [-1.2 1.2]);
set(ax, 'XTick', [1 boxX], 'XTickLabel', {'Sites', 'Median/IQR'}, ...
    'YTick', -1:0.5:1, 'FontName', 'Arial', 'FontSize', 10, ...
    'TickDir', 'out', 'Box', 'off');
if showYAxis
    ylabel(ax, 'Yellow - purple d''');
else
    set(ax, 'YTickLabel', []);
end
title(ax, sprintf('%s | n = %d', area, numel(y)), 'FontWeight', 'normal');

h = gobjects(1, 3);
h(1) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.74 0.75 0.76], ...
    'MarkerEdgeColor', 'none');
h(2) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.45 0.26 0.62], ...
    'MarkerEdgeColor', 'none');
h(3) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.74 0.53 0.02], ...
    'MarkerEdgeColor', 'none');
legend(ax, h, {'Not significant', 'Purple, p < 0.05', ...
    'Yellow, p < 0.05'}, 'Location', 'southoutside', ...
    'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8);
end

function saveFigure(fig, basePath)
set(fig, 'PaperPositionMode', 'auto');
print(fig, [basePath '.svg'], '-dsvg');
print(fig, [basePath '.png'], '-dpng', '-r180');
end
