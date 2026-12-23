function OUT = Plot_Capsule_RF_Color_Dprime_Dots_NF(varargin)
%PLOT_CAPSULE_RF_COLOR_DPRIME_DOTS_NF Compact display of saved site estimates.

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
values = double(T.YellowMinusPurpleDprime);
assert(all(isfinite(values)), 'Nonfinite d-prime in saved site table.');
monkeys = string(T.Monkey);
areas = string(T.Area);
areaNames = {'V1', 'V4', 'IT'};
monkeyNames = {'Nilson', 'Figaro'};
assert(all(ismember(monkeys, string(monkeyNames))) && ...
    all(ismember(areas, string(areaNames))), 'Unexpected group in site table.');

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 1110 560]);
ax = axes(fig, 'Position', [0.24 0.17 0.69 0.73]);
hold(ax, 'on');
xline(ax, 0, 'Color', [0.33 0.33 0.33], 'LineWidth', 0.9);

OUT = table('Size', [6 6], ...
    'VariableTypes', {'string', 'string', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'Area', 'Monkey', 'NSites', 'NSignificant', ...
    'MedianDprime', 'IQRWidth'});
labels = cell(6, 1);
for iArea = 1:3
    for iMonkey = 1:2
        row = (iArea - 1) * 2 + iMonkey;
        y0 = 7 - row;
        use = areas == areaNames{iArea} & monkeys == monkeyNames{iMonkey};
        x = values(use);
        pValue = double(T.PairedP(use));
        sig = isfinite(pValue) & pValue < 0.05;
        assert(~isempty(x), '%s %s has no sites.', ...
            monkeyNames{iMonkey}, areaNames{iArea});

        % Spread coincident estimates vertically, without moving their x values.
        offset = compactOffsets(x);
        scatter(ax, x(~sig), y0 + offset(~sig), 14, [0.72 0.74 0.76], ...
            'filled', 'MarkerFaceAlpha', 0.65, 'MarkerEdgeAlpha', 0.65);
        scatter(ax, x(sig & x < 0), y0 + offset(sig & x < 0), ...
            15, [0.45 0.26 0.62], 'filled', ...
            'MarkerFaceAlpha', 0.85, 'MarkerEdgeAlpha', 0.85);
        scatter(ax, x(sig & x >= 0), y0 + offset(sig & x >= 0), ...
            15, [0.74 0.53 0.02], 'filled', ...
            'MarkerFaceAlpha', 0.85, 'MarkerEdgeAlpha', 0.85);

        quartiles = prctile(x, [25 50 75]);
        summaryY = y0 - 0.32;
        plot(ax, quartiles([1 3]), [summaryY summaryY], '-', ...
            'Color', [0.16 0.16 0.16], 'LineWidth', 2.2);
        plot(ax, quartiles(2), summaryY, 'd', 'MarkerSize', 5, ...
            'MarkerFaceColor', [0.16 0.16 0.16], ...
            'MarkerEdgeColor', [0.16 0.16 0.16]);

        labels{row} = sprintf('%s  %s', areaNames{iArea}, monkeyNames{iMonkey});
        OUT.Area(row) = string(areaNames{iArea});
        OUT.Monkey(row) = string(monkeyNames{iMonkey});
        OUT.NSites(row) = numel(x);
        OUT.NSignificant(row) = nnz(sig);
        OUT.MedianDprime(row) = quartiles(2);
        OUT.IQRWidth(row) = quartiles(3) - quartiles(1);
        text(ax, 1.26, y0, sprintf('n = %d  (%d sig.)', ...
            numel(x), nnz(sig)), 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'middle', 'FontSize', 10);
    end
end

set(ax, 'YTick', 1:6, 'YTickLabel', flipud(labels), ...
    'XTick', -1:0.5:1, 'FontName', 'Arial', 'FontSize', 11, ...
    'TickDir', 'out', 'Box', 'off');
xlim(ax, [-1.2 1.72]);
ylim(ax, [0.35 6.45]);
xlabel(ax, 'Yellow - purple d'' at RF (40-240 ms)');
title(ax, 'Capsule color preference by recording site', ...
    'FontWeight', 'normal');
hLegend = gobjects(1, 4);
hLegend(1) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.72 0.74 0.76], ...
    'MarkerEdgeColor', 'none', 'DisplayName', 'Not significant');
hLegend(2) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.45 0.26 0.62], ...
    'MarkerEdgeColor', 'none', 'DisplayName', 'Purple, p < 0.05');
hLegend(3) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.74 0.53 0.02], ...
    'MarkerEdgeColor', 'none', 'DisplayName', 'Yellow, p < 0.05');
hLegend(4) = plot(ax, nan, nan, '-d', 'Color', [0.16 0.16 0.16], ...
    'MarkerFaceColor', [0.16 0.16 0.16], ...
    'DisplayName', 'Median and middle 50%');
legend(ax, hLegend, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off');

basePath = fullfile(outputDir, 'Capsule_RF_color_dprime_early_dots_NF');
set(fig, 'PaperPositionMode', 'auto');
print(fig, [basePath '.svg'], '-dsvg');
print(fig, [basePath '.png'], '-dpng', '-r180');
close(fig);
disp(OUT);
end

function offset = compactOffsets(x)
offset = zeros(size(x));
bin = floor(x / 0.025);
uniqueBins = unique(bin);
for iBin = 1:numel(uniqueBins)
    indices = find(bin == uniqueBins(iBin));
    [~, order] = sort(x(indices));
    indices = indices(order);
    offset(indices) = linspace(-0.24, 0.24, numel(indices));
end
end
