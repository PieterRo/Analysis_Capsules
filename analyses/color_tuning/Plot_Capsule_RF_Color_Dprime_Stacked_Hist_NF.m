function OUT = Plot_Capsule_RF_Color_Dprime_Stacked_Hist_NF(varargin)
%PLOT_CAPSULE_RF_COLOR_DPRIME_STACKED_HIST_NF Pooled, vertically stacked histograms.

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
areaNames = {'V1', 'V4', 'IT'};
areas = string(T.Area);
monkeys = string(T.Monkey);
values = double(T.YellowMinusPurpleDprime);
pValues = double(T.PairedP);
assert(all(isfinite(values)) && ...
    all(ismember(areas, string(areaNames))) && ...
    all(ismember(monkeys, ["Nilson" "Figaro"])), ...
    'Site table contains nonfinite values or unexpected groups.');

edges = -1.2:0.05:1.2;
centers = (edges(1:end-1) + edges(2:end)) / 2;
counts = zeros(numel(centers), 3, 3);
OUT = table('Size', [3 5], ...
    'VariableTypes', {'string', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'Area', 'NSites', 'NNilson', 'NFigaro', 'NSignificant'});
for iArea = 1:3
    area = areaNames{iArea};
    use = areas == area;
    x = values(use);
    pValue = pValues(use);
    sig = isfinite(pValue) & pValue < 0.05;
    counts(:, 1, iArea) = histcounts(x(~sig), edges)';
    counts(:, 2, iArea) = histcounts(x(sig & x < 0), edges)';
    counts(:, 3, iArea) = histcounts(x(sig & x > 0), edges)';
    assert(sum(counts(:, :, iArea), 'all') == numel(x), ...
        '%s histogram omits sites.', area);
    OUT.Area(iArea) = string(area);
    OUT.NSites(iArea) = numel(x);
    OUT.NNilson(iArea) = nnz(use & monkeys == "Nilson");
    OUT.NFigaro(iArea) = nnz(use & monkeys == "Figaro");
    OUT.NSignificant(iArea) = nnz(sig);
    assert(OUT.NSites(iArea) == OUT.NNilson(iArea) + OUT.NFigaro(iArea), ...
        '%s pooled count differs from the two monkey counts.', area);
end

yMax = ceil(max(sum(counts, 2), [], 'all') / 20) * 20;
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [80 80 1050 560]);
for iArea = 1:3
    ax = axes(fig, 'Position', [0.12, 0.69 - (iArea - 1) * 0.255, ...
        0.83, 0.17]);
    bars = bar(ax, centers, counts(:, :, iArea), 1, 'stacked', ...
        'EdgeColor', 'none');
    bars(1).FaceColor = [0.80 0.81 0.82];
    bars(2).FaceColor = [0.45 0.26 0.62];
    bars(3).FaceColor = [0.74 0.53 0.02];
    hold(ax, 'on');
    xline(ax, 0, 'Color', [0.28 0.28 0.28], 'LineWidth', 0.8);
    xlim(ax, [edges(1) edges(end)]);
    ylim(ax, [0 yMax]);
    set(ax, 'XTick', -1:0.5:1, 'FontName', 'Arial', 'FontSize', 10, ...
        'TickDir', 'out', 'Box', 'off');
    if iArea < 3
        set(ax, 'XTickLabel', []);
    else
        xlabel(ax, 'Yellow - purple d'' at RF');
    end
    ylabel(ax, 'Sites');
    title(ax, sprintf('%s | n = %d (%d significant)', ...
        areaNames{iArea}, OUT.NSites(iArea), OUT.NSignificant(iArea)), ...
        'FontWeight', 'normal', 'FontSize', 11);
end
annotation(fig, 'textbox', [0.2 0.92 0.6 0.05], ...
    'String', 'Capsule color at RF | Nilson + Figaro | 40-240 ms', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontName', 'Arial', 'FontSize', 12);
leg = legend(ax, bars, {'Not significant', 'Purple, p < 0.05', ...
    'Yellow, p < 0.05'}, 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontSize', 10);
set(leg, 'Units', 'normalized', 'Position', [0.32 0.025 0.42 0.04]);

basePath = fullfile(outputDir, ...
    'Capsule_RF_color_dprime_early_stacked_hist_pooled_NF');
set(fig, 'PaperPositionMode', 'auto');
print(fig, [basePath '.svg'], '-dsvg');
print(fig, [basePath '.png'], '-dpng', '-r180');
close(fig);
disp(OUT);
end
