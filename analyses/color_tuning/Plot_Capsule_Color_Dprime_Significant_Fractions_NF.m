function OUT = Plot_Capsule_Color_Dprime_Significant_Fractions_NF(varargin)
%PLOT_CAPSULE_COLOR_DPRIME_SIGNIFICANT_FRACTIONS_NF Site fractions by area.
p = inputParser;
p.addParameter('RFDataPath', '', @(x) ischar(x) || isstring(x));
p.addParameter('AttentionDataPath', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
rfPath = char(opt.RFDataPath);
if isempty(rfPath)
    rfPath = fullfile(cfg.resultsDir, 'Capsule_RF_color_dprime_early', ...
        'Capsule_RF_color_dprime_early_sites_NF.csv');
end
attentionPath = char(opt.AttentionDataPath);
if isempty(attentionPath)
    attentionPath = fullfile(cfg.resultsDir, ...
        'Capsule_attended_color_dprime_pooled_NF_no_overlap', ...
        'Capsule_attended_color_dprime_sites_NF.csv');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, ...
        'Capsule_color_dprime_significant_fractions_NF');
end
assert(isfile(rfPath) && isfile(attentionPath), ...
    'The RF and overlap-filtered attention site tables must exist.');
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

sources = {readtable(rfPath), readtable(attentionPath)};
measures = {'RF color tuning | 40-240 ms', ...
    'Attended-color preference | 300-500 ms'};
stems = {'RF_color_significant_fraction_NF', ...
    'attended_color_significant_fraction_NF'};
areas = {'V1', 'V4', 'IT'};
colors = [0 159 227; 243 146 0; 227 6 19] / 255;
summary = table('Size', [6 5], ...
    'VariableTypes', {'string', 'string', 'double', 'double', 'double'}, ...
    'VariableNames', {'Measure', 'Area', 'NSites', ...
    'NSignificant', 'PercentSignificant'});

for iMeasure = 1:2
    T = sources{iMeasure};
    assert(all(ismember({'Monkey', 'Area', 'PairedP'}, ...
        T.Properties.VariableNames)), 'Unexpected site table columns.');
    assert(all(ismember(string(T.Monkey), ["Nilson" "Figaro"])) && ...
        all(ismember(string(T.Area), string(areas))), ...
        'Unexpected monkey or area in site table.');
    for iArea = 1:3
        use = string(T.Area) == areas{iArea};
        pValue = double(T.PairedP(use));
        assert(~isempty(pValue) && all(isfinite(pValue)), ...
            '%s %s has missing site p-values.', ...
            measures{iMeasure}, areas{iArea});
        row = (iMeasure - 1) * 3 + iArea;
        summary.Measure(row) = string(measures{iMeasure});
        summary.Area(row) = string(areas{iArea});
        summary.NSites(row) = numel(pValue);
        summary.NSignificant(row) = nnz(pValue < 0.05);
        summary.PercentSignificant(row) = ...
            100 * summary.NSignificant(row) / summary.NSites(row);
    end
end

figurePair = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 700 290]);
for iMeasure = 1:2
    rows = summary((iMeasure - 1) * 3 + (1:3), :);
    ax = axes(figurePair, 'Position', ...
        [0.10 + (iMeasure - 1) * 0.49 0.24 0.36 0.63]);
    plotBars(ax, rows, areas, colors, measures{iMeasure}, ...
        iMeasure == 1);

    figureSingle = figure('Visible', 'off', 'Color', 'w', ...
        'Position', [100 100 350 290]);
    axSingle = axes(figureSingle, 'Position', [0.20 0.24 0.72 0.63]);
    plotBars(axSingle, rows, areas, colors, measures{iMeasure}, true);
    saveFigure(figureSingle, fullfile(outputDir, stems{iMeasure}));
    close(figureSingle);
end
annotation(figurePair, 'textbox', [0.22 0.01 0.60 0.07], ...
    'String', 'Paired p < 0.05, uncorrected; Nilson + Figaro', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontName', 'Arial', 'FontSize', 8);
saveFigure(figurePair, fullfile(outputDir, ...
    'Capsule_color_significant_fractions_pair_NF'));
close(figurePair);
writetable(summary, fullfile(outputDir, ...
    'Capsule_color_significant_fractions_summary_NF.csv'));
OUT = struct('summary', summary, 'rfDataPath', rfPath, ...
    'attentionDataPath', attentionPath, ...
    'significance', 'Uncorrected paired site p < 0.05.');
end

function plotBars(ax, rows, areas, colors, panelTitle, showYLabel)
hold(ax, 'on');
for iArea = 1:3
    bar(ax, iArea, rows.PercentSignificant(iArea), 0.64, ...
        'FaceColor', colors(iArea, :), 'EdgeColor', 'none');
    text(ax, iArea, rows.PercentSignificant(iArea) + 2.0, ...
        sprintf('%d/%d', rows.NSignificant(iArea), rows.NSites(iArea)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontName', 'Arial', 'FontSize', 8);
end
set(ax, 'XTick', 1:3, 'XTickLabel', areas, 'YTick', 0:20:80, ...
    'FontName', 'Arial', 'FontSize', 9, 'TickDir', 'out', 'Box', 'off');
xlim(ax, [0.4 3.6]);
ylim(ax, [0 80]);
if showYLabel
    ylabel(ax, 'Significant sites (%)');
else
    set(ax, 'YTickLabel', []);
end
title(ax, panelTitle, 'FontWeight', 'normal', 'FontSize', 9);
end

function saveFigure(fig, basePath)
set(fig, 'PaperPositionMode', 'auto');
print(fig, [basePath '.svg'], '-dsvg');
print(fig, [basePath '.png'], '-dpng', '-r180');
end
