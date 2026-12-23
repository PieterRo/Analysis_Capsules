function OUT = Plot_Capsule_Color_Dprime_Cumulative_NF(varargin)
%PLOT_CAPSULE_COLOR_DPRIME_CUMULATIVE_NF Pooled absolute site d-prime CDFs.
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
        'Capsule_color_dprime_cumulative_NF');
end
assert(isfile(rfPath) && isfile(attentionPath), ...
    'The RF and overlap-filtered attention site tables must exist.');
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

rf = readtable(rfPath);
attention = readtable(attentionPath);
areaNames = {'V1', 'V4', 'IT'};
colors = [0 159 227; 243 146 0; 227 6 19] / 255;
sources = {rf, attention};
columns = {'YellowMinusPurpleDprime', ...
    'YellowTargetMinusPurpleTargetDprime'};
titles = {'Color at RF | 40-240 ms', ...
    'Attended-color condition | 300-500 ms'};
stems = {'RF_color_abs_dprime_CDF_NF', ...
    'attended_color_abs_dprime_CDF_NF'};

summary = table('Size', [6 5], ...
    'VariableTypes', {'string', 'string', 'double', 'double', 'double'}, ...
    'VariableNames', {'Measure', 'Area', 'NSites', ...
    'MedianAbsDprime', 'MaxAbsDprime'});
figurePair = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 850 340]);
for measure = 1:2
    T = sources{measure};
    assert(all(ismember({'Monkey', 'Area', columns{measure}}, ...
        T.Properties.VariableNames)), 'Unexpected site table columns.');
    assert(all(ismember(string(T.Monkey), ["Nilson" "Figaro"])) && ...
        all(ismember(string(T.Area), string(areaNames))), ...
        'Unexpected monkey or area in site table.');

    if measure == 1
        position = [0.10 0.21 0.37 0.67];
    else
        position = [0.59 0.21 0.37 0.67];
    end
    ax = axes(figurePair, 'Position', position);
    plotMeasure(ax, T, columns{measure}, titles{measure}, ...
        areaNames, colors, measure == 1);

    figureSingle = figure('Visible', 'off', 'Color', 'w', ...
        'Position', [100 100 425 340]);
    axSingle = axes(figureSingle, 'Position', [0.19 0.21 0.73 0.67]);
    plotMeasure(axSingle, T, columns{measure}, titles{measure}, ...
        areaNames, colors, true);
    saveFigure(figureSingle, fullfile(outputDir, stems{measure}));
    close(figureSingle);

    for iArea = 1:3
        use = string(T.Area) == areaNames{iArea};
        x = abs(double(T.(columns{measure})(use)));
        assert(all(isfinite(x)), 'Nonfinite d-prime in %s %s.', ...
            titles{measure}, areaNames{iArea});
        row = (measure - 1) * 3 + iArea;
        summary.Measure(row) = string(titles{measure});
        summary.Area(row) = string(areaNames{iArea});
        summary.NSites(row) = numel(x);
        summary.MedianAbsDprime(row) = median(x);
        summary.MaxAbsDprime(row) = max(x);
    end
end
saveFigure(figurePair, fullfile(outputDir, ...
    'Capsule_color_abs_dprime_CDF_pair_NF'));
close(figurePair);
writetable(summary, fullfile(outputDir, ...
    'Capsule_color_abs_dprime_CDF_summary_NF.csv'));
OUT = struct('summary', summary, 'rfDataPath', rfPath, ...
    'attentionDataPath', attentionPath, ...
    'definition', 'Empirical P(abs(d-prime) <= x), all eligible sites.');
end

function plotMeasure(ax, T, column, panelTitle, areaNames, ...
        colors, showYLabel)
hold(ax, 'on');
handles = gobjects(1, 3);
labels = cell(1, 3);
for iArea = 1:3
    use = string(T.Area) == areaNames{iArea};
    x = sort(abs(double(T.(column)(use))));
    assert(~isempty(x) && all(isfinite(x)), ...
        '%s %s has no finite site values.', panelTitle, areaNames{iArea});
    y = (1:numel(x))' / numel(x);
    handles(iArea) = stairs(ax, [0; x], [0; y], ...
        'Color', colors(iArea, :), 'LineWidth', 1.5);
    labels{iArea} = sprintf('%s  n=%d', areaNames{iArea}, numel(x));
end
set(ax, 'FontName', 'Arial', 'FontSize', 8, 'TickDir', 'out', ...
    'Box', 'off', 'XTick', [0 0.25 0.5 0.75 1], ...
    'YTick', [0 0.25 0.5 0.75 1]);
xlim(ax, [0 1.12]);
ylim(ax, [0 1.02]);
xlabel(ax, '|d''|');
if showYLabel
    ylabel(ax, 'Cumulative fraction of sites');
else
    set(ax, 'YTickLabel', []);
end
title(ax, panelTitle, 'FontWeight', 'normal', 'FontSize', 9);
legend(ax, handles, labels, 'Location', 'southeast', ...
    'Box', 'off', 'FontSize', 7);
end

function saveFigure(fig, basePath)
set(fig, 'PaperPositionMode', 'auto');
print(fig, [basePath '.svg'], '-dsvg');
print(fig, [basePath '.png'], '-dpng', '-r180');
end
