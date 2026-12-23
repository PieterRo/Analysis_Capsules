function OUT = Plot_Comp4_Cue_Timing_Comparisons(varargin)
%PLOT_COMP4_CUE_TIMING_COMPARISONS Summarize paired cue-2 minus cue-1 fits.

p = inputParser;
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
sourceFile = fullfile(metadataDir, ...
    'comp4_growth_cone_attention_timing_by_object_and_cue.mat');
assert(isfile(sourceFile), 'Missing %s.', sourceFile);
S = load(sourceFile, 'cueToSave');
summary = S.cueToSave.comparisonSummary;
assert(height(summary) == 6 && ...
    all(summary.nValidBootstrap >= 240), ...
    'Expected six cue comparisons with at least 240 paired bootstrap fits.');
summary.latencyFdrQ = benjaminiHochberg(summary.latencyPValue);
summary.slopeFdrQ = benjaminiHochberg(summary.slopePValue);

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 cue timing comparisons', 'NumberTitle', 'off', ...
    'Position', [100 100 1800 780]);
layout = tiledlayout(h, 1, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');

labels = cell(height(summary),1);
for k = 1:height(summary)
    labels{k} = sprintf('%s %s', summary.area(k), summary.object(k));
end
areaColors = [0.12 0.55 0.49; 0.85 0.40 0.16; 0.36 0.37 0.67];
plotComparison(nexttile(layout,1), summary, ...
    summary.cue2MinusCue1LatencyMs, ...
    summary.latencyCILow, summary.latencyCIHigh, ...
    summary.latencyFdrQ, labels, areaColors, ...
    'Timing at shared growth distance', 'Cue 2 - cue 1 (ms)');
plotComparison(nexttile(layout,2), summary, ...
    summary.cue2MinusCue1Slope, ...
    summary.slopeCILow, summary.slopeCIHigh, ...
    summary.slopeFdrQ, labels, areaColors, ...
    'Growth-distance slope', 'Cue 2 - cue 1 (ms/cone)');
title(layout, 'Comp4 attention timing: cue 2 versus cue 1', ...
    'FontWeight', 'bold');
xlabel(layout, ['Paired site-bootstrap 95% intervals; ' ...
    'q = FDR-adjusted p within each panel (six comparisons)']);

OUT = struct('sourceFile', sourceFile, 'summary', summary, ...
    'figure', h);
disp(summary(:, {'area', 'object', 'referenceGrowthCone', ...
    'cue2MinusCue1LatencyMs', 'latencyCILow', 'latencyCIHigh', ...
    'latencyPValue', 'latencyFdrQ', 'cue2MinusCue1Slope', ...
    'slopeCILow', 'slopeCIHigh', 'slopePValue', 'slopeFdrQ'}));

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_growth_cone_attention_cue_comparison_summary';
    summaryFile = fullfile(metadataDir, [stem '.csv']);
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    writetable(summary, summaryFile);
    print(h, pngFile, '-dpng', '-r220');
    set(h, 'PaperUnits', 'inches', 'PaperSize', [18 7.8], ...
        'PaperPosition', [0 0 18 7.8]);
    print(h, pdfFile, '-dpdf', '-painters');
    savefig(h, figFile);
    OUT.summaryFile = summaryFile;
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    fprintf('Saved %s\n', pngFile);
end
end


function plotComparison(ax, summary, estimate, ciLow, ciHigh, qValue, ...
        labels, areaColors, panelTitle, xLabel)
hold(ax, 'on');
n = numel(estimate);
y = (n:-1:1).';
valid = isfinite(estimate) & isfinite(ciLow) & isfinite(ciHigh);
assert(all(valid), 'All six cue differences must have finite intervals.');
span = max(ciHigh) - min(ciLow);
padding = max(8, 0.12 * span);
xlim(ax, [min(ciLow)-padding, max(ciHigh)+2.2*padding]);
ylim(ax, [0.5 n+0.5]);
line(ax, [0 0], [0.5 n+0.5], 'Color', [0.4 0.4 0.4], ...
    'LineStyle', ':', 'LineWidth', 1.2);
for k = 1:n
    areaIndex = find(["V1"; "V4"; "IT"] == summary.area(k), 1);
    color = areaColors(areaIndex,:);
    line(ax, [ciLow(k) ciHigh(k)], [y(k) y(k)], ...
        'Color', color, 'LineWidth', 2.2);
    line(ax, [ciLow(k) ciLow(k)], y(k)+[-0.10 0.10], ...
        'Color', color, 'LineWidth', 1.4);
    line(ax, [ciHigh(k) ciHigh(k)], y(k)+[-0.10 0.10], ...
        'Color', color, 'LineWidth', 1.4);
    plot(ax, estimate(k), y(k), 'o', 'MarkerFaceColor', color, ...
        'MarkerEdgeColor', [0.2 0.2 0.2], 'MarkerSize', 8);
    text(ax, ciHigh(k)+0.2*padding, y(k), ...
        sprintf('q=%.3f', qValue(k)), 'FontSize', 9, ...
        'VerticalAlignment', 'middle');
end
set(ax, 'YTick', 1:n, 'YTickLabel', flipud(labels), 'FontSize', 10);
grid(ax, 'on');
ax.YGrid = 'off';
box(ax, 'off');
xlabel(ax, xLabel);
title(ax, panelTitle, 'FontWeight', 'bold');
end


function qValue = benjaminiHochberg(pValue)
qValue = nan(size(pValue));
valid = find(isfinite(pValue));
[sorted, order] = sort(pValue(valid));
n = numel(sorted);
adjusted = sorted .* n ./ (1:n).';
adjusted = flipud(cummin(flipud(adjusted)));
qValue(valid(order)) = min(1, adjusted);
end
