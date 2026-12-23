function OUT = Plot_Comp4_Visual_Responsiveness_Histograms(varargin)
%PLOT_COMP4_VISUAL_RESPONSIVENESS_HISTOGRAMS Plot max SNR in V1, V4, and IT.

p = inputParser;
p.addParameter('Threshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('BinWidth', 0.2, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
resultFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
assert(isfile(resultFile), ...
    'Missing %s. Run Analyze_Comp4_Visual_Responsiveness first.', resultFile);

S = load(resultFile, 'resultToSave');
T = S.resultToSave.siteTable;
requiredVariables = {'area', 'bestColorSeparated'};
assert(all(ismember(requiredVariables, T.Properties.VariableNames)), ...
    'The saved visual-responsiveness table lacks required variables.');

areaNames = ["V1"; "V4"; "IT"];
values = cell(numel(areaNames), 1);
nValid = zeros(numel(areaNames), 1);
nResponsive = zeros(numel(areaNames), 1);
allValues = [];
for areaIndex = 1:numel(areaNames)
    select = string(T.area) == areaNames(areaIndex) & ...
        isfinite(T.bestColorSeparated);
    values{areaIndex} = T.bestColorSeparated(select);
    nValid(areaIndex) = numel(values{areaIndex});
    nResponsive(areaIndex) = nnz(values{areaIndex} > opt.Threshold);
    allValues = [allValues; values{areaIndex}]; %#ok<AGROW>
end
assert(~isempty(allValues), 'No finite visual-response scores were found.');

lowerEdge = floor(min(allValues) / opt.BinWidth) * opt.BinWidth;
upperEdge = ceil(max(allValues) / opt.BinWidth) * opt.BinWidth;
binEdges = lowerEdge:opt.BinWidth:upperEdge;
if binEdges(end) < max(allValues)
    binEdges(end + 1) = binEdges(end) + opt.BinWidth;
end

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 maximum visual-response SNR', ...
    'NumberTitle', 'off', 'Position', [80 120 1650 520]);
layout = tiledlayout(h, 1, 3, 'Padding', 'compact', ...
    'TileSpacing', 'compact');

barColor = [0.22 0.58 0.80];
for areaIndex = 1:numel(areaNames)
    ax = nexttile(layout, areaIndex);
    histogram(ax, values{areaIndex}, 'BinEdges', binEdges, ...
        'FaceColor', barColor, 'EdgeColor', [0.10 0.25 0.34], ...
        'FaceAlpha', 0.85);
    hold(ax, 'on');
    xline(ax, opt.Threshold, '--', sprintf('threshold %.1f', opt.Threshold), ...
        'Color', [0.78 0.16 0.12], 'LineWidth', 1.5, ...
        'LabelVerticalAlignment', 'middle', ...
        'LabelHorizontalAlignment', 'left');
    xlim(ax, [binEdges(1) binEdges(end)]);
    grid(ax, 'on');
    box(ax, 'off');
    xlabel(ax, 'Maximum SNR');
    ylabel(ax, 'Number of sites');
    title(ax, sprintf('%s (N=%d; retained=%d)', ...
        areaNames(areaIndex), nValid(areaIndex), ...
        nResponsive(areaIndex)), 'FontWeight', 'bold');
end
title(layout, {'Comp4 maximum visual-response SNR per site', ...
    ['Maximum across visible purple/yellow and early/late windows; ' ...
    'response relative to spontaneous activity']}, 'FontWeight', 'bold');

summary = table(areaNames, nValid, nResponsive, ...
    nResponsive ./ nValid, ...
    'VariableNames', {'area', 'nValid', 'nResponsive', ...
    'responsiveFraction'});

OUT = struct();
OUT.figure = h;
OUT.summary = summary;
OUT.threshold = opt.Threshold;
OUT.binWidth = opt.BinWidth;
OUT.binEdges = binEdges;
OUT.sourceFile = resultFile;

fprintf('Comp4 visual-response SNR histogram summary\n');
disp(summary);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_visual_responsiveness_SNR_histograms_V1_V4_IT';
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    print(h, pngFile, '-dpng', '-r220');
    print(h, pdfFile, '-dpdf', '-bestfit');
    savefig(h, figFile);
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    fprintf('Saved %s\n', pngFile);
    fprintf('Saved %s\n', pdfFile);
end
end
