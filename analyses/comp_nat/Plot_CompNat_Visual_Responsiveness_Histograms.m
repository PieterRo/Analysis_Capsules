function OUT = Plot_CompNat_Visual_Responsiveness_Histograms(varargin)
% Show four-way RF responsiveness and the separate IT pair maximum.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();

parser = inputParser;
addParameter(parser, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
parse(parser, varargin{:});
outputRoot = char(parser.Results.OutputRoot);
metadataFile = fullfile(outputRoot, 'metadata', ...
    'comp_nat_visual_responsiveness_object_windows_N.mat');
figuresDir = fullfile(outputRoot, 'figures');
assert(exist(metadataFile, 'file') == 2, 'Missing %s.', metadataFile);
S = load(metadataFile, 'OUT');
R = S.OUT;

h = figure('Color', 'w', 'Name', 'CompNat visual responsiveness', ...
    'NumberTitle', 'off', 'Position', [100 100 1400 900]);
layout = tiledlayout(h, 2, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
areaNames = ["V1" "V4" "IT"];
areaColors = [0.20 0.48 0.69; 0.16 0.56 0.45; 0.77 0.42 0.24];
binEdges = -0.5:0.25:7.25;
for areaIndex = 1:3
    ax = nexttile(layout, areaIndex);
    select = R.siteTable.area == areaNames(areaIndex);
    values = R.siteTable.maxFour(select);
    values = values(isfinite(values));
    histogram(ax, values, 'BinEdges', binEdges, ...
        'Normalization', 'probability', ...
        'FaceColor', areaColors(areaIndex,:), ...
        'EdgeColor', 'none');
    hold(ax, 'on');
    xline(ax, R.referenceThreshold, '--', ...
        'Color', [0.28 0.28 0.28], 'LineWidth', 1.2);
    title(ax, sprintf('%s: %d sites, %d above %.1f', ...
        areaNames(areaIndex), numel(values), ...
        nnz(values > R.referenceThreshold), R.referenceThreshold));
    xlabel(ax, 'Maximum of four RF-based scores (spontaneous SD)');
    ylabel(ax, 'Fraction of sites');
    xlim(ax, binEdges([1 end]));
    grid(ax, 'on');
    ax.XGrid = 'off';
    box(ax, 'off');
end

ax = nexttile(layout, 4);
values = R.itMaxPair(isfinite(R.itMaxPair));
histogram(ax, values, 'BinEdges', binEdges, ...
    'Normalization', 'probability', ...
    'FaceColor', [0.45 0.49 0.57], 'EdgeColor', 'none');
title(ax, sprintf('IT: max of 80 pairs x 2 windows (%d sites; no threshold)', ...
    numel(values)));
xlabel(ax, 'Pair-based maximum (spontaneous SD)');
ylabel(ax, 'Fraction of sites');
xlim(ax, binEdges([1 end]));
grid(ax, 'on');
ax.XGrid = 'off';
box(ax, 'off');
title(layout, 'Nilson comp\_nat visual responsiveness | correct trials', ...
    'FontWeight', 'bold');
if exist(figuresDir, 'dir') ~= 7
    mkdir(figuresDir);
end
fileStem = 'comp_nat_visual_responsiveness_object_and_IT_pair_histograms';
pngFile = fullfile(figuresDir, [fileStem '.png']);
pdfFile = fullfile(figuresDir, [fileStem '.pdf']);
figureFile = fullfile(figuresDir, [fileStem '.fig']);
print(h, pngFile, '-dpng', '-r220');
print(h, pdfFile, '-dpdf', '-bestfit');
savefig(h, figureFile);
OUT = struct('pngFile', pngFile, 'pdfFile', pdfFile, ...
    'figureFile', figureFile, 'sourceMetadataFile', metadataFile);
fprintf('Saved %s\n', pngFile);
end
