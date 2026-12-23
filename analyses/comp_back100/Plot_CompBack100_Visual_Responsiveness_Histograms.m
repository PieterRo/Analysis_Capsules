function OUT = Plot_CompBack100_Visual_Responsiveness_Histograms(varargin)
% Show four-window RF scores and the separate IT quartet maximum.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
parse(p,varargin{:});
outputRoot = char(p.Results.OutputRoot);
metadataFile = fullfile(outputRoot,'metadata', ...
    'comp_back100_visual_responsiveness_object_windows_N.mat');
figuresDir = fullfile(outputRoot,'figures');
assert(isfile(metadataFile),'Missing %s.',metadataFile);
S = load(metadataFile,'OUT');
R = S.OUT;
areaNames = ["V1" "V4" "IT"];
areaColors = [0.20 0.48 0.69;0.16 0.56 0.45; ...
    0.77 0.42 0.24];
allValues = [R.siteTable.maxFour;R.itMaxQuartet];
allValues = allValues(isfinite(allValues));
assert(~isempty(allValues),'No finite responsiveness scores.');
maximum = max(7.25,ceil(max(allValues)*4)/4+0.25);
binEdges = -0.5:0.25:maximum;
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1440 900], ...
    'Name','CompBack100 visual responsiveness');
layout = tiledlayout(h,2,2,'Padding','compact', ...
    'TileSpacing','compact');
for a = 1:3
    ax = nexttile(layout,a);
    use = R.siteTable.area==areaNames(a);
    values = R.siteTable.maxFour(use);
    values = values(isfinite(values));
    histogram(ax,values,'BinEdges',binEdges, ...
        'Normalization','probability', ...
        'FaceColor',areaColors(a,:),'EdgeColor','none');
    hold(ax,'on');
    xline(ax,R.referenceThreshold,'--', ...
        'Color',[0.28 0.28 0.28],'LineWidth',1.2);
    title(ax,sprintf('%s: %d sites, %d above %.1f', ...
        areaNames(a),numel(values), ...
        nnz(values>R.referenceThreshold),R.referenceThreshold));
    xlabel(ax,'Maximum of four visible-animal scores (spontaneous SD)');
    ylabel(ax,'Fraction of sites');
    xlim(ax,binEdges([1 end]));
    grid(ax,'on');
    ax.XGrid = 'off';
    box(ax,'off');
end
ax = nexttile(layout,4);
values = R.itMaxQuartet(isfinite(R.itMaxQuartet));
histogram(ax,values,'BinEdges',binEdges, ...
    'Normalization','probability', ...
    'FaceColor',[0.45 0.49 0.57],'EdgeColor','none');
hold(ax,'on');
xline(ax,R.referenceThreshold,'--', ...
    'Color',[0.28 0.28 0.28],'LineWidth',1.2);
title(ax,sprintf('IT: %d sites, %d above %.1f (80 quartets x 2 windows)', ...
    numel(values),nnz(values>R.referenceThreshold), ...
    R.referenceThreshold));
xlabel(ax,'Quartet-based maximum (spontaneous SD)');
ylabel(ax,'Fraction of sites');
xlim(ax,binEdges([1 end]));
grid(ax,'on');
ax.XGrid = 'off';
box(ax,'off');
title(layout,'CompBack100 visual responsiveness | correct trials', ...
    'FontWeight','bold');
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
stem = 'comp_back100_visual_responsiveness_object_and_IT_quartet_histograms';
OUT = struct();
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.sourceMetadataFile = metadataFile;
OUT.binEdges = binEdges;
print(h,OUT.pngFile,'-dpng','-r220');
close(h);
fprintf('Saved %s\n',OUT.pngFile);
end
