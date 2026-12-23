function OUT = Build_Comp4_Growth_Cone_Predictors(varargin)
%BUILD_COMP4_GROWTH_CONE_PREDICTORS Build cue-to-RF geometry predictors.

p = inputParser;
p.addParameter('MinimumInscribedDiameterDeg', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Verbose', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'comp4'));

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'temp_figs.mat');
assert(isfile(rfFile), 'Missing %s.', rfFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);

RFData = load(rfFile, 'OUT');
GeometryData = load(geometryFile, 'temp_figures');
objects = struct();
objects.monkey = GeometryData.temp_figures.class2_complexity4;
objects.crocodile = GeometryData.temp_figures.class1_complexity4;

OUT = compute_comp4_growth_cone_predictors( ...
    RFData.OUT.Tall_Comp4, objects, RFData.OUT.pixelsPerDegree, ...
    'MinimumInscribedDiameterDeg', opt.MinimumInscribedDiameterDeg, ...
    'Verbose', opt.Verbose);
OUT.sourceRFFile = rfFile;
OUT.sourceGeometryFile = geometryFile;
OUT.paperDefinition = ['Jeurissen et al. (2016), eLife 5:e14320, ' ...
    'equation 4; DOI 10.7554/eLife.14320'];

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 growth-cone predictions', 'NumberTitle', 'off', ...
    'Position', [80 80 1450 900]);
layout = tiledlayout(h, 2, 2, 'Padding', 'compact', ...
    'TileSpacing', 'loose');
allValues = [];
for objectIndex = 1:2
    for cueIndex = 1:2
        D = OUT.diagnostic(objectIndex, cueIndex).growthConeMap;
        allValues = [allValues; D(isfinite(D))]; %#ok<AGROW>
    end
end
colorLimit = prctile(allValues, 99);
for objectIndex = 1:2
    for cueIndex = 1:2
        diagnostic = OUT.diagnostic(objectIndex, cueIndex);
        ax = nexttile(layout);
        imagesc(ax, diagnostic.xGrid, diagnostic.yGrid, ...
            diagnostic.growthConeMap);
        set(ax, 'YDir', 'normal');
        axis(ax, 'image');
        axis(ax, 'off');
        caxis(ax, [0 colorLimit]);
        colormap(ax, parula(256));
        hold(ax, 'on');
        object = objects.(diagnostic.object);
        plot(ax, object.X, object.Y, 'k-', 'LineWidth', 1.0);
        plot(ax, object.cues(cueIndex,1), object.cues(cueIndex,2), ...
            'wo', 'MarkerFaceColor', [0.10 0.10 0.10], ...
            'MarkerSize', 7, 'LineWidth', 1.2);
        title(ax, sprintf('%s, cue %d; median scale %.3f', ...
            upperFirst(diagnostic.object), cueIndex, diagnostic.scale), ...
            'FontWeight', 'bold', 'FontSize', 9);
    end
end
cb = colorbar(nexttile(layout, 4), 'eastoutside');
cb.Label.String = 'Predicted distance (growth cones)';
title(layout, 'Comp4 growth-cone arrival prediction', ...
    'FontWeight', 'bold', 'FontSize', 11);
xlabel(layout, ['Local speed is proportional to inscribed-circle diameter; ' ...
    sprintf('minimum diameter = %.3g degree', ...
    opt.MinimumInscribedDiameterDeg)]);
OUT.figure = h;

finite = isfinite(OUT.growthCone);
fprintf('Comp4 growth-cone predictor summary\n');
fprintf('  Finite object-only site-quartets: %d\n', nnz(finite));
fprintf('  Growth-cone range: %.3f to %.3f\n', ...
    min(OUT.growthCone(finite)), max(OUT.growthCone(finite)));

if opt.SaveOutputs
    if exist(metadataDir, 'dir') ~= 7
        mkdir(metadataDir);
    end
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_growth_cone_predictors_N';
    resultFile = fullfile(metadataDir, [stem '.mat']);
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultToSave = rmfield(OUT, 'figure');
    save(resultFile, 'resultToSave', '-v7.3');
    print(h, pngFile, '-dpng', '-r220');
    set(h, 'PaperUnits', 'inches', 'PaperSize', [14.5 9.0], ...
        'PaperPosition', [0 0 14.5 9.0]);
    print(h, pdfFile, '-dpdf', '-painters');
    savefig(h, figFile);
    OUT.resultFile = resultFile;
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    fprintf('Saved %s\n', resultFile);
    fprintf('Saved %s\n', pngFile);
end
end


function value = upperFirst(value)
value = char(value);
value(1) = upper(value(1));
end
