function OUT = Plot_CompNat_RF_Canonical_Coverage(varargin)
% Plot responsive RF centers in canonical monkey and crocodile coordinates.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'comp4'));
cfg = config();

p = inputParser;
addParameter(p, 'Area', 'V1', @(x) any(strcmpi(char(x), {'V1','V4','IT'})));
addParameter(p, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
addParameter(p, 'Threshold', 0.7, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'MinimumTrialsPerStimulus', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'BinWidth', 10, @(x) isnumeric(x) && isscalar(x) && x > 0);
parse(p, varargin{:});
opt = p.Results;
area = upper(char(opt.Area));
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot, 'metadata');
figuresDir = fullfile(outputRoot, 'figures');
selectionFile = fullfile(metadataDir, ...
    'comp_nat_visual_responsiveness_object_windows_N.mat');
responseFile = fullfile(metadataDir, 'comp_nat_responses_3window_raw_N.mat');
visibilityFile = fullfile(metadataDir, 'comp_nat_rf_visible_object_N.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', 'temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
assert(isfile(selectionFile) && isfile(responseFile) && ...
    isfile(visibilityFile) && isfile(geometryFile) && isfile(sessionFile), ...
    'A required CompNat input file is missing.');

A = load(selectionFile, 'OUT');
B = load(responseFile, 'OUT');
C = load(visibilityFile, 'OUT');
G = load(geometryFile, 'temp_figures');
S = load(sessionFile, 'ALLMAT', 'ALLCOORDS');
selection = A.OUT;
responses = B.OUT;
rf = C.OUT;
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};

if strcmp(area, 'IT')
    score = selection.siteTable.itPairMax;
    selectionLabel = 'pair-based maximum';
else
    score = selection.siteTable.maxFour;
    selectionLabel = 'four-window RF maximum';
end
selectedSites = double(selection.siteTable.site( ...
    selection.siteTable.area == string(area) & rf.inBounds & ...
    isfinite(score) & score > opt.Threshold));
assert(~isempty(selectedSites), 'No %s sites meet the selection.', area);
assert(all(rf.xRF(selectedSites) >= -512 & ...
    rf.xRF(selectedSites) <= 512 & ...
    rf.yRF(selectedSites) >= -384 & ...
    rf.yRF(selectedSites) <= 384), ...
    'Selected RF centers must lie within the screen display.');

trialCounts = double(reshape(responses.nObservations(1,:,1), [], 1));
expectedCounts = repmat(reshape(trialCounts, 1, [], 1), ...
    size(responses.nObservations,1), 1, size(responses.nObservations,3));
assert(numel(trialCounts) == 160 && ...
    isequal(double(responses.nObservations), expectedCounts), ...
    'Trial counts differ between sites or windows.');
pairCounts = reshape(trialCounts, 2, []).';
eligiblePairs = find(all(pairCounts >= opt.MinimumTrialsPerStimulus, 2));
assert(~isempty(eligiblePairs), 'No stimulus pairs meet the trial rule.');

maxRows = numel(selectedSites) * numel(eligiblePairs);
on = repmat(struct('site', nan(maxRows,1), 'pair', nan(maxRows,1), ...
    'cue', nan(maxRows,1), 'overlap', false(maxRows,1), ...
    'x', nan(maxRows,1), 'y', nan(maxRows,1), 'n', 0), 1, 2);
background = repmat(struct('site', nan(maxRows,1), ...
    'pair', nan(maxRows,1), 'x', nan(maxRows,1), ...
    'y', nan(maxRows,1), 'n', 0), 1, 2);

for pair = eligiblePairs(:).'
    stimulus = 2*pair - 1;
    row = S.ALLMAT(stimulus,:);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d', stimulus));
    [transforms, info] = recover_comp4_object_transforms( ...
        objects, row, coordinates);
    assert(info.secondaryReflected == rf.secondaryReflection(pair), ...
        'Pair %d reflection disagrees with validated RF visibility.', pair);
    isOn = [rf.onCrocodile(selectedSites,pair), ...
        rf.onMonkey(selectedSites,pair)];
    isOverlap = all(isOn, 2);
    isBackground = ~any(isOn, 2);
    xyDisplay = [rf.xRF(selectedSites), rf.yRF(selectedSites)];
    for object = 1:2
        transform = transforms{object};
        xy = ((xyDisplay - transform.targetOrigin) / ...
            transform.scale) / transform.rotation + transform.sourceOrigin;
        inside = inpolygon(xy(:,1), xy(:,2), ...
            double(objects{object}.X(:)), double(objects{object}.Y(:)));
        assert(isequal(inside, isOn(:,object)), ...
            'Pair %d canonical membership disagrees for object %d.', ...
            pair, object);
        ids = find(isOn(:,object));
        rows = on(object).n + (1:numel(ids));
        on(object).site(rows) = selectedSites(ids);
        on(object).pair(rows) = pair;
        on(object).cue(rows) = info.cueIndex(object);
        on(object).overlap(rows) = isOverlap(ids);
        on(object).x(rows) = xy(ids,1);
        on(object).y(rows) = xy(ids,2);
        on(object).n = on(object).n + numel(ids);
        ids = find(isBackground);
        rows = background(object).n + (1:numel(ids));
        background(object).site(rows) = selectedSites(ids);
        background(object).pair(rows) = pair;
        background(object).x(rows) = xy(ids,1);
        background(object).y(rows) = xy(ids,2);
        background(object).n = background(object).n + numel(ids);
    end
end

for object = 1:2
    on(object) = trimRows(on(object));
    background(object) = trimRows(background(object));
    assert(size(unique([on(object).site on(object).pair], 'rows'), 1) ...
        == on(object).n, 'Duplicate site-pair object observations.');
end
assert(isequal(background(1).site, background(2).site) && ...
    isequal(background(1).pair, background(2).pair), ...
    'Background observations differ between canonical frames.');

density = cell(1,2);
for object = 1:2
    density{object} = makeDensity(on(object), background(object), ...
        objects{object}, opt.BinWidth);
end
commonMaximum = max([density{1}.counts(:); density{2}.counts(:)]);

h = figure('Color', 'w', 'Visible', 'off', ...
    'Name', sprintf('CompNat %s canonical RF coverage', area), ...
    'NumberTitle', 'off', 'Position', [60 40 1820 1700]);
layout = tiledlayout(h, 2, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
names = {'Crocodile', 'Monkey'};
plotScatter(nexttile(layout, 1), on(2), background(2), ...
    objects{2}, density{2}, names{2});
plotScatter(nexttile(layout, 2), on(1), background(1), ...
    objects{1}, density{1}, names{1});
plotDensity(nexttile(layout, 3), density{2}, objects{2}, ...
    names{2}, commonMaximum);
plotDensity(nexttile(layout, 4), density{1}, objects{1}, ...
    names{1}, commonMaximum);
title(layout, {sprintf('CompNat %s on-screen RF coverage | %s > %.1f', ...
    area, selectionLabel, opt.Threshold), ...
    sprintf('%d sites; %d/%d pairs with >= %d correct trials per image', ...
    numel(selectedSites), numel(eligiblePairs), numel(trialCounts)/2, ...
    opt.MinimumTrialsPerStimulus)}, 'FontWeight', 'bold');
summary = table(["crocodile"; "monkey"], ...
    [on(1).n; on(2).n], ...
    [numel(unique(on(1).site)); numel(unique(on(2).site))], ...
    [nnz(on(1).overlap); nnz(on(2).overlap)], ...
    [background(1).n; background(2).n], ...
    [density{1}.coverageFraction; density{2}.coverageFraction], ...
    'VariableNames', {'object','nSitePairObservations','nUniqueSites', ...
    'nOverlapObservations','nBackgroundObservations', ...
    'coveredBinFraction'});
OUT = struct('area', area, 'selectedSites', selectedSites, ...
    'selectionLabel', selectionLabel, 'threshold', opt.Threshold, ...
    'displayBounds', [-512 512; -384 384], ...
    'minimumTrialsPerStimulus', opt.MinimumTrialsPerStimulus, ...
    'pairCounts', pairCounts, 'eligiblePairs', eligiblePairs, ...
    'onObject', {on}, 'background', {background}, ...
    'density', {density}, 'summary', summary, ...
    'rfProvenanceNote', rf.rfProvenanceNote, ...
    'sourceSelectionFile', selectionFile, ...
    'sourceResponseFile', responseFile, ...
    'sourceVisibilityFile', visibilityFile);
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
stem = sprintf('comp_nat_%s_RF_canonical_coverage_threshold%0.1f', ...
    area, opt.Threshold);
stem = strrep(stem, '.', 'p');
OUT.pngFile = fullfile(figuresDir, [stem '.png']);
OUT.pdfFile = fullfile(figuresDir, [stem '.pdf']);
OUT.figFile = fullfile(figuresDir, [stem '.fig']);
OUT.resultFile = fullfile(metadataDir, [stem '.mat']);
print(h, OUT.pngFile, '-dpng', '-r220');
print(h, OUT.pdfFile, '-dpdf', '-bestfit');
savefig(h, OUT.figFile);
save(OUT.resultFile, 'OUT', '-v7.3');
fprintf('CompNat %s canonical RF coverage:\n', area);
disp(summary);
fprintf('Saved %s\n', OUT.pngFile);
close(h);
end


function result = trimRows(result)
fields = fieldnames(result);
for k = 1:numel(fields)
    key = fields{k};
    if strcmp(key, 'n')
        continue;
    end
    result.(key) = result.(key)(1:result.n);
end
end


function density = makeDensity(points, background, object, binWidth)
margin = binWidth;
xEdges = makeEdges([double(object.X(:)); points.x; background.x], ...
    margin, binWidth);
yEdges = makeEdges([double(object.Y(:)); points.y; background.y], ...
    margin, binWidth);
objectCounts = histcounts2(points.x, points.y, xEdges, yEdges);
backgroundCounts = histcounts2(background.x, background.y, ...
    xEdges, yEdges);
counts = objectCounts + backgroundCounts;
xCenters = xEdges(1:end-1) + diff(xEdges)/2;
yCenters = yEdges(1:end-1) + diff(yEdges)/2;
[xGrid, yGrid] = ndgrid(xCenters, yCenters);
inside = inpolygon(xGrid, yGrid, double(object.X(:)), ...
    double(object.Y(:)));
assert(sum(objectCounts(:)) == points.n, ...
    'Object observations fell outside the density grid.');
assert(sum(backgroundCounts(:)) == background.n, ...
    'On-screen background observations fell outside the density grid.');
density = struct('counts', counts, 'objectCounts', objectCounts, ...
    'backgroundCounts', backgroundCounts, 'xEdges', xEdges, ...
    'yEdges', yEdges, 'xCenters', xCenters, 'yCenters', yCenters, ...
    'coverageFraction', nnz(inside & objectCounts > 0) / nnz(inside), ...
    'nBackgroundInView', sum(backgroundCounts(:)));
end


function edges = makeEdges(values, margin, width)
edges = (floor((min(values)-margin)/width)*width):width: ...
    (ceil((max(values)+margin)/width)*width);
end


function plotScatter(ax, points, background, object, density, name)
fill(ax, object.X, object.Y, [0.93 0.93 0.93], ...
    'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 1.3);
hold(ax, 'on');
handles = gobjects(5,1);
handles(1) = scatter(ax, background.x, background.y, 7, ...
    [0.4 0.4 0.4], 'filled', 'MarkerFaceAlpha', 0.12, ...
    'MarkerEdgeAlpha', 0.10);
colors = [0.08 0.45 0.76; 0.92 0.48 0.08];
for overlap = 0:1
    for cue = 1:2
        index = 1 + 2*overlap + cue;
        selected = points.cue == cue & points.overlap == logical(overlap);
        marker = 'o';
        markerSize = 12;
        if overlap
            marker = 'd';
            markerSize = 18;
        end
        handles(index) = scatter(ax, points.x(selected), ...
            points.y(selected), markerSize, colors(cue,:), ...
            marker, 'filled', 'MarkerFaceAlpha', 0.30, ...
            'MarkerEdgeAlpha', 0.35);
    end
end
plot(ax, object.X, object.Y, '-', 'Color', [0.17 0.17 0.17]);
plotCues(ax, object);
setObjectAxes(ax, density);
title(ax, sprintf('%s: %d RF samples, %d sites', ...
    name, points.n, numel(unique(points.site))));
xlabel(ax, 'Canonical x');
ylabel(ax, 'Canonical y');
legend(ax, handles, {'Background','Cue 1','Cue 2', ...
    'Cue 1 overlap','Cue 2 overlap'}, ...
    'Location', 'southoutside', 'NumColumns', 3);
end


function plotDensity(ax, density, object, name, maximum)
imagesc(ax, density.xCenters, density.yCenters, ...
    density.counts.');
set(ax, 'YDir', 'normal');
hold(ax, 'on');
plot(ax, object.X, object.Y, '-', 'Color', [0.1 0.1 0.1], ...
    'LineWidth', 1.3);
plotCues(ax, object);
coverageMap = parula(256);
coverageMap(1,:) = [0.78 0.78 0.78];
colormap(ax, coverageMap);
caxis(ax, [0 max(maximum, 1)]);
cb = colorbar(ax);
ylabel(cb, 'Site-pair observations');
axis(ax, 'equal');
xlim(ax, density.xEdges([1 end]));
ylim(ax, density.yEdges([1 end]));
grid(ax, 'on');
title(ax, sprintf(['%s and background: %.1f%% object bins sampled\n' ...
    '%d background samples in view; grey = zero'], ...
    name, 100*density.coverageFraction, ...
    density.nBackgroundInView));
xlabel(ax, 'Canonical x');
ylabel(ax, 'Canonical y');
end


function plotCues(ax, object)
for cue = 1:size(object.cues,1)
    plot(ax, object.cues(cue,1), object.cues(cue,2), 'p', ...
        'MarkerSize', 10, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', 'k');
    text(ax, object.cues(cue,1), object.cues(cue,2), ...
        sprintf('  %d', cue), 'FontWeight', 'bold');
end
end


function setObjectAxes(ax, density)
axis(ax, 'equal');
xlim(ax, density.xEdges([1 end]));
ylim(ax, density.yEdges([1 end]));
grid(ax, 'on');
box(ax, 'off');
end
