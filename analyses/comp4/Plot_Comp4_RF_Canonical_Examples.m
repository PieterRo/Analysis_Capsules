function RESULT = Plot_Comp4_RF_Canonical_Examples(varargin)
%PLOT_COMP4_RF_CANONICAL_EXAMPLES Verify RF mapping in both object frames.
%
% Each row shows one recorded configuration in display coordinates, followed
% by the same four RF centers in canonical monkey and crocodile coordinates.
% The four RFs represent crocodile-only, monkey-only, background, and overlap.

p = inputParser;
p.addParameter('Stimuli', [17 101], ...
    @(x) isnumeric(x) && isvector(x) && ~isempty(x) && numel(x) <= 2);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'comp4'));

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
rfMetadataFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', 'temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp4_monkeyN_20220502_B1.mat');
assert(isfile(rfMetadataFile), ...
    'Missing %s. Run Build_Comp4_RF_Metadata first.', rfMetadataFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(sessionFile), 'Missing %s.', sessionFile);

M = load(rfMetadataFile, 'OUT');
G = load(geometryFile, 'temp_figures');
Tall = M.OUT.Tall_Comp4;
crocodile = G.temp_figures.class1_complexity4;
monkey = G.temp_figures.class2_complexity4;
stimuli = double(opt.Stimuli(:).');
assert(all(stimuli >= 1 & stimuli <= numel(Tall) & ...
    stimuli == floor(stimuli)), 'Stimuli contains an invalid stimulus number.');

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 RF canonical-coordinate examples', ...
    'NumberTitle', 'off', 'Position', [50 50 2100 1180]);
layout = tiledlayout(h, numel(stimuli), 3, ...
    'Padding', 'compact', 'TileSpacing', 'compact');

labels = ["C" "M" "B" "X"];
descriptions = ["Crocodile only" "Monkey only" "Background" "Intersection"];
pointColors = [0.08 0.50 0.27; 0.88 0.28 0.10; ...
    0.38 0.42 0.45; 0.08 0.08 0.08];
markers = {'o', 's', 'd', 'p'};
selectedSites = nan(numel(stimuli), 4);
selectedAreas = strings(numel(stimuli), 4);

for rowIdx = 1:numel(stimuli)
    stimulus = stimuli(rowIdx);
    geometry = Tall(stimulus);
    T = geometry.T;
    crocodileDisplay = apply_comp4_similarity( ...
        double([crocodile.X(:), crocodile.Y(:)]), ...
        geometry.crocodileTransform);
    monkeyDisplay = apply_comp4_similarity( ...
        double([monkey.X(:), monkey.Y(:)]), geometry.monkeyTransform);

    selectedRows = chooseRepresentativeRFs( ...
        T, crocodileDisplay, monkeyDisplay);
    selectedSites(rowIdx,:) = double(T.site(selectedRows));
    selectedAreas(rowIdx,:) = string(T.area(selectedRows));

    axDisplay = nexttile(layout);
    plotDisplayConfiguration(axDisplay, geometry, crocodileDisplay, ...
        monkeyDisplay);
    pointHandles = plotSelectedRFs(axDisplay, T.xDisplay(selectedRows), ...
        T.yDisplay(selectedRows), labels, pointColors, markers);
    setPlotLimits(axDisplay, [crocodileDisplay; monkeyDisplay; ...
        T{selectedRows, {'xDisplay', 'yDisplay'}}]);
    siteSummary = sprintf('C %d (%s) | M %d (%s) | B %d (%s) | X %d (%s)', ...
        selectedSites(rowIdx,1), selectedAreas(rowIdx,1), ...
        selectedSites(rowIdx,2), selectedAreas(rowIdx,2), ...
        selectedSites(rowIdx,3), selectedAreas(rowIdx,3), ...
        selectedSites(rowIdx,4), selectedAreas(rowIdx,4));
    title(axDisplay, sprintf(['Stimulus %d, quartet %d; front = %s\n' ...
        '%s'], stimulus, geometry.quartet, char(geometry.frontObject), ...
        siteSummary), 'FontWeight', 'bold');
    if rowIdx == 1
        legend(axDisplay, pointHandles, cellstr(descriptions), ...
            'Location', 'bestoutside');
    end

    axMonkey = nexttile(layout);
    fill(axMonkey, monkey.X, monkey.Y, [0.96 0.76 0.66], ...
        'EdgeColor', [0.55 0.18 0.08], 'LineWidth', 1.5);
    hold(axMonkey, 'on');
    monkeyXY = [T.monkeyCanonicalX(selectedRows), ...
        T.monkeyCanonicalY(selectedRows)];
    plotSelectedRFs(axMonkey, monkeyXY(:,1), monkeyXY(:,2), ...
        labels, pointColors, markers);
    setPlotLimits(axMonkey, [double(monkey.X(:)), double(monkey.Y(:)); ...
        monkeyXY]);
    title(axMonkey, ['Same RFs in canonical monkey coordinates' newline ...
        'M and X should lie inside'], 'FontWeight', 'bold');

    axCrocodile = nexttile(layout);
    fill(axCrocodile, crocodile.X, crocodile.Y, [0.70 0.88 0.77], ...
        'EdgeColor', [0.04 0.34 0.17], 'LineWidth', 1.5);
    hold(axCrocodile, 'on');
    crocodileXY = [T.crocodileCanonicalX(selectedRows), ...
        T.crocodileCanonicalY(selectedRows)];
    plotSelectedRFs(axCrocodile, crocodileXY(:,1), crocodileXY(:,2), ...
        labels, pointColors, markers);
    setPlotLimits(axCrocodile, [double(crocodile.X(:)), ...
        double(crocodile.Y(:)); crocodileXY]);
    title(axCrocodile, ['Same RFs in canonical crocodile coordinates' newline ...
        'C and X should lie inside'], 'FontWeight', 'bold');

    fprintf(['Stimulus %d selected sites: C=%d (%s), M=%d (%s), ' ...
        'B=%d (%s), X=%d (%s).\n'], stimulus, ...
        selectedSites(rowIdx,1), selectedAreas(rowIdx,1), ...
        selectedSites(rowIdx,2), selectedAreas(rowIdx,2), ...
        selectedSites(rowIdx,3), selectedAreas(rowIdx,3), ...
        selectedSites(rowIdx,4), selectedAreas(rowIdx,4));
end

title(layout, ['Comp4 RF-center mapping from the recorded display to ' ...
    'canonical object coordinates'], 'FontWeight', 'bold');
xlabel(layout, ['C = crocodile only, M = monkey only, ' ...
    'B = background, X = intersection. Row headings give global site and area.']);

RESULT = struct();
RESULT.stimuli = stimuli;
RESULT.selectedSites = selectedSites;
RESULT.selectedAreas = selectedAreas;
RESULT.labels = labels;
RESULT.descriptions = descriptions;
RESULT.sourceRFMetadataFile = rfMetadataFile;
RESULT.sourceSessionFile = sessionFile;
RESULT.figure = h;

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    tag = strjoin(string(stimuli), '_');
    stem = char("comp4_rf_canonical_examples_stim" + tag);
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultFile = fullfile(metadataDir, [stem '.mat']);
    print(h, pngFile, '-dpng', '-r220');
    print(h, pdfFile, '-dpdf', '-bestfit');
    savefig(h, figFile);
    resultToSave = rmfield(RESULT, 'figure');
    save(resultFile, 'resultToSave');
    RESULT.pngFile = pngFile;
    RESULT.pdfFile = pdfFile;
    RESULT.figFile = figFile;
    RESULT.resultFile = resultFile;
    fprintf('Saved %s\n', pngFile);
    fprintf('Saved %s\n', pdfFile);
end
end


function rows = chooseRepresentativeRFs(T, crocodileDisplay, monkeyDisplay)
xy = [double(T.xDisplay), double(T.yDisplay)];
distanceCrocodile = distanceToClosedPolyline(xy, crocodileDisplay);
distanceMonkey = distanceToClosedPolyline(xy, monkeyDisplay);

isCrocodileOnly = T.inBounds & T.onCrocodile & ~T.onMonkey;
isMonkeyOnly = T.inBounds & T.onMonkey & ~T.onCrocodile;
isBackground = T.inBounds & ~T.onCrocodile & ~T.onMonkey;
isIntersection = T.inBounds & T.onCrocodile & T.onMonkey;
assert(any(isCrocodileOnly) && any(isMonkeyOnly) && ...
    any(isBackground) && any(isIntersection), ...
    'Selected stimulus does not contain all four RF categories.');

rowC = chooseLargestMargin(isCrocodileOnly, distanceCrocodile);
rowM = chooseLargestMargin(isMonkeyOnly, distanceMonkey);
rowX = chooseLargestMargin(isIntersection, ...
    min(distanceCrocodile, distanceMonkey));

backgroundRows = find(isBackground);
backgroundDistance = min(distanceCrocodile(backgroundRows), ...
    distanceMonkey(backgroundRows));
notOnBoundary = backgroundDistance >= 5;
if any(notOnBoundary)
    backgroundRows = backgroundRows(notOnBoundary);
    backgroundDistance = backgroundDistance(notOnBoundary);
end
[~, nearest] = min(backgroundDistance);
rowB = backgroundRows(nearest);
rows = [rowC; rowM; rowB; rowX];
end


function row = chooseLargestMargin(selection, distance)
candidateRows = find(selection);
[~, best] = max(distance(candidateRows));
row = candidateRows(best);
end


function distance = distanceToClosedPolyline(points, polygon)
polygon = double(polygon);
polygon = [polygon; polygon(1,:)];
distanceSquared = inf(size(points,1), 1);
for segment = 1:size(polygon,1)-1
    a = polygon(segment,:);
    vector = polygon(segment+1,:) - a;
    denominator = sum(vector.^2);
    if denominator == 0
        continue;
    end
    relative = points - a;
    fraction = (relative * vector.') / denominator;
    fraction = max(0, min(1, fraction));
    closest = a + fraction .* vector;
    distanceSquared = min(distanceSquared, ...
        sum((points - closest).^2, 2));
end
distance = sqrt(distanceSquared);
end


function plotDisplayConfiguration(ax, geometry, crocodileXY, monkeyXY)
hold(ax, 'on');
if geometry.frontObject == "monkey"
    fillObject(ax, crocodileXY, [0.70 0.88 0.77], [0.04 0.34 0.17]);
    fillObject(ax, monkeyXY, [0.96 0.76 0.66], [0.55 0.18 0.08]);
else
    fillObject(ax, monkeyXY, [0.96 0.76 0.66], [0.55 0.18 0.08]);
    fillObject(ax, crocodileXY, [0.70 0.88 0.77], [0.04 0.34 0.17]);
end
end


function fillObject(ax, xy, faceColor, edgeColor)
fill(ax, xy(:,1), xy(:,2), faceColor, 'EdgeColor', edgeColor, ...
    'FaceAlpha', 0.72, 'LineWidth', 1.5);
end


function handles = plotSelectedRFs(ax, x, y, labels, colors, markers)
hold(ax, 'on');
handles = gobjects(4, 1);
limitsX = xlim(ax);
limitsY = ylim(ax);
spanX = diff(limitsX);
spanY = diff(limitsY);
labelOffsets = [0.025 0.035; 0.025 -0.035; ...
    -0.025 0.035; -0.025 -0.035];
for idx = 1:4
    handles(idx) = plot(ax, x(idx), y(idx), 'LineStyle', 'none', ...
        'Marker', markers{idx}, 'MarkerSize', 10, ...
        'MarkerFaceColor', colors(idx,:), 'MarkerEdgeColor', 'w', ...
        'LineWidth', 1.3);
    horizontalAlignment = 'left';
    verticalAlignment = 'bottom';
    if labelOffsets(idx,1) < 0
        horizontalAlignment = 'right';
    end
    if labelOffsets(idx,2) < 0
        verticalAlignment = 'top';
    end
    text(ax, x(idx) + labelOffsets(idx,1) * spanX, ...
        y(idx) + labelOffsets(idx,2) * spanY, ...
        char(labels(idx)), 'Color', colors(idx,:), ...
        'FontWeight', 'bold', 'FontSize', 11, ...
        'Interpreter', 'none', 'Clipping', 'off', ...
        'HorizontalAlignment', horizontalAlignment, ...
        'VerticalAlignment', verticalAlignment);
end
end


function setPlotLimits(ax, xy)
xy = double(xy);
finiteRows = all(isfinite(xy), 2);
xy = xy(finiteRows,:);
span = max(xy, [], 1) - min(xy, [], 1);
padding = max(0.08 * span, [12 12]);
xlim(ax, [min(xy(:,1)) - padding(1), max(xy(:,1)) + padding(1)]);
ylim(ax, [min(xy(:,2)) - padding(2), max(xy(:,2)) + padding(2)]);
axis(ax, 'equal');
set(ax, 'Box', 'off', 'TickDir', 'out');
xlabel(ax, 'x');
ylabel(ax, 'y');
end
