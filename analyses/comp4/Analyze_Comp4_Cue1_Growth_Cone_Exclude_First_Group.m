function OUT = Analyze_Comp4_Cue1_Growth_Cone_Exclude_First_Group(varargin)
%ANALYZE_COMP4_CUE1_GROWTH_CONE_EXCLUDE_FIRST_GROUP Refit cue-specific slopes.
% The six growth-distance groups and their sigmoid t50 estimates are read
% from the saved cue analysis. Group 1 is omitted from the final regression.

p = inputParser;
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('CueIndex', 1, @(x) isnumeric(x) && isscalar(x) && ...
    ismember(x, [1 2]));
p.addParameter('ExcludeFirstAreas', {'V1', 'V4', 'IT'}, ...
    @(x) iscell(x) && ~isempty(x) && all(cellfun(@ischar, x)) && ...
    all(ismember(x, {'V1', 'V4', 'IT'})));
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
source = S.cueToSave;
cueRows = opt.CueIndex:2:12;
assert(numel(source.result) == 12 && ...
    all(source.summary.cueIndex(cueRows) == opt.CueIndex), ...
    'Expected the saved V1/V4/IT object-by-cue analysis.');

results = source.result(cueRows);
areaNames = source.summary.area(cueRows);
objectNames = source.summary.object(cueRows);
excludeFirst = ismember(areaNames, opt.ExcludeFirstAreas);
allFits = struct([]);
reducedFits = struct([]);
firstGroupWasIdentifiable = false(6,1);
for k = 1:6
    result = results(k);
    groupTable = result.groupTable;
    assert(height(groupTable) == 6 && all(groupTable.group == (1:6).'), ...
        'Expected six ordered growth-distance categories for %s.', ...
        result.area);
    firstGroupWasIdentifiable(k) = groupTable.timingIdentifiable(1);
    allMask = groupTable.timingIdentifiable;
    reducedMask = allMask & groupTable.group > 1;
    assert(nnz(reducedMask) >= 3, ...
        'Too few identifiable groups after omitting group 1 for %s.', ...
        result.area);
    allFit = refitSlope(result, allMask);
    reducedFit = refitSlope(result, reducedMask);
    assert(abs(allFit.slope - result.slopeMsPerGrowthCone) < 1e-6, ...
        'All-group slope does not reproduce the saved fit for %s.', ...
        result.area);
    if isempty(allFits)
        allFits = allFit;
        reducedFits = reducedFit;
    else
        allFits(end+1,1) = allFit; %#ok<AGROW>
        reducedFits(end+1,1) = reducedFit; %#ok<AGROW>
    end
end
selectedFits = reducedFits;
selectedFits(~excludeFirst) = allFits(~excludeFirst);

summary = table(areaNames, objectNames, ...
    'VariableNames', {'area', 'object'});
summary.cueIndex = repmat(opt.CueIndex, 6, 1);
summary.nSites = arrayfun(@(x) numel(unique(x.comboTable.site)), results);
summary.nSiteQuartets = arrayfun(@(x) height(x.comboTable), results);
summary.nDistanceCategories = repmat(6,6,1);
summary.group1WasIdentifiable = firstGroupWasIdentifiable;
summary.nGroupsAll = [allFits.nGroups].';
summary.slopeAll = [allFits.slope].';
summary.nGroupsWithoutFirst = [reducedFits.nGroups].';
summary.slopeWithoutFirst = [reducedFits.slope].';
summary.slopeCILow = [reducedFits.ciLow].';
summary.slopeCIHigh = [reducedFits.ciHigh].';
summary.regressionR2 = [reducedFits.r2].';
summary.regressionPValue = [reducedFits.pValueSlope].';
summary.nValidBootstrap = [reducedFits.nValidBootstrap].';
summary.excludedGroup1 = excludeFirst(:);
summary.nGroupsSelected = [selectedFits.nGroups].';
summary.slopeSelected = [selectedFits.slope].';
summary.selectedCILow = [selectedFits.ciLow].';
summary.selectedCIHigh = [selectedFits.ciHigh].';
summary.selectedRegressionR2 = [selectedFits.r2].';
summary.selectedRegressionPValue = [selectedFits.pValueSlope].';
summary.selectedValidBootstrap = [selectedFits.nValidBootstrap].';

stemBase = sprintf('comp4_cue%d_growth_cone_timing_exclude_first_', ...
    opt.CueIndex);
if all(excludeFirst)
    stem = [stemBase 'group'];
else
    stem = [stemBase lower(strjoin(opt.ExcludeFirstAreas, '_'))];
end
figureTitle = sprintf('Comp4 cue-%d growth-cone timing | group 1 omitted in %s', ...
    opt.CueIndex, strjoin(opt.ExcludeFirstAreas, ', '));

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', figureTitle, ...
    'NumberTitle', 'off', 'Position', [70 50 1800 1550]);
layout = tiledlayout(h, 3, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
axesHandles = gobjects(6,1);
timingValues = [];
for k = 1:6
    result = results(k);
    groupTable = result.groupTable;
    x = groupTable.growthMedian;
    y = groupTable.t50;
    ax = nexttile(layout, k);
    axesHandles(k) = ax;
    hold(ax, 'on');
    used = groupTable.timingIdentifiable & ...
        (groupTable.group > 1 | ~excludeFirst(k));
    first = groupTable.group == 1;
    omitted = first & excludeFirst(k) & groupTable.timingIdentifiable;
    otherUnidentified = ~groupTable.timingIdentifiable;
    oldLine = gobjects(1);
    if any(omitted)
        oldLine = plotFit(ax, x(groupTable.timingIdentifiable), ...
            allFits(k), '--', [0.55 0.55 0.55], 'With group 1');
    end
    selectedLine = plotFit(ax, x(used), selectedFits(k), '-', ...
        [0.82 0.17 0.12], 'Selected regression');
    usedHandle = plotTimingPoints(ax, x, y, groupTable, used, 'o', ...
        [0.24 0.70 0.52], 'Used in regression');
    firstHandle = gobjects(1);
    if any(omitted)
        firstHandle = plotTimingPoints(ax, x, y, groupTable, omitted, ...
            'o', 'w', 'Group 1 omitted');
    end
    if any(otherUnidentified)
        unidentifiedHandle = plotTimingPoints(ax, x, y, groupTable, ...
            otherUnidentified, 'x', 'w', ...
            'Group without identified onset');
    else
        unidentifiedHandle = gobjects(1);
    end
    xlim(ax, [min(x)-0.3 max(x)+0.3]);
    grid(ax, 'on');
    box(ax, 'off');
    xlabel(ax, 'Predicted cue-to-RF distance (growth cones)');
    ylabel(ax, 'Attention timing (ms)');
    title(ax, {sprintf('%s %s | cue %d', ...
        areaNames(k), objectNames(k), opt.CueIndex), ...
        sprintf('%d groups: slope %.1f [%.1f, %.1f] ms/cone, p=%.3f', ...
        selectedFits(k).nGroups, selectedFits(k).slope, ...
        selectedFits(k).ciLow, selectedFits(k).ciHigh, ...
        selectedFits(k).pValueSlope)}, 'FontWeight', 'bold');
    if k == 1
        legendHandles = [usedHandle firstHandle unidentifiedHandle ...
            oldLine selectedLine];
        legend(ax, legendHandles(isgraphics(legendHandles)), ...
            'Location', 'best', 'FontSize', 8);
    end
    timingValues = [timingValues; groupTable.t50CILow; ...
        groupTable.t50CIHigh]; %#ok<AGROW>
end
timingValues = timingValues(isfinite(timingValues));
tickStep = 50;
limits = [floor(min(timingValues)/tickStep)*tickStep - tickStep, ...
    ceil(max(timingValues)/tickStep)*tickStep + tickStep];
for k = 1:6
    ylim(axesHandles(k), limits);
end
title(layout, figureTitle, 'FontWeight', 'bold');
xlabel(layout, ['Six distance categories per panel; sigmoid timing ' ...
    'estimates unchanged; 95% site-bootstrap intervals']);

OUT = struct('description', ['Cue-specific sigmoid t50 regressions for V1, V4, ' ...
    'and IT by RF object. Group 1 is omitted only in the specified areas; ' ...
    'all six distance categories and sigmoid fits are unchanged. Groups ' ...
    'without identified attention onset remain excluded.'], ...
    'sourceFile', sourceFile, 'summary', summary, ...
    'allFits', allFits, 'reducedFits', reducedFits, ...
    'selectedFits', selectedFits, 'figure', h);
disp(summary);

if opt.SaveOutputs
    if exist(metadataDir, 'dir') ~= 7
        mkdir(metadataDir);
    end
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    summaryFile = fullfile(metadataDir, [stem '_summary.csv']);
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    writetable(summary, summaryFile);
    print(h, pngFile, '-dpng', '-r220');
    set(h, 'PaperUnits', 'inches', 'PaperSize', [18 15.5], ...
        'PaperPosition', [0 0 18 15.5]);
    print(h, pdfFile, '-dpdf', '-painters');
    savefig(h, figFile);
    OUT.summaryFile = summaryFile;
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    fprintf('Saved %s\n', pngFile);
end
end


function fit = refitSlope(result, selectedGroups)
groupTable = result.groupTable;
x = double(groupTable.growthMedian(:));
y = double(groupTable.t50(:));
valid = selectedGroups(:) & isfinite(x) & isfinite(y);
X = [ones(nnz(valid),1), x(valid)];
coefficients = X \ y(valid);
yHat = X * coefficients;
ssTotal = sum((y(valid) - mean(y(valid))).^2);
fit = struct('slope', coefficients(2), ...
    'intercept', coefficients(1), 'r2', NaN, 'pValueSlope', NaN, ...
    'nGroups', nnz(valid), 'ciLow', NaN, 'ciHigh', NaN, ...
    'nValidBootstrap', 0);
if ssTotal > 0
    fit.r2 = 1 - sum((y(valid) - yHat).^2) / ssTotal;
    if fit.nGroups > 2
        fit.pValueSlope = betainc(1-fit.r2, ...
            (fit.nGroups-2)/2, 0.5);
    end
end
bootT50 = double(result.bootstrapT50);
bootSlope = nan(size(bootT50,1),1);
for iteration = 1:size(bootT50,1)
    bootValid = valid & isfinite(bootT50(iteration,:).');
    if nnz(bootValid) >= 2
        bootCoefficients = polyfit(x(bootValid), ...
            bootT50(iteration,bootValid).', 1);
        bootSlope(iteration) = bootCoefficients(1);
    end
end
bootSlope = bootSlope(isfinite(bootSlope));
assert(numel(bootSlope) >= 0.8 * size(bootT50,1), ...
    'Too few valid site-bootstrap fits for %s.', result.area);
ci = prctile(bootSlope, [2.5 97.5]);
fit.ciLow = ci(1);
fit.ciHigh = ci(2);
fit.nValidBootstrap = numel(bootSlope);
end


function handle = plotFit(ax, x, fit, lineStyle, color, label)
xLine = linspace(min(x), max(x), 100);
yLine = fit.intercept + fit.slope * xLine;
handle = plot(ax, xLine, yLine, lineStyle, ...
    'Color', color, 'LineWidth', 1.8, 'DisplayName', label);
end


function handle = plotTimingPoints(ax, x, y, groupTable, mask, marker, ...
        faceColor, label)
lowerError = y(mask) - groupTable.t50CILow(mask);
upperError = groupTable.t50CIHigh(mask) - y(mask);
handle = errorbar(ax, x(mask), y(mask), lowerError, upperError, marker, ...
    'Color', [0.30 0.30 0.30], 'MarkerFaceColor', faceColor, ...
    'MarkerEdgeColor', [0.25 0.25 0.25], ...
    'MarkerSize', 7, 'LineWidth', 1.1, 'CapSize', 0, ...
    'DisplayName', label);
end
