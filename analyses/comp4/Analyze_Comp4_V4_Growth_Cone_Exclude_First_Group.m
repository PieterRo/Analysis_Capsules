function OUT = Analyze_Comp4_V4_Growth_Cone_Exclude_First_Group(varargin)
%ANALYZE_COMP4_V4_GROWTH_CONE_EXCLUDE_FIRST_GROUP Refit V4 timing slopes.
% The sigmoid t50 estimates and growth-cone groups come from the saved
% Comp4 timing analysis. Only group 1 is omitted from the final regression.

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
    'comp4_growth_cone_attention_timing_significant_V1_V4_IT.mat');
assert(isfile(sourceFile), 'Missing %s.', sourceFile);
S = load(sourceFile, 'resultToSave');
source = S.resultToSave;
assert(numel(source.earlyObject) == 4 && ...
    source.earlyObject(3).area == "V4 monkey" && ...
    source.earlyObject(4).area == "V4 crocodile", ...
    'Saved V4 object split is missing or in an unexpected order.');

objectNames = ["monkey"; "crocodile"; "pooled"];
results = [source.earlyObject(3:4); source.area(2)];
allFits = struct([]);
reducedFits = struct([]);
for k = 1:3
    result = results(k);
    groupTable = result.groupTable;
    assert(height(groupTable) == 6 && all(groupTable.group == (1:6).'), ...
        'Expected the original six ordered distance groups.');
    allGroupMask = groupTable.timingIdentifiable;
    reducedMask = allGroupMask & groupTable.group > 1;
    assert(nnz(reducedMask) >= 3, ...
        'Too few identifiable timing groups after omitting group 1.');
    allFit = refitSlope(result, allGroupMask);
    reducedFit = refitSlope(result, reducedMask);
    assert(abs(allFit.slope - result.slopeMsPerGrowthCone) < 1e-6, ...
        'All-group fit does not reproduce the saved slope for %s.', ...
        result.area);
    if isempty(allFits)
        allFits = allFit;
        reducedFits = reducedFit;
    else
        allFits(end+1,1) = allFit; %#ok<AGROW>
        reducedFits(end+1,1) = reducedFit; %#ok<AGROW>
    end
end

summary = table(objectNames, ...
    [allFits.nGroups].', [allFits.slope].', ...
    [allFits.ciLow].', [allFits.ciHigh].', [allFits.r2].', ...
    [allFits.pValueSlope].', ...
    [reducedFits.nGroups].', [reducedFits.slope].', ...
    [reducedFits.ciLow].', [reducedFits.ciHigh].', ...
    [reducedFits.r2].', [reducedFits.pValueSlope].', ...
    [reducedFits.nValidBootstrap].', ...
    'VariableNames', {'object', 'nGroupsAll', 'slopeAll', ...
    'allCILow', 'allCIHigh', 'r2All', 'pAll', ...
    'nGroupsWithoutFirst', ...
    'slopeWithoutFirst', 'withoutFirstCILow', ...
    'withoutFirstCIHigh', 'r2WithoutFirst', ...
    'pWithoutFirst', 'nValidBootstrap'});

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 V4 timing without first distance group', ...
    'NumberTitle', 'off', 'Position', [100 100 1450 620]);
layout = tiledlayout(h, 1, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
axesHandles = gobjects(2,1);
timingValues = [];
for k = 1:2
    result = results(k);
    groupTable = result.groupTable;
    x = groupTable.growthMedian;
    y = groupTable.t50;
    ax = nexttile(layout, k);
    axesHandles(k) = ax;
    hold(ax, 'on');
    first = groupTable.group == 1;
    retained = groupTable.group > 1;
    oldLine = plotFit(ax, x, allFits(k), '--', ...
        [0.50 0.50 0.50], 'All groups');
    newLine = plotFit(ax, x(retained), reducedFits(k), '-', ...
        [0.84 0.18 0.12], 'Groups 2-6');
    retainedHandle = errorbar(ax, x(retained), y(retained), ...
        y(retained) - groupTable.t50CILow(retained), ...
        groupTable.t50CIHigh(retained) - y(retained), 'o', ...
        'Color', [0.18 0.18 0.18], ...
        'MarkerFaceColor', [0.27 0.77 0.57], ...
        'MarkerEdgeColor', [0.18 0.18 0.18], ...
        'MarkerSize', 7, 'LineWidth', 1.1, 'CapSize', 0, ...
        'DisplayName', 'Sigmoid t50, used');
    firstHandle = errorbar(ax, x(first), y(first), ...
        y(first) - groupTable.t50CILow(first), ...
        groupTable.t50CIHigh(first) - y(first), 'o', ...
        'Color', [0.40 0.40 0.40], 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', [0.40 0.40 0.40], ...
        'MarkerSize', 7, 'LineWidth', 1.1, 'CapSize', 0, ...
        'DisplayName', 'Group 1, omitted');
    onsetHandle = gobjects(1);
    for group = 1:height(groupTable)
        if isfinite(groupTable.sustainedCIOnset(group))
            point = plot(ax, x(group), ...
                groupTable.sustainedCIOnset(group), 'v', ...
                'MarkerFaceColor', [0.95 0.72 0.12], ...
                'MarkerEdgeColor', [0.25 0.25 0.25], ...
                'MarkerSize', 6);
            if ~isgraphics(onsetHandle)
                onsetHandle = point;
                onsetHandle.DisplayName = 'First sustained lower-CI > 0';
            else
                point.HandleVisibility = 'off';
            end
        end
    end
    xlim(ax, [1 6.2]);
    grid(ax, 'on');
    box(ax, 'off');
    xlabel(ax, 'Predicted cue-to-RF distance (growth cones)');
    ylabel(ax, 'Attention timing (ms)');
    title(ax, {sprintf('V4 %s', char(objectNames(k))), ...
        sprintf('Groups 2-6: %.1f [%.1f, %.1f] ms/cone', ...
        reducedFits(k).slope, reducedFits(k).ciLow, ...
        reducedFits(k).ciHigh), ...
        sprintf('Five-group regression p=%.3f', ...
        reducedFits(k).pValueSlope)}, 'FontWeight', 'bold');
    if k == 1
        legend(ax, [retainedHandle firstHandle oldLine newLine ...
            onsetHandle], 'Location', 'best', 'FontSize', 8);
    end
    timingValues = [timingValues; groupTable.t50CILow; ...
        groupTable.t50CIHigh; groupTable.sustainedCIOnset]; %#ok<AGROW>
end
timingValues = timingValues(isfinite(timingValues));
tickStep = 50;
limits = [floor(min(timingValues)/tickStep)*tickStep - tickStep, ...
    ceil(max(timingValues)/tickStep)*tickStep + tickStep];
for k = 1:2
    ylim(axesHandles(k), limits);
end
title(layout, 'Comp4 V4 attention timing: sensitivity to the first distance group', ...
    'FontWeight', 'bold');
xlabel(layout, 'Sigmoid timing estimates and distance groups are unchanged');

OUT = struct('description', ...
    'V4 growth-cone timing regression with group 1 omitted; no sigmoid refit.', ...
    'sourceFile', sourceFile, 'summary', summary, ...
    'allFits', allFits, 'reducedFits', reducedFits, 'figure', h);
disp(summary);

if opt.SaveOutputs
    if exist(metadataDir, 'dir') ~= 7
        mkdir(metadataDir);
    end
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_V4_growth_cone_timing_exclude_first_group';
    summaryFile = fullfile(metadataDir, [stem '_summary.csv']);
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    writetable(summary, summaryFile);
    print(h, pngFile, '-dpng', '-r220');
    set(h, 'PaperUnits', 'inches', 'PaperSize', [14.5 6.2], ...
        'PaperPosition', [0 0 14.5 6.2]);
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
