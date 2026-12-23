function OUT = Analyze_Comp4_Growth_Cone_Attention_Timing(varargin)
%ANALYZE_COMP4_GROWTH_CONE_ATTENTION_TIMING Test cue-to-RF timing in Comp4.
%
% Sites are selected by a significant paired 300-500 ms attention effect.
% Within each retained site-quartet, T and D each average one purple and one
% yellow stimulus. Object-overlap RF centers are excluded by the source
% attention analysis and by the growth-cone predictor mask.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('NGroups', 6, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 3 && x == floor(x));
p.addParameter('SmoothWindowMs', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('BaselineWindowMs', [-150 -1], ...
    @(x) isnumeric(x) && numel(x) == 2 && all(isfinite(x)) && x(2) > x(1));
p.addParameter('FitStartMs', 80, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('FitEndMs', 450, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('FitSampleStepMs', 5, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1);
p.addParameter('SustainedOnsetMs', 20, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1);
p.addParameter('OnsetSearchStartMs', 50, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('BootstrapIterations', 300, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 20 && x == floor(x));
p.addParameter('RandomSeed', 14320, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('CueSplit', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveCueOutputs', true, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Verbose', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
assert(opt.FitEndMs > opt.FitStartMs, ...
    'FitEndMs must be greater than FitStartMs.');

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'rf'));

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
attentionFile = fullfile(metadataDir, ...
    'comp4_attention_index_histograms_V1_V4_IT_300_500ms.mat');
predictorFile = fullfile(metadataDir, ...
    'comp4_growth_cone_predictors_N.mat');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
assert(isfile(attentionFile), 'Missing %s.', attentionFile);
assert(isfile(predictorFile), ...
    'Missing %s. Run Build_Comp4_Growth_Cone_Predictors first.', ...
    predictorFile);
assert(isfile(rfFile), 'Missing %s.', rfFile);
assert(isfile(trialFile), 'Missing %s.', trialFile);

AttentionData = load(attentionFile, 'resultToSave');
PredictorData = load(predictorFile, 'resultToSave');
RFData = load(rfFile, 'OUT');
attention = AttentionData.resultToSave;
predictor = PredictorData.resultToSave;
Tall = RFData.OUT.Tall_Comp4;
assert(abs(predictor.minimumInscribedDiameterDeg - 1) < 1e-12, ...
    ['The current primary timing analysis expects the paper''s 1-degree ' ...
     'minimum diameter. Rebuild deliberately before changing it.']);

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites, nTrials, nTimes] = size(m, 'ALLMUA');
assert(nAllSites == predictor.nSites && predictor.nQuartets == numel(Tall)/4, ...
    'Predictor and raw-data dimensions disagree.');
assert(size(ALLMAT,1) == nTrials && numel(timeMs) == nTimes, ...
    'Raw Comp4 trial dimensions disagree.');

stimulus = ALLMAT(:,1);
correct = ALLMAT(:,9) == 1;
nStimuli = numel(Tall);
trialsByStimulus = cell(nStimuli,1);
for stim = 1:nStimuli
    trialsByStimulus{stim} = find(correct & stimulus == stim);
end

oldRng = rng;
cleanupRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed, 'twister');

areaNames = ["V1"; "V4"; "IT"];
areaResults = struct([]);
itObjectNames = ["monkey"; "crocodile"];
itObjectResults = struct([]);
earlyAreaCombo = cell(2,1);
earlyAreaSites = cell(2,1);
itAreaCombo = struct();
itAreaSites = [];
for areaIndex = 1:numel(areaNames)
    source = attention.area(areaIndex);
    assert(source.area == areaNames(areaIndex), ...
        'Attention-result area order is invalid.');
    selected = source.siteTable.validSite & ...
        source.siteTable.pValue < opt.Alpha;
    sourceRows = find(selected);
    sites = double(source.siteTable.site(selected));
    assert(~isempty(sites), 'No significant %s sites were found.', ...
        areaNames(areaIndex));

    combo = buildAreaComboTraces(m, trialsByStimulus, Tall, predictor, ...
        source, sourceRows, sites, timeMs, nTrials, opt.Verbose);
    result = summarizeArea(areaNames(areaIndex), sites, combo, timeMs, ...
        opt);
    if areaIndex <= 2
        earlyAreaCombo{areaIndex} = combo;
        earlyAreaSites{areaIndex} = sites;
    end
    if areaNames(areaIndex) == "IT"
        itAreaCombo = combo;
        itAreaSites = sites;
        for objectIndex = 1:numel(itObjectNames)
            objectRows = combo.table.object == itObjectNames(objectIndex);
            objectCombo = struct();
            objectCombo.table = combo.table(objectRows,:);
            objectCombo.trace = combo.trace(objectRows,:);
            objectResult = summarizeArea( ...
                "IT " + itObjectNames(objectIndex), sites, ...
                objectCombo, timeMs, opt);
            if isempty(itObjectResults)
                itObjectResults = objectResult;
            else
                itObjectResults(end+1,1) = objectResult; %#ok<AGROW>
            end
        end
    end
    if isempty(areaResults)
        areaResults = result;
    else
        areaResults(end+1,1) = result; %#ok<AGROW>
    end
end

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 growth-cone attention timing', ...
    'NumberTitle', 'off', 'Position', [50 60 1800 980]);
layout = tiledlayout(h, 2, 3, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
colors = parula(opt.NGroups);
regressionAxes = gobjects(numel(areaNames),1);

for areaIndex = 1:numel(areaNames)
    result = areaResults(areaIndex);
    ax = nexttile(layout, areaIndex);
    hold(ax, 'on');
    handles = gobjects(opt.NGroups,1);
    labels = cell(opt.NGroups,1);
    for group = 1:opt.NGroups
        handles(group) = plot(ax, timeMs, result.groupMean(group,:), ...
            'Color', colors(group,:), 'LineWidth', 1.8);
        plot(ax, result.fit.t, result.fit.yFit(group,:), '--', ...
            'Color', colors(group,:), 'LineWidth', 1.0, ...
            'HandleVisibility', 'off');
        labels{group} = sprintf('G%d %.2f-%.2f (N=%d)', group, ...
            result.groupTable.growthMin(group), ...
            result.groupTable.growthMax(group), ...
            result.groupTable.nSites(group));
    end
    xline(ax, 0, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.0);
    yline(ax, 0, ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.9);
    xlim(ax, [min(timeMs) max(timeMs)]);
    grid(ax, 'on');
    box(ax, 'off');
    xlabel(ax, 'Time from stimulus onset (ms)');
    ylabel(ax, 'T-D response (spontaneous SD)');
    title(ax, sprintf('%s: %d significant sites, %d site-quartets', ...
        areaNames(areaIndex), numel(result.sites), ...
        height(result.comboTable)), 'FontWeight', 'bold');
    legend(ax, handles, labels, 'Location', 'northwest', ...
        'FontSize', 7);

    ax = nexttile(layout, 3 + areaIndex);
    regressionAxes(areaIndex) = ax;
    hold(ax, 'on');
    x = result.groupTable.growthMedian;
    y = result.groupTable.t50;
    lowerError = y - result.groupTable.t50CILow;
    upperError = result.groupTable.t50CIHigh - y;
    t50Handle = errorbar(ax, x, y, lowerError, upperError, 'o', ...
        'Color', [0.20 0.20 0.20], 'MarkerFaceColor', colors(4,:), ...
        'MarkerEdgeColor', [0.15 0.15 0.15], 'MarkerSize', 7, ...
        'LineWidth', 1.1, 'CapSize', 0, ...
        'DisplayName', 'Sigmoid t50 (95% site bootstrap CI)');
    valid = result.groupTable.timingIdentifiable & ...
        isfinite(x) & isfinite(y);
    if nnz(valid) >= 2
        xLine = linspace(min(x(valid)), max(x(valid)), 100);
        yLine = result.slopeIntercept + result.slopeMsPerGrowthCone*xLine;
        plot(ax, xLine, yLine, 'r-', 'LineWidth', 1.8);
    end
    invalid = ~result.groupTable.timingIdentifiable & ...
        isfinite(x) & isfinite(y);
    if any(invalid)
        plot(ax, x(invalid), y(invalid), 'o', ...
            'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.45 0.45 0.45], ...
            'MarkerSize', 7, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
    onsetHandle = gobjects(1);
    for group = 1:opt.NGroups
        if isfinite(result.groupTable.sustainedCIOnset(group))
            onsetPoint = plot(ax, x(group), ...
                result.groupTable.sustainedCIOnset(group), ...
                'v', 'MarkerFaceColor', [0.95 0.72 0.12], ...
                'MarkerEdgeColor', [0.25 0.25 0.25], ...
                'MarkerSize', 6);
            if ~isgraphics(onsetHandle)
                onsetHandle = onsetPoint;
                onsetHandle.DisplayName = 'First sustained lower-CI > 0';
            else
                onsetPoint.HandleVisibility = 'off';
            end
        end
    end
    grid(ax, 'on');
    box(ax, 'off');
    xlabel(ax, 'Predicted cue-to-RF distance (growth cones)');
    ylabel(ax, 'Attention timing (ms)');
    title(ax, sprintf(['%s: t50 slope %.1f ms/cone ' ...
        '[%.1f, %.1f], R^2=%.2f'], areaNames(areaIndex), ...
        result.slopeMsPerGrowthCone, result.slopeCILow, ...
        result.slopeCIHigh, result.regression.r2), ...
        'FontWeight', 'bold');
    if areaIndex == 1
        if isgraphics(onsetHandle)
            legend(ax, [t50Handle onsetHandle], 'Location', 'best', ...
                'FontSize', 7);
        else
            legend(ax, t50Handle, 'Location', 'best', 'FontSize', 7);
        end
    end
end

timingValues = [];
for areaIndex = 1:numel(areaNames)
    groupTable = areaResults(areaIndex).groupTable;
    timingValues = [timingValues; groupTable.t50CILow; ...
        groupTable.t50CIHigh; groupTable.sustainedCIOnset]; %#ok<AGROW>
end
timingValues = timingValues(isfinite(timingValues));
assert(~isempty(timingValues), 'No finite timing values for shared y-axis.');
tickStep = 50;
sharedTimingLimits = [floor(min(timingValues)/tickStep)*tickStep, ...
    ceil(max(timingValues)/tickStep)*tickStep];
if sharedTimingLimits(1) == sharedTimingLimits(2)
    sharedTimingLimits = sharedTimingLimits + [-tickStep tickStep];
end
for areaIndex = 1:numel(regressionAxes)
    ylim(regressionAxes(areaIndex), sharedTimingLimits);
end

assert(numel(itObjectResults) == 2, ...
    'Expected separate monkey and crocodile IT results.');
itObjectDifference = pairedObjectSlopeDifference( ...
    itObjectResults(1), itObjectResults(2), timeMs, opt);
itObjectSummary = table(itObjectNames, ...
    arrayfun(@(x) numel(unique(x.comboTable.site)), itObjectResults), ...
    arrayfun(@(x) height(x.comboTable), itObjectResults), ...
    [itObjectResults.slopeMsPerGrowthCone].', ...
    [itObjectResults.slopeCILow].', [itObjectResults.slopeCIHigh].', ...
    arrayfun(@(x) x.regression.pValueSlope, itObjectResults), ...
    arrayfun(@(x) x.regression.r2, itObjectResults), ...
    arrayfun(@(x) nnz(x.groupTable.timingIdentifiable), itObjectResults), ...
    'VariableNames', {'object', 'nSites', 'nSiteQuartets', ...
    'slopeMsPerGrowthCone', 'slopeCILow', 'slopeCIHigh', ...
    'regressionPValue', 'regressionR2', 'nIdentifiedGroups'});

hObject = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 IT growth-cone timing by object', ...
    'NumberTitle', 'off', 'Position', [100 100 1450 610]);
objectLayout = tiledlayout(hObject, 1, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
objectAxes = gobjects(2,1);
for objectIndex = 1:2
    objectAxes(objectIndex) = nexttile(objectLayout, objectIndex);
    plotRegressionResult(objectAxes(objectIndex), ...
        itObjectResults(objectIndex), colors, objectIndex == 1);
    title(objectAxes(objectIndex), sprintf( ...
        '%s: slope %.1f [%.1f, %.1f] ms/cone, R^2=%.2f', ...
        upperFirst(char(itObjectNames(objectIndex))), ...
        itObjectResults(objectIndex).slopeMsPerGrowthCone, ...
        itObjectResults(objectIndex).slopeCILow, ...
        itObjectResults(objectIndex).slopeCIHigh, ...
        itObjectResults(objectIndex).regression.r2), ...
        'FontWeight', 'bold');
end
objectTimingValues = [];
for objectIndex = 1:2
    groupTable = itObjectResults(objectIndex).groupTable;
    objectTimingValues = [objectTimingValues; groupTable.t50CILow; ...
        groupTable.t50CIHigh; groupTable.sustainedCIOnset]; %#ok<AGROW>
end
objectTimingValues = objectTimingValues(isfinite(objectTimingValues));
objectTimingLimits = [floor(min(objectTimingValues)/tickStep)*tickStep, ...
    ceil(max(objectTimingValues)/tickStep)*tickStep];
for objectIndex = 1:2
    ylim(objectAxes(objectIndex), objectTimingLimits);
end
title(objectLayout, {['Comp4 IT growth-cone attention timing ' ...
    'separated by RF object'], ...
    sprintf(['Monkey-crocodile slope difference %.1f ms/cone ' ...
    '[%.1f, %.1f], paired site-bootstrap p=%.3f'], ...
    itObjectDifference.estimate, itObjectDifference.ciLow, ...
    itObjectDifference.ciHigh, itObjectDifference.pValue)}, ...
    'FontWeight', 'bold');
xlabel(objectLayout, sprintf(['Only the %d IT sites with significant ' ...
    'overall attention effects; %.1f-degree growth-cone floor'], ...
    numel(itObjectResults(1).sites), ...
    predictor.minimumInscribedDiameterDeg));

earlyObjectResults = struct([]);
for areaIndex = 1:2
    combo = earlyAreaCombo{areaIndex};
    sites = earlyAreaSites{areaIndex};
    for objectIndex = 1:numel(itObjectNames)
        objectRows = combo.table.object == itObjectNames(objectIndex);
        objectCombo = struct('table', combo.table(objectRows,:), ...
            'trace', combo.trace(objectRows,:));
        objectResult = summarizeArea( ...
            areaNames(areaIndex) + " " + itObjectNames(objectIndex), ...
            sites, objectCombo, timeMs, opt);
        if isempty(earlyObjectResults)
            earlyObjectResults = objectResult;
        else
            earlyObjectResults(end+1,1) = objectResult; %#ok<AGROW>
        end
    end
end
earlyObjectSummary = table(repelem(areaNames(1:2),2), ...
    repmat(itObjectNames,2,1), ...
    arrayfun(@(x) numel(unique(x.comboTable.site)), earlyObjectResults), ...
    arrayfun(@(x) height(x.comboTable), earlyObjectResults), ...
    [earlyObjectResults.slopeMsPerGrowthCone].', ...
    [earlyObjectResults.slopeCILow].', ...
    [earlyObjectResults.slopeCIHigh].', ...
    arrayfun(@(x) x.regression.pValueSlope, earlyObjectResults), ...
    arrayfun(@(x) x.regression.r2, earlyObjectResults), ...
    arrayfun(@(x) nnz(x.groupTable.timingIdentifiable), ...
    earlyObjectResults), ...
    'VariableNames', {'area', 'object', 'nSites', 'nSiteQuartets', ...
    'slopeMsPerGrowthCone', 'slopeCILow', 'slopeCIHigh', ...
    'regressionPValue', 'regressionR2', 'nIdentifiedGroups'});

hEarlyObject = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 V1/V4 growth-cone timing by object', ...
    'NumberTitle', 'off', 'Position', [100 80 1450 1100]);
earlyLayout = tiledlayout(hEarlyObject, 2, 2, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
earlyAxes = gobjects(4,1);
earlyTimingValues = [];
for resultIndex = 1:4
    result = earlyObjectResults(resultIndex);
    earlyAxes(resultIndex) = nexttile(earlyLayout, resultIndex);
    plotRegressionResult(earlyAxes(resultIndex), result, colors, ...
        resultIndex == 1);
    title(earlyAxes(resultIndex), sprintf( ...
        '%s: %d sites, slope %.1f [%.1f, %.1f] ms/cone, R^2=%.2f', ...
        char(result.area), earlyObjectSummary.nSites(resultIndex), ...
        result.slopeMsPerGrowthCone, result.slopeCILow, ...
        result.slopeCIHigh, result.regression.r2), ...
        'FontWeight', 'bold');
    groupTable = result.groupTable;
    earlyTimingValues = [earlyTimingValues; groupTable.t50CILow; ...
        groupTable.t50CIHigh; groupTable.sustainedCIOnset]; %#ok<AGROW>
end
earlyTimingValues = earlyTimingValues(isfinite(earlyTimingValues));
assert(~isempty(earlyTimingValues), ...
    'No finite V1/V4 object-specific timing values.');
earlyTimingLimits = [floor(min(earlyTimingValues)/tickStep)*tickStep - tickStep, ...
    ceil(max(earlyTimingValues)/tickStep)*tickStep + tickStep];
if earlyTimingLimits(1) == earlyTimingLimits(2)
    earlyTimingLimits = earlyTimingLimits + [-tickStep tickStep];
end
for resultIndex = 1:4
    ylim(earlyAxes(resultIndex), earlyTimingLimits);
end
title(earlyLayout, 'Comp4 V1 and V4 attention timing by RF object', ...
    'FontWeight', 'bold');
xlabel(earlyLayout, sprintf( ...
    'Significant overall attention sites; %.1f-degree growth-cone floor', ...
    predictor.minimumInscribedDiameterDeg));

title(layout, {['Comp4 attention timing as a function of ' ...
    'growth-cone distance'], ...
    sprintf(['Only sites with paired 300-500 ms attention p<%.2f; ' ...
    '%d equal-count distance groups; T and D color-balanced; ' ...
    'baseline %.0f to %.0f ms'], opt.Alpha, opt.NGroups, ...
    opt.BaselineWindowMs(1), opt.BaselineWindowMs(2))}, ...
    'FontWeight', 'bold');
xlabel(layout, sprintf(['Growth-cone diameter floor = %.1f degree ' ...
    '(sensitivity analysis still required); dashed curves are ' ...
    'shared-slope sigmoid fits'], ...
    predictor.minimumInscribedDiameterDeg));

summary = table(areaNames, ...
    arrayfun(@(x) numel(x.sites), areaResults), ...
    arrayfun(@(x) height(x.comboTable), areaResults), ...
    [areaResults.slopeMsPerGrowthCone].', ...
    [areaResults.slopeCILow].', [areaResults.slopeCIHigh].', ...
    arrayfun(@(x) x.regression.pValueSlope, areaResults), ...
    arrayfun(@(x) x.regression.r2, areaResults), ...
    arrayfun(@(x) x.fit.sharedTau, areaResults), ...
    'VariableNames', {'area', 'nSignificantSites', 'nSiteQuartets', ...
    'slopeMsPerGrowthCone', 'slopeCILow', 'slopeCIHigh', ...
    'regressionPValue', 'regressionR2', 'sharedSigmoidTauMs'});

OUT = struct();
OUT.description = ['Comp4 color-balanced T-D timing grouped by the exact ' ...
    'Jeurissen et al. growth-cone distance from the active central cue to ' ...
    'an object-only RF center. Only sites with a significant paired late ' ...
    'attention effect are included. Sigmoid t50 is the primary timing ' ...
    'measure; first sustained lower bootstrap CI above zero is secondary ' ...
    'and amplitude-dependent. Every site/group T-D trace is centered on ' ...
    'its own configured pre-stimulus baseline before smoothing. A group ' ...
    'without a sustained positive lower confidence bound has no identified ' ...
    'arrival time and is excluded from the timing-distance regression.'];
OUT.area = areaResults;
OUT.summary = summary;
OUT.itObject = itObjectResults;
OUT.itObjectSummary = itObjectSummary;
OUT.itObjectSlopeDifference = itObjectDifference;
OUT.earlyObject = earlyObjectResults;
OUT.earlyObjectSummary = earlyObjectSummary;
OUT.options = opt;
OUT.timeMs = timeMs;
OUT.minimumInscribedDiameterDeg = ...
    predictor.minimumInscribedDiameterDeg;
OUT.sensitivityReminder = ['Repeat the predictor and timing analysis over ' ...
    'several minimum inscribed-circle diameters; 1 degree is inherited ' ...
    'from the paper and is not independently justified for Comp4.'];
OUT.sourceAttentionFile = attentionFile;
OUT.sourcePredictorFile = predictorFile;
OUT.sourceRFFile = rfFile;
OUT.sourceTrialFile = trialFile;
OUT.figure = h;
OUT.objectFigure = hObject;
OUT.earlyObjectFigure = hEarlyObject;

fprintf('Comp4 growth-cone attention-timing summary\n');
disp(summary);
fprintf('Comp4 IT growth-cone timing by object\n');
disp(itObjectSummary);
fprintf('Comp4 V1/V4 growth-cone timing by object\n');
disp(earlyObjectSummary);
fprintf(['  Monkey-crocodile slope difference: %.3f ms/cone, ' ...
    '95%% CI [%.3f, %.3f], paired bootstrap p=%.4f\n'], ...
    itObjectDifference.estimate, itObjectDifference.ciLow, ...
    itObjectDifference.ciHigh, itObjectDifference.pValue);
fprintf('Reminder: vary the %.1f-degree minimum diameter in a sensitivity analysis.\n', ...
    predictor.minimumInscribedDiameterDeg);

if opt.SaveOutputs
    if exist(metadataDir, 'dir') ~= 7
        mkdir(metadataDir);
    end
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_growth_cone_attention_timing_significant_V1_V4_IT';
    resultFile = fullfile(metadataDir, [stem '.mat']);
    summaryFile = fullfile(metadataDir, [stem '_summary.csv']);
    groupFile = fullfile(metadataDir, [stem '_groups.csv']);
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    objectStem = 'comp4_IT_growth_cone_attention_timing_by_object';
    objectSummaryFile = fullfile(metadataDir, [objectStem '_summary.csv']);
    objectGroupFile = fullfile(metadataDir, [objectStem '_groups.csv']);
    objectPngFile = fullfile(figuresDir, [objectStem '.png']);
    objectPdfFile = fullfile(figuresDir, [objectStem '.pdf']);
    objectFigFile = fullfile(figuresDir, [objectStem '.fig']);
    earlyObjectStem = 'comp4_V1_V4_growth_cone_attention_timing_by_object';
    earlyObjectSummaryFile = fullfile(metadataDir, ...
        [earlyObjectStem '_summary.csv']);
    earlyObjectGroupFile = fullfile(metadataDir, ...
        [earlyObjectStem '_groups.csv']);
    earlyObjectPngFile = fullfile(figuresDir, [earlyObjectStem '.png']);
    earlyObjectPdfFile = fullfile(figuresDir, [earlyObjectStem '.pdf']);
    earlyObjectFigFile = fullfile(figuresDir, [earlyObjectStem '.fig']);
    resultToSave = rmfield(OUT, ...
        {'figure', 'objectFigure', 'earlyObjectFigure'});
    save(resultFile, 'resultToSave', '-v7.3');
    writetable(summary, summaryFile);
    groupTables = cell(numel(areaNames),1);
    for areaIndex = 1:numel(areaNames)
        groupTables{areaIndex} = addvars(areaResults(areaIndex).groupTable, ...
            repmat(areaNames(areaIndex), opt.NGroups, 1), ...
            'Before', 1, 'NewVariableNames', 'area');
    end
    writetable(vertcat(groupTables{:}), groupFile);
    writetable(itObjectSummary, objectSummaryFile);
    objectGroupTables = cell(2,1);
    for objectIndex = 1:2
        objectGroupTables{objectIndex} = addvars( ...
            itObjectResults(objectIndex).groupTable, ...
            repmat(itObjectNames(objectIndex), opt.NGroups, 1), ...
            'Before', 1, 'NewVariableNames', 'object');
    end
    writetable(vertcat(objectGroupTables{:}), objectGroupFile);
    writetable(earlyObjectSummary, earlyObjectSummaryFile);
    earlyObjectGroupTables = cell(4,1);
    for resultIndex = 1:4
        earlyObjectGroupTables{resultIndex} = addvars( ...
            earlyObjectResults(resultIndex).groupTable, ...
            repmat(earlyObjectSummary.area(resultIndex), opt.NGroups, 1), ...
            repmat(earlyObjectSummary.object(resultIndex), opt.NGroups, 1), ...
            'Before', 1, 'NewVariableNames', {'area', 'object'});
    end
    writetable(vertcat(earlyObjectGroupTables{:}), ...
        earlyObjectGroupFile);
    print(h, pngFile, '-dpng', '-r220');
    set(h, 'PaperUnits', 'inches', 'PaperSize', [18.0 9.8], ...
        'PaperPosition', [0 0 18.0 9.8]);
    print(h, pdfFile, '-dpdf', '-painters');
    savefig(h, figFile);
    print(hObject, objectPngFile, '-dpng', '-r220');
    set(hObject, 'PaperUnits', 'inches', 'PaperSize', [14.5 6.1], ...
        'PaperPosition', [0 0 14.5 6.1]);
    print(hObject, objectPdfFile, '-dpdf', '-painters');
    savefig(hObject, objectFigFile);
    print(hEarlyObject, earlyObjectPngFile, '-dpng', '-r220');
    set(hEarlyObject, 'PaperUnits', 'inches', ...
        'PaperSize', [14.5 11.0], ...
        'PaperPosition', [0 0 14.5 11.0]);
    print(hEarlyObject, earlyObjectPdfFile, '-dpdf', '-painters');
    savefig(hEarlyObject, earlyObjectFigFile);
    OUT.resultFile = resultFile;
    OUT.summaryFile = summaryFile;
    OUT.groupFile = groupFile;
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.objectSummaryFile = objectSummaryFile;
    OUT.objectGroupFile = objectGroupFile;
    OUT.objectPngFile = objectPngFile;
    OUT.objectPdfFile = objectPdfFile;
    OUT.objectFigFile = objectFigFile;
    OUT.earlyObjectSummaryFile = earlyObjectSummaryFile;
    OUT.earlyObjectGroupFile = earlyObjectGroupFile;
    OUT.earlyObjectPngFile = earlyObjectPngFile;
    OUT.earlyObjectPdfFile = earlyObjectPdfFile;
    OUT.earlyObjectFigFile = earlyObjectFigFile;
    fprintf('Saved %s\n', resultFile);
    fprintf('Saved %s\n', pngFile);
    fprintf('Saved %s\n', objectPngFile);
    fprintf('Saved %s\n', earlyObjectPngFile);
end
if opt.CueSplit
    comboByArea = [earlyAreaCombo; {itAreaCombo}];
    sitesByArea = [earlyAreaSites; {itAreaSites}];
    OUT.cue = analyzeCueSplit(comboByArea, sitesByArea, areaNames, ...
        itObjectNames, timeMs, opt, visibleState, metadataDir, figuresDir);
end
end


function combo = buildAreaComboTraces(m, trialsByStimulus, Tall, ...
        predictor, source, sourceRows, sites, timeMs, nTrials, verbose)
nSites = numel(sites);
nEligible = numel(source.eligibleQuartets);
nTimes = numel(timeMs);
maxCombinations = nSites * nEligible;
trace = nan(maxCombinations, nTimes, 'single');
siteColumn = nan(maxCombinations,1);
quartetColumn = nan(maxCombinations,1);
objectColumn = strings(maxCombinations,1);
cueColumn = nan(maxCombinations,1);
growthColumn = nan(maxCombinations,1);
pixelColumn = nan(maxCombinations,1);
euclideanColumn = nan(maxCombinations,1);
next = 0;

for selectedIndex = 1:nSites
    site = sites(selectedIndex);
    sourceRow = sourceRows(selectedIndex);
    siteData = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(siteData), [nTrials nTimes]), ...
        'Unexpected raw-data slice for site %d.', site);
    normalization = loadSelectionNormalization( ...
        sourceSelectionFile(source), site);
    siteData = siteData / normalization.sdSpont;

    stimulusMean = nan(numel(Tall), nTimes, 'single');
    for stimulus = 1:numel(Tall)
        trialIndices = trialsByStimulus{stimulus};
        if ~isempty(trialIndices)
            stimulusMean(stimulus,:) = single(mean( ...
                siteData(trialIndices,:), 1, 'omitnan'));
        end
    end

    nSiteCombinations = 0;
    for eligibleIndex = 1:nEligible
        quartet = double(source.eligibleQuartets(eligibleIndex));
        objectName = source.rfObjectByQuartet(sourceRow, eligibleIndex);
        if objectName == ""
            continue;
        end
        growth = predictor.growthCone(site, quartet);
        if ~isfinite(growth)
            error(['Growth-cone predictor missing for site %d, quartet %d, ' ...
                'object %s.'], site, quartet, objectName);
        end
        stimuli = 4 * (quartet - 1) + (1:4);
        attendedObject = string({Tall(stimuli).attendedObject});
        targetStimuli = stimuli(attendedObject == objectName);
        distractorStimuli = stimuli(attendedObject ~= objectName);
        assert(numel(targetStimuli) == 2 && numel(distractorStimuli) == 2, ...
            'Quartet %d has invalid T/D stimulus counts.', quartet);

        next = next + 1;
        nSiteCombinations = nSiteCombinations + 1;
        trace(next,:) = mean(stimulusMean(targetStimuli,:), 1, 'omitnan') - ...
            mean(stimulusMean(distractorStimuli,:), 1, 'omitnan');
        siteColumn(next) = site;
        quartetColumn(next) = quartet;
        objectColumn(next) = objectName;
        cueColumn(next) = double(predictor.activeCue(site, quartet));
        growthColumn(next) = growth;
        pixelColumn(next) = predictor.pixelPathDeg(site, quartet);
        euclideanColumn(next) = predictor.euclideanDeg(site, quartet);
    end
    assert(nSiteCombinations == source.siteTable.nQuartets(sourceRow), ...
        ['Predictor-qualified quartet count does not reproduce the source ' ...
         'attention analysis for site %d.'], site);

    siteRows = siteColumn(1:next) == site;
    late = timeMs >= 300 & timeMs <= 500;
    observedLate = mean(mean(double(trace(siteRows,late)), 2, ...
        'omitnan'), 'omitnan');
    expectedLate = source.siteTable.muT(sourceRow) - ...
        source.siteTable.muD(sourceRow);
    assert(abs(observedLate - expectedLate) < 1e-5, ...
        'Time-resolved T-D does not reproduce site %d late effect.', site);

    if verbose && (selectedIndex == 1 || mod(selectedIndex,10) == 0 || ...
            selectedIndex == nSites)
        fprintf('Comp4 growth timing %s: site %d/%d\n', ...
            source.area, selectedIndex, nSites);
    end
end

trace = trace(1:next,:);
comboTable = table(siteColumn(1:next), quartetColumn(1:next), ...
    objectColumn(1:next), cueColumn(1:next), growthColumn(1:next), ...
    pixelColumn(1:next), euclideanColumn(1:next), ...
    'VariableNames', {'site', 'quartet', 'object', 'cueIndex', ...
    'growthCone', 'pixelPathDeg', 'euclideanDeg'});
assert(all(isfinite(comboTable.growthCone)) && ...
    all(isfinite(comboTable.pixelPathDeg)) && ...
    all(isfinite(comboTable.euclideanDeg)), ...
    'One or more retained combinations lack predictors.');
combo = struct('table', comboTable, 'trace', trace);
end


function file = sourceSelectionFile(source)
% The source area does not duplicate this common path; recover it from the
% persistent normalization loader initialized by the parent result.
persistent selectionFile
if isempty(selectionFile)
    cfg = config();
    selectionFile = fullfile(cfg.resultsRoot, 'Comp4', 'metadata', ...
        'comp4_visual_responsiveness_color_windows.mat');
end
file = selectionFile;
assert(isfile(file), 'Missing %s.', file);
assert(isstruct(source), 'Invalid source area.');
end


function selection = loadSelectionNormalization(selectionFile, site)
persistent cachedFile cachedTable
if isempty(cachedFile) || ~strcmp(cachedFile, selectionFile)
    S = load(selectionFile, 'resultToSave');
    cachedTable = S.resultToSave.siteTable;
    cachedFile = selectionFile;
end
selection = cachedTable(site,:);
assert(selection.site == site && isfinite(selection.sdSpont) && ...
    selection.sdSpont > 0, ...
    'Invalid spontaneous normalization for site %d.', site);
end


function result = summarizeArea(areaName, sites, combo, timeMs, opt, ...
        bootstrapSiteIndices)
if nargin < 6
    bootstrapSiteIndices = [];
end
groupIndex = equalCountGroups(combo.table.growthCone, opt.NGroups);
combo.table.group = groupIndex;
uniqueSites = sites(:);
nSites = numel(uniqueSites);
nTimes = numel(timeMs);
siteGroupTrace = nan(nSites, opt.NGroups, nTimes, 'single');
for siteIndex = 1:nSites
    site = uniqueSites(siteIndex);
    for group = 1:opt.NGroups
        rows = combo.table.site == site & combo.table.group == group;
        if any(rows)
            siteGroupTrace(siteIndex,group,:) = mean( ...
                combo.trace(rows,:), 1, 'omitnan');
        end
    end
end

baselineMask = timeMs >= opt.BaselineWindowMs(1) & ...
    timeMs <= opt.BaselineWindowMs(2);
assert(any(baselineMask), 'No samples fall in BaselineWindowMs.');
baseline = mean(siteGroupTrace(:,:,baselineMask), 3, 'omitnan');
siteGroupTrace = siteGroupTrace - baseline;

sampleInterval = median(diff(timeMs));
smoothSamples = max(1, round(opt.SmoothWindowMs / sampleInterval));
if mod(smoothSamples,2) == 0
    smoothSamples = smoothSamples + 1;
end
siteGroupTrace = movmean(siteGroupTrace, smoothSamples, 3, 'omitnan');
groupMean = reshape(mean(siteGroupTrace, 1, 'omitnan'), ...
    opt.NGroups, nTimes);

growthMin = nan(opt.NGroups,1);
growthMax = nan(opt.NGroups,1);
growthMedian = nan(opt.NGroups,1);
nCombinations = zeros(opt.NGroups,1);
nGroupSites = zeros(opt.NGroups,1);
for group = 1:opt.NGroups
    rows = combo.table.group == group;
    values = combo.table.growthCone(rows);
    growthMin(group) = min(values);
    growthMax(group) = max(values);
    growthMedian(group) = median(values);
    nCombinations(group) = nnz(rows);
    nGroupSites(group) = numel(unique(combo.table.site(rows)));
end

fitSample = subsampleTimes(timeMs, opt.FitSampleStepMs);
fitInput = makeFitInput(groupMean(:,fitSample), timeMs(fitSample), ...
    growthMedian);
fit = fit_grouped_alonggc_sigmoid_sharedslope(fitInput, ...
    'fitStartMs', opt.FitStartMs, 'fitEndMs', opt.FitEndMs, ...
    'smoothW', 1, 'plotMode', 'none', ...
    'useT50SEWeightedRegression', false, 'verbose', false);

[bootstrap, sustainedOnset] = bootstrapArea(siteGroupTrace, timeMs, ...
    growthMedian, fitSample, opt, bootstrapSiteIndices);
t50 = fit.summary.t50;
t50CILow = percentileColumn(bootstrap.t50, 2.5);
t50CIHigh = percentileColumn(bootstrap.t50, 97.5);
timingIdentifiable = isfinite(sustainedOnset) & isfinite(t50);
regression = linearRegression(growthMedian(timingIdentifiable), ...
    t50(timingIdentifiable));
bootstrap.slope = bootstrapSlopes(bootstrap.t50, growthMedian, ...
    timingIdentifiable);
validSlopes = bootstrap.slope(isfinite(bootstrap.slope));
slopeCI = [NaN NaN];
if ~isempty(validSlopes)
    slopeCI = prctile(validSlopes, [2.5 97.5]);
end

groupTable = table((1:opt.NGroups).', nCombinations, nGroupSites, ...
    growthMin, growthMax, growthMedian, t50, t50CILow, t50CIHigh, ...
    sustainedOnset, timingIdentifiable, ...
    'VariableNames', {'group', 'nCombinations', ...
    'nSites', 'growthMin', 'growthMax', 'growthMedian', 't50', ...
    't50CILow', 't50CIHigh', 'sustainedCIOnset', ...
    'timingIdentifiable'});

result = struct();
result.area = areaName;
result.sites = sites;
result.comboTable = combo.table;
result.siteGroupTrace = siteGroupTrace;
result.groupMean = groupMean;
result.groupTable = groupTable;
result.fit = removeFitGraphics(fit);
result.regression = regression;
result.bootstrapT50 = bootstrap.t50;
result.bootstrapSlope = bootstrap.slope;
result.slopeMsPerGrowthCone = regression.slope;
result.slopeIntercept = regression.intercept;
result.slopeCILow = slopeCI(1);
result.slopeCIHigh = slopeCI(2);
result.predictorCorrelation = predictorCorrelation(combo.table);
result.smoothSamples = smoothSamples;
end


function group = equalCountGroups(value, nGroups)
[~, order] = sort(value, 'ascend');
group = zeros(numel(value),1);
for rank = 1:numel(value)
    group(order(rank)) = floor((rank-1) * nGroups / numel(value)) + 1;
end
end


function sample = subsampleTimes(timeMs, stepMs)
target = min(timeMs):stepMs:max(timeMs);
sample = false(size(timeMs));
for index = 1:numel(target)
    [~, nearest] = min(abs(timeMs - target(index)));
    sample(nearest) = true;
end
end


function G = makeFitInput(groupMean, timeMs, growthMedian)
nGroups = size(groupMean,1);
G = struct();
G.groupMeanSigned = double(groupMean);
G.timeWindows = [double(timeMs(:)), double(timeMs(:))];
G.groupSummary = table((1:nGroups).', growthMedian(:), ...
    growthMedian(:), 'VariableNames', ...
    {'groupIdx', 'alongMin', 'alongMax'});
G.meta = struct('groupingVar', 'growthCone');
end


function [bootstrap, onset] = bootstrapArea(siteGroupTrace, timeMs, ...
        growthMedian, fitSample, opt, bootstrapSiteIndices)
nSites = size(siteGroupTrace,1);
nGroups = size(siteGroupTrace,2);
nTimes = size(siteGroupTrace,3);
nBoot = opt.BootstrapIterations;
if ~isempty(bootstrapSiteIndices)
    assert(isequal(size(bootstrapSiteIndices), [nSites nBoot]), ...
        'Paired bootstrap site indices have the wrong size.');
end
bootMean = nan(nBoot, nGroups, nTimes, 'single');
bootT50 = nan(nBoot, nGroups);
bootSlope = nan(nBoot,1);
for iteration = 1:nBoot
    if isempty(bootstrapSiteIndices)
        sampledSites = randi(nSites, nSites, 1);
    else
        sampledSites = bootstrapSiteIndices(:,iteration);
    end
    meanTrace = reshape(mean(siteGroupTrace(sampledSites,:,:), ...
        1, 'omitnan'), nGroups, nTimes);
    bootMean(iteration,:,:) = single(meanTrace);
    G = makeFitInput(meanTrace(:,fitSample), timeMs(fitSample), ...
        growthMedian);
    try
        fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
            'fitStartMs', opt.FitStartMs, 'fitEndMs', opt.FitEndMs, ...
            'smoothW', 1, 'plotMode', 'none', ...
            'useT50SEWeightedRegression', false, 'verbose', false);
        bootT50(iteration,:) = fit.summary.t50.';
        bootSlope(iteration) = fit.regression.slope;
    catch
        % Keep failed bootstrap fits as NaN; valid-fit counts are retained.
    end
end

onset = nan(nGroups,1);
minimumSamples = max(1, ceil(opt.SustainedOnsetMs / ...
    median(diff(timeMs))));
for group = 1:nGroups
    values = double(squeeze(bootMean(:,group,:)));
    lower = prctile(values, 2.5, 1);
    candidate = timeMs >= opt.OnsetSearchStartMs & ...
        timeMs <= opt.FitEndMs & lower > 0;
    first = firstSustained(candidate, minimumSamples);
    if isfinite(first)
        onset(group) = timeMs(first);
    end
end
bootstrap = struct('t50', bootT50, 'slope', bootSlope, ...
    'nValidFits', sum(all(isfinite(bootT50),2)));
end


function slope = bootstrapSlopes(bootT50, growthMedian, validGroup)
slope = nan(size(bootT50,1),1);
for iteration = 1:size(bootT50,1)
    valid = validGroup(:).' & isfinite(bootT50(iteration,:));
    if nnz(valid) >= 2
        coefficients = polyfit(growthMedian(valid), ...
            bootT50(iteration,valid).', 1);
        slope(iteration) = coefficients(1);
    end
end
end


function result = linearRegression(x, y)
x = double(x(:));
y = double(y(:));
valid = isfinite(x) & isfinite(y);
x = x(valid);
y = y(valid);
result = struct('slope', NaN, 'intercept', NaN, 'r2', NaN, ...
    'pValueSlope', NaN, 'stderrSlope', NaN, 'n', numel(x));
if numel(x) < 2
    return;
end
X = [ones(numel(x),1), x];
coefficients = X \ y;
result.intercept = coefficients(1);
result.slope = coefficients(2);
yHat = X * coefficients;
residual = y - yHat;
ssResidual = sum(residual.^2);
ssTotal = sum((y - mean(y)).^2);
if ssTotal > 0
    result.r2 = 1 - ssResidual / ssTotal;
end
degreesFreedom = numel(x) - 2;
if degreesFreedom <= 0
    return;
end
covariance = (ssResidual / degreesFreedom) * inv(X.' * X); %#ok<MINV>
result.stderrSlope = sqrt(max(covariance(2,2), 0));
if result.stderrSlope > 0
    tStatistic = result.slope / result.stderrSlope;
    betaArgument = degreesFreedom / ...
        (degreesFreedom + tStatistic.^2);
    result.pValueSlope = betainc(betaArgument, degreesFreedom/2, 0.5);
elseif result.slope == 0
    result.pValueSlope = 1;
end
end


function index = firstSustained(mask, minimumSamples)
mask = logical(mask(:).');
runLength = conv(double(mask), ones(1,minimumSamples), 'valid');
start = find(runLength >= minimumSamples, 1, 'first');
if isempty(start)
    index = NaN;
else
    index = start;
end
end


function value = percentileColumn(matrix, percentile)
value = nan(size(matrix,2),1);
for column = 1:size(matrix,2)
    x = matrix(:,column);
    x = x(isfinite(x));
    if ~isempty(x)
        value(column) = prctile(x, percentile);
    end
end
end


function fit = removeFitGraphics(fit)
fields = {'fig', 'ax', 'figRegression', 'axRegression'};
for index = 1:numel(fields)
    if isfield(fit, fields{index})
        fit.(fields{index}) = [];
    end
end
end


function plotRegressionResult(ax, result, colors, showLegend)
hold(ax, 'on');
x = result.groupTable.growthMedian;
y = result.groupTable.t50;
lowerError = y - result.groupTable.t50CILow;
upperError = result.groupTable.t50CIHigh - y;
t50Handle = errorbar(ax, x, y, lowerError, upperError, 'o', ...
    'Color', [0.20 0.20 0.20], 'MarkerFaceColor', colors(4,:), ...
    'MarkerEdgeColor', [0.15 0.15 0.15], 'MarkerSize', 7, ...
    'LineWidth', 1.1, 'CapSize', 0, ...
    'DisplayName', 'Sigmoid t50 (95% site bootstrap CI)');
valid = result.groupTable.timingIdentifiable & isfinite(x) & isfinite(y);
if nnz(valid) >= 2
    xLine = linspace(min(x(valid)), max(x(valid)), 100);
    yLine = result.slopeIntercept + result.slopeMsPerGrowthCone*xLine;
    plot(ax, xLine, yLine, 'r-', 'LineWidth', 1.8, ...
        'HandleVisibility', 'off');
end
invalid = ~result.groupTable.timingIdentifiable & isfinite(x) & isfinite(y);
if any(invalid)
    plot(ax, x(invalid), y(invalid), 'o', 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', [0.45 0.45 0.45], 'MarkerSize', 7, ...
        'LineWidth', 1.0, 'HandleVisibility', 'off');
end
onsetHandle = gobjects(1);
for group = 1:height(result.groupTable)
    if isfinite(result.groupTable.sustainedCIOnset(group))
        onsetPoint = plot(ax, x(group), ...
            result.groupTable.sustainedCIOnset(group), 'v', ...
            'MarkerFaceColor', [0.95 0.72 0.12], ...
            'MarkerEdgeColor', [0.25 0.25 0.25], 'MarkerSize', 6);
        if ~isgraphics(onsetHandle)
            onsetHandle = onsetPoint;
            onsetHandle.DisplayName = 'First sustained lower-CI > 0';
        else
            onsetPoint.HandleVisibility = 'off';
        end
    end
end
grid(ax, 'on');
box(ax, 'off');
xlabel(ax, 'Predicted cue-to-RF distance (growth cones)');
ylabel(ax, 'Attention timing (ms)');
if showLegend
    if isgraphics(onsetHandle)
        legend(ax, [t50Handle onsetHandle], 'Location', 'best', ...
            'FontSize', 8);
    else
        legend(ax, t50Handle, 'Location', 'best', 'FontSize', 8);
    end
end
end


function difference = pairedObjectSlopeDifference(monkey, crocodile, ...
        timeMs, opt)
assert(isequal(monkey.sites, crocodile.sites), ...
    'Monkey and crocodile IT site orders differ.');
nSites = numel(monkey.sites);
fitSample = subsampleTimes(timeMs, opt.FitSampleStepMs);
nBootstrap = opt.BootstrapIterations;
bootstrapDifference = nan(nBootstrap,1);
for iteration = 1:nBootstrap
    sampledSites = randi(nSites, nSites, 1);
    monkeySlope = sampledResultSlope(monkey, sampledSites, ...
        timeMs, fitSample, opt);
    crocodileSlope = sampledResultSlope(crocodile, sampledSites, ...
        timeMs, fitSample, opt);
    bootstrapDifference(iteration) = monkeySlope - crocodileSlope;
end
valid = bootstrapDifference(isfinite(bootstrapDifference));
assert(numel(valid) >= 0.8 * nBootstrap, ...
    'Too few valid paired object bootstrap fits.');
difference = struct();
difference.definition = 'monkey slope minus crocodile slope';
difference.estimate = monkey.slopeMsPerGrowthCone - ...
    crocodile.slopeMsPerGrowthCone;
ci = prctile(valid, [2.5 97.5]);
difference.ciLow = ci(1);
difference.ciHigh = ci(2);
tailLow = (nnz(valid <= 0) + 1) / (numel(valid) + 1);
tailHigh = (nnz(valid >= 0) + 1) / (numel(valid) + 1);
difference.pValue = min(1, 2 * min(tailLow, tailHigh));
difference.bootstrapDifference = bootstrapDifference;
difference.nValidBootstrap = numel(valid);
end


function slope = sampledResultSlope(result, sampledSites, timeMs, ...
        fitSample, opt)
nGroups = size(result.siteGroupTrace,2);
nTimes = size(result.siteGroupTrace,3);
meanTrace = reshape(mean(result.siteGroupTrace(sampledSites,:,:), ...
    1, 'omitnan'), nGroups, nTimes);
growthMedian = result.groupTable.growthMedian;
G = makeFitInput(meanTrace(:,fitSample), timeMs(fitSample), growthMedian);
slope = NaN;
try
    fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
        'fitStartMs', opt.FitStartMs, 'fitEndMs', opt.FitEndMs, ...
        'smoothW', 1, 'plotMode', 'none', ...
        'useT50SEWeightedRegression', false, 'verbose', false);
    t50 = fit.summary.t50;
    valid = result.groupTable.timingIdentifiable & isfinite(t50);
    regression = linearRegression(growthMedian(valid), t50(valid));
    slope = regression.slope;
catch
    % Leave failed fits as NaN.
end
end


function value = upperFirst(value)
value(1) = upper(value(1));
end


function tableOut = predictorCorrelation(comboTable)
names = {'growthCone', 'pixelPathDeg', 'euclideanDeg'};
R = corr(table2array(comboTable(:,names)), 'Rows', 'complete', ...
    'Type', 'Spearman');
tableOut = array2table(R, 'VariableNames', names, 'RowNames', names);
end


function cueOut = analyzeCueSplit(comboByArea, sitesByArea, areaNames, ...
        objectNames, timeMs, opt, visibleState, metadataDir, figuresDir)
cueResults = struct([]);
comparisonDetails = struct([]);
for areaIndex = 1:numel(areaNames)
    combo = comboByArea{areaIndex};
    sites = sitesByArea{areaIndex};
    for objectIndex = 1:numel(objectNames)
        sampledSites = randi(numel(sites), numel(sites), ...
            opt.BootstrapIterations);
        pair = struct([]);
        for cueIndex = 1:2
            rows = combo.table.object == objectNames(objectIndex) & ...
                combo.table.cueIndex == cueIndex;
            assert(any(rows), 'No %s %s cue-%d site-quartets.', ...
                areaNames(areaIndex), objectNames(objectIndex), cueIndex);
            cueCombo = struct('table', combo.table(rows,:), ...
                'trace', combo.trace(rows,:));
            cueResult = summarizeArea( ...
                areaNames(areaIndex) + " " + objectNames(objectIndex) + ...
                " cue " + string(cueIndex), sites, cueCombo, timeMs, ...
                opt, sampledSites);
            if isempty(cueResults)
                cueResults = cueResult;
                pair = cueResult;
            else
                cueResults(end+1,1) = cueResult; %#ok<AGROW>
                if isempty(pair)
                    pair = cueResult;
                else
                    pair(end+1,1) = cueResult; %#ok<AGROW>
                end
            end
            fprintf('%s %s cue %d: %d site-quartets, %d timing groups\n', ...
                areaNames(areaIndex), objectNames(objectIndex), cueIndex, ...
                height(cueResult.comboTable), ...
                nnz(cueResult.groupTable.timingIdentifiable));
        end
        comparison = pairedCueTimingComparison(pair(1), pair(2), ...
            areaNames(areaIndex), objectNames(objectIndex), ...
            opt.BootstrapIterations);
        if isempty(comparisonDetails)
            comparisonDetails = comparison;
        else
            comparisonDetails(end+1,1) = comparison; %#ok<AGROW>
        end
    end
end

cueArea = repelem(areaNames, 4);
cueObject = repmat(repelem(objectNames, 2), numel(areaNames), 1);
cueIndex = repmat([1; 2], numel(areaNames)*numel(objectNames), 1);
summary = table(cueArea, cueObject, cueIndex, ...
    arrayfun(@(x) numel(unique(x.comboTable.site)), cueResults), ...
    arrayfun(@(x) height(x.comboTable), cueResults), ...
    arrayfun(@(x) nnz(x.groupTable.timingIdentifiable), cueResults), ...
    [cueResults.slopeMsPerGrowthCone].', ...
    [cueResults.slopeCILow].', [cueResults.slopeCIHigh].', ...
    arrayfun(@(x) x.regression.pValueSlope, cueResults), ...
    arrayfun(@(x) x.regression.r2, cueResults), ...
    'VariableNames', {'area', 'object', 'cueIndex', 'nSites', ...
    'nSiteQuartets', 'nIdentifiedGroups', 'slopeMsPerGrowthCone', ...
    'slopeCILow', 'slopeCIHigh', 'regressionPValue', 'regressionR2'});
comparisonSummary = table( ...
    [comparisonDetails.area].', [comparisonDetails.object].', ...
    [comparisonDetails.referenceDistance].', ...
    [comparisonDetails.nGroupsCue1].', ...
    [comparisonDetails.nGroupsCue2].', ...
    [comparisonDetails.slopeDifference].', ...
    [comparisonDetails.slopeCILow].', ...
    [comparisonDetails.slopeCIHigh].', ...
    [comparisonDetails.slopePValue].', ...
    [comparisonDetails.latencyDifference].', ...
    [comparisonDetails.latencyCILow].', ...
    [comparisonDetails.latencyCIHigh].', ...
    [comparisonDetails.latencyPValue].', ...
    [comparisonDetails.nValidBootstrap].', ...
    'VariableNames', {'area', 'object', 'referenceGrowthCone', ...
    'nGroupsCue1', 'nGroupsCue2', 'cue2MinusCue1Slope', ...
    'slopeCILow', 'slopeCIHigh', 'slopePValue', ...
    'cue2MinusCue1LatencyMs', 'latencyCILow', 'latencyCIHigh', ...
    'latencyPValue', 'nValidBootstrap'});

h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 growth-cone timing by object and cue', ...
    'NumberTitle', 'off', 'Position', [80 50 2400 1650]);
layout = tiledlayout(h, 3, 4, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
colors = parula(opt.NGroups);
axesHandles = gobjects(3,4);
for areaIndex = 1:3
    timingValues = [];
    for panelIndex = 1:4
        resultIndex = 4*(areaIndex-1) + panelIndex;
        result = cueResults(resultIndex);
        ax = nexttile(layout, resultIndex);
        axesHandles(areaIndex,panelIndex) = ax;
        plotRegressionResult(ax, result, colors, resultIndex == 1);
        title(ax, {sprintf('%s %s | cue %d', ...
            areaNames(areaIndex), cueObject(resultIndex), ...
            cueIndex(resultIndex)), ...
            sprintf('%d pairs, %d groups, slope %.1f [%.1f, %.1f]', ...
            summary.nSiteQuartets(resultIndex), ...
            summary.nIdentifiedGroups(resultIndex), ...
            result.slopeMsPerGrowthCone, result.slopeCILow, ...
            result.slopeCIHigh)}, 'FontWeight', 'bold');
        groupTable = result.groupTable;
        timingValues = [timingValues; groupTable.t50CILow; ...
            groupTable.t50CIHigh; groupTable.sustainedCIOnset]; %#ok<AGROW>
    end
    timingValues = timingValues(isfinite(timingValues));
    assert(~isempty(timingValues), ...
        'No finite cue-specific timing values for %s.', ...
        areaNames(areaIndex));
    tickStep = 50;
    timingLimits = [floor(min(timingValues)/tickStep)*tickStep - tickStep, ...
        ceil(max(timingValues)/tickStep)*tickStep + tickStep];
    for panelIndex = 1:4
        ylim(axesHandles(areaIndex,panelIndex), timingLimits);
    end
end
title(layout, 'Comp4 attention timing by RF object and active cue', ...
    'FontWeight', 'bold');
xlabel(layout, sprintf(['Only sites with significant overall 300-500 ms ' ...
    'attention effects; paired site bootstrap, %d iterations'], ...
    opt.BootstrapIterations));

cueOut = struct('description', ['Comp4 attention timing by active cue, ' ...
    'split within each area and RF object. Cue 1 and cue 2 are fit in ' ...
    'separate equal-count growth-distance groups. Site-bootstrap draws ' ...
    'are paired across cues within each area-object combination. ' ...
    'Comparisons are exploratory and uncorrected across six pairs.'], ...
    'result', cueResults, 'summary', summary, ...
    'comparison', comparisonDetails, ...
    'comparisonSummary', comparisonSummary, 'figure', h);
fprintf('Comp4 growth-cone timing by object and cue\n');
disp(summary);
fprintf('Cue 2 minus cue 1 comparisons at a shared growth distance\n');
disp(comparisonSummary);

if opt.SaveCueOutputs
    if exist(metadataDir, 'dir') ~= 7
        mkdir(metadataDir);
    end
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_growth_cone_attention_timing_by_object_and_cue';
    resultFile = fullfile(metadataDir, [stem '.mat']);
    summaryFile = fullfile(metadataDir, [stem '_summary.csv']);
    comparisonFile = fullfile(metadataDir, [stem '_cue_comparisons.csv']);
    groupFile = fullfile(metadataDir, [stem '_groups.csv']);
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    cueToSave = rmfield(cueOut, 'figure');
    save(resultFile, 'cueToSave', '-v7.3');
    writetable(summary, summaryFile);
    writetable(comparisonSummary, comparisonFile);
    groupTables = cell(numel(cueResults),1);
    for resultIndex = 1:numel(cueResults)
        groupTables{resultIndex} = addvars( ...
            cueResults(resultIndex).groupTable, ...
            repmat(cueArea(resultIndex), opt.NGroups, 1), ...
            repmat(cueObject(resultIndex), opt.NGroups, 1), ...
            repmat(cueIndex(resultIndex), opt.NGroups, 1), ...
            'Before', 1, ...
            'NewVariableNames', {'area', 'object', 'cueIndex'});
    end
    writetable(vertcat(groupTables{:}), groupFile);
    print(h, pngFile, '-dpng', '-r180');
    set(h, 'PaperUnits', 'inches', 'PaperSize', [24 16.5], ...
        'PaperPosition', [0 0 24 16.5]);
    print(h, pdfFile, '-dpdf', '-painters');
    savefig(h, figFile);
    cueOut.resultFile = resultFile;
    cueOut.summaryFile = summaryFile;
    cueOut.comparisonFile = comparisonFile;
    cueOut.groupFile = groupFile;
    cueOut.pngFile = pngFile;
    cueOut.pdfFile = pdfFile;
    cueOut.figFile = figFile;
    fprintf('Saved %s\n', pngFile);
end
end


function comparison = pairedCueTimingComparison(cue1, cue2, area, object, ...
        nBootstrap)
assert(isequal(cue1.sites, cue2.sites), ...
    'Cue-specific site orders differ for %s %s.', area, object);
first = cue1.groupTable;
second = cue2.groupTable;
x1 = first.growthMedian;
x2 = second.growthMedian;
valid1 = first.timingIdentifiable & isfinite(x1) & isfinite(first.t50);
valid2 = second.timingIdentifiable & isfinite(x2) & isfinite(second.t50);
comparison = struct('area', area, 'object', object, ...
    'referenceDistance', NaN, 'nGroupsCue1', nnz(valid1), ...
    'nGroupsCue2', nnz(valid2), 'slopeDifference', NaN, ...
    'slopeCILow', NaN, 'slopeCIHigh', NaN, 'slopePValue', NaN, ...
    'latencyDifference', NaN, 'latencyCILow', NaN, ...
    'latencyCIHigh', NaN, 'latencyPValue', NaN, ...
    'nValidBootstrap', 0, ...
    'bootstrapSlopeDifference', nan(nBootstrap,1), ...
    'bootstrapLatencyDifference', nan(nBootstrap,1));
if nnz(valid1) < 3 || nnz(valid2) < 3
    return;
end
commonLow = max(min(x1(valid1)), min(x2(valid2)));
commonHigh = min(max(x1(valid1)), max(x2(valid2)));
if commonHigh <= commonLow
    return;
end
comparison.referenceDistance = (commonLow + commonHigh)/2;
comparison.slopeDifference = cue2.slopeMsPerGrowthCone - ...
    cue1.slopeMsPerGrowthCone;
comparison.latencyDifference = ...
    cue2.slopeIntercept + cue2.slopeMsPerGrowthCone * ...
    comparison.referenceDistance - ...
    (cue1.slopeIntercept + cue1.slopeMsPerGrowthCone * ...
    comparison.referenceDistance);
for iteration = 1:nBootstrap
    y1 = cue1.bootstrapT50(iteration,:).';
    y2 = cue2.bootstrapT50(iteration,:).';
    fit1 = linearRegression(x1(valid1 & isfinite(y1)), ...
        y1(valid1 & isfinite(y1)));
    fit2 = linearRegression(x2(valid2 & isfinite(y2)), ...
        y2(valid2 & isfinite(y2)));
    if fit1.n < 3 || fit2.n < 3
        continue;
    end
    comparison.bootstrapSlopeDifference(iteration) = ...
        fit2.slope - fit1.slope;
    comparison.bootstrapLatencyDifference(iteration) = ...
        fit2.intercept + fit2.slope * comparison.referenceDistance - ...
        (fit1.intercept + fit1.slope * comparison.referenceDistance);
end
[comparison.slopeCILow, comparison.slopeCIHigh, ...
    comparison.slopePValue, comparison.nValidBootstrap] = ...
    pairedBootstrapInterval(comparison.bootstrapSlopeDifference, ...
    nBootstrap);
[comparison.latencyCILow, comparison.latencyCIHigh, ...
    comparison.latencyPValue] = ...
    pairedBootstrapInterval(comparison.bootstrapLatencyDifference, ...
    nBootstrap);
end


function [ciLow, ciHigh, pValue, nValid] = pairedBootstrapInterval( ...
        draws, nBootstrap)
valid = draws(isfinite(draws));
nValid = numel(valid);
ciLow = NaN;
ciHigh = NaN;
pValue = NaN;
if nValid < 0.8 * nBootstrap
    return;
end
ci = prctile(valid, [2.5 97.5]);
ciLow = ci(1);
ciHigh = ci(2);
tailLow = (nnz(valid <= 0) + 1) / (nValid + 1);
tailHigh = (nnz(valid >= 0) + 1) / (nValid + 1);
pValue = min(1, 2 * min(tailLow, tailHigh));
end
