function OUT = Plot_Comp4_Attention_Timecourses(varargin)
%PLOT_COMP4_ATTENTION_TIMECOURSES Plot T and D responses in V1, V4, and IT.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('SmoothWindowMs', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Verbose', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SplitRFObject', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
attentionFile = fullfile(metadataDir, ...
    'comp4_attention_index_histograms_V1_V4_IT_300_500ms.mat');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
assert(isfile(attentionFile), ...
    'Missing %s. Run Analyze_Comp4_Attention_Index_Histograms first.', ...
    attentionFile);
assert(isfile(rfFile), 'Missing %s.', rfFile);
assert(isfile(trialFile), 'Missing %s.', trialFile);

AttentionData = load(attentionFile, 'resultToSave');
attention = AttentionData.resultToSave;
RFData = load(rfFile, 'OUT');
Tall = RFData.OUT.Tall_Comp4;
m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites, nTrials, nTimes] = size(m, 'ALLMUA');
assert(nAllSites == 1024 && size(ALLMAT,1) == nTrials && ...
    numel(timeMs) == nTimes, 'Raw Comp4 data dimensions disagree.');
assert(size(ALLMAT,2) >= 9, 'ALLMAT lacks correctness column 9.');

stimulus = ALLMAT(:,1);
correct = ALLMAT(:,9) == 1;
nStimuli = max(stimulus);
trialsByStimulus = cell(nStimuli, 1);
for stim = 1:nStimuli
    trialsByStimulus{stim} = find(correct & stimulus == stim);
end

areaNames = ["V1"; "V4"; "IT"];
rfObjects = "";
if opt.SplitRFObject
    rfObjects = ["monkey"; "crocodile"];
end
nObjects = numel(rfObjects);
areaResults = struct([]);
for areaIndex = 1:numel(areaNames)
    source = attention.area(areaIndex);
    assert(source.area == areaNames(areaIndex), ...
        'Attention-result area order is invalid.');
    significant = source.siteTable.validSite & ...
        source.siteTable.pValue < opt.Alpha;
    significantRows = find(significant);
    significantSites = double(source.siteTable.site(significant));
    nSites = numel(significantSites);
    assert(nSites > 0, 'No significant %s sites were found.', ...
        areaNames(areaIndex));

    target = nan(nSites, nTimes, nObjects);
    distractor = nan(nSites, nTimes, nObjects);
    nQuartets = nan(nSites, nObjects);
    for selectedIndex = 1:nSites
        sourceRow = significantRows(selectedIndex);
        site = significantSites(selectedIndex);
        siteData = double(squeeze(m.ALLMUA(site,:,:)));
        assert(isequal(size(siteData), [nTrials nTimes]), ...
            'Unexpected raw-data slice for site %d.', site);
        [pooledTarget, pooledDistractor, nPooled] = siteTimecourses( ...
            siteData, sourceRow, source, trialsByStimulus, Tall, "");
        selection = loadSelectionNormalization(attention.sourceSelectionFile, site);
        muSpont = selection.muSpont;
        sdSpont = selection.sdSpont;
        pooledTarget = (pooledTarget - muSpont) / sdSpont;
        pooledDistractor = (pooledDistractor - muSpont) / sdSpont;
        validateLateMean(timeMs, pooledTarget, pooledDistractor, ...
            source.siteTable.muT(sourceRow), ...
            source.siteTable.muD(sourceRow), site);
        for objectIndex = 1:nObjects
            if opt.SplitRFObject
                [objectTarget, objectDistractor, nUsed] = siteTimecourses( ...
                    siteData, sourceRow, source, trialsByStimulus, Tall, ...
                    rfObjects(objectIndex));
                assert(nUsed > 0, 'Site %d has no %s RF quartets.', ...
                    site, rfObjects(objectIndex));
                target(selectedIndex,:,objectIndex) = ...
                    (objectTarget - muSpont) / sdSpont;
                distractor(selectedIndex,:,objectIndex) = ...
                    (objectDistractor - muSpont) / sdSpont;
            else
                nUsed = nPooled;
                target(selectedIndex,:,objectIndex) = pooledTarget;
                distractor(selectedIndex,:,objectIndex) = pooledDistractor;
            end
            nQuartets(selectedIndex,objectIndex) = nUsed;
        end
        if opt.SplitRFObject
            counts = nQuartets(selectedIndex,:);
            reconstructedTarget = reshape(target(selectedIndex,:,1), 1, []) * ...
                counts(1) / nPooled + reshape(target(selectedIndex,:,2), 1, []) * ...
                counts(2) / nPooled;
            reconstructedDistractor = reshape(distractor(selectedIndex,:,1), 1, []) * ...
                counts(1) / nPooled + reshape(distractor(selectedIndex,:,2), 1, []) * ...
                counts(2) / nPooled;
            assert(sum(counts) == nPooled && ...
                max(abs(reconstructedTarget - pooledTarget)) < 1e-9 && ...
                max(abs(reconstructedDistractor - pooledDistractor)) < 1e-9, ...
                'RF-object traces do not reconstruct site %d pooled trace.', ...
                site);
        end
        if opt.Verbose && (selectedIndex == 1 || mod(selectedIndex,10) == 0 || ...
                selectedIndex == nSites)
            fprintf('Comp4 attention time course %s: site %d/%d\n', ...
                areaNames(areaIndex), selectedIndex, nSites);
        end
    end

    for objectIndex = 1:nObjects
        result = summarizeArea(areaNames(areaIndex), significantSites, ...
            target(:,:,objectIndex), distractor(:,:,objectIndex), ...
            nQuartets(:,objectIndex), timeMs, opt.SmoothWindowMs);
        result.rfObject = rfObjects(objectIndex);
        if isempty(areaResults)
            areaResults = result;
        else
            areaResults(end+1,1) = result; %#ok<AGROW>
        end
    end
end

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
figurePosition = [70 120 1700 620];
figureName = 'Comp4 significant-site attention time courses';
if opt.SplitRFObject
    figurePosition = [70 50 1800 1050];
    figureName = [figureName ' by RF object'];
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', figureName, 'NumberTitle', 'off', ...
    'Position', figurePosition);
layout = tiledlayout(h, nObjects, 3, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
targetColor = [0.10 0.43 0.75];
distractorColor = [0.84 0.20 0.16];
limits = sharedYLimits(areaResults);
for objectIndex = 1:nObjects
    for areaIndex = 1:numel(areaNames)
        resultIndex = (areaIndex - 1) * nObjects + objectIndex;
        result = areaResults(resultIndex);
        ax = nexttile(layout, (objectIndex - 1) * 3 + areaIndex);
        hold(ax, 'on');
        drawBand(ax, timeMs, result.targetMean, result.targetSEM, targetColor);
        drawBand(ax, timeMs, result.distractorMean, ...
            result.distractorSEM, distractorColor);
        targetLine = plot(ax, timeMs, result.targetMean, ...
            'Color', targetColor, 'LineWidth', 2.0);
        distractorLine = plot(ax, timeMs, result.distractorMean, ...
            'Color', distractorColor, 'LineWidth', 2.0);
        xline(ax, 0, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1);
        yline(ax, 0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.9);
        xlim(ax, [min(timeMs) max(timeMs)]);
        ylim(ax, limits);
        grid(ax, 'on');
        box(ax, 'off');
        xlabel(ax, 'Time from stimulus onset (ms)');
        ylabel(ax, 'Response relative to spontaneous activity (SD)');
        panelTitle = sprintf(['%s: N=%d significant sites; median %d quartets\n' ...
            'early T-D %.3f; late T-D %.3f SD'], areaNames(areaIndex), ...
            numel(result.sites), round(median(result.nQuartets)), ...
            result.earlyDifference, result.lateDifference);
        if opt.SplitRFObject
            panelTitle = sprintf('RF on %s | %s', result.rfObject, panelTitle);
        end
        title(ax, panelTitle, 'FontWeight', 'bold');
        if ~opt.SplitRFObject || areaIndex == 1
            legend(ax, [targetLine distractorLine], ...
                {'RF object attended (T)', 'RF object unattended (D)'}, ...
                'Location', 'best');
        end
    end
end
layoutTitle = 'Comp4 T and D time courses at monkey-only or crocodile-only RFs';
if opt.SplitRFObject
    layoutTitle = 'Comp4 T and D time courses by RF object';
end
title(layout, {layoutTitle, ...
    sprintf(['Sites selected by the 300-500 ms paired effect ' ...
    '(p<%.2f uncorrected); %g ms smoothing; SEM across sites'], ...
    opt.Alpha, opt.SmoothWindowMs)}, 'FontWeight', 'bold');
xlabel(layout, ['T and D average one purple and one yellow stimulus per ' ...
    'quartet. Late separation is expected from the selection criterion.']);

summaryArea = string({areaResults.area}).';
summary = table(summaryArea, ...
    arrayfun(@(x) numel(x.sites), areaResults), ...
    arrayfun(@(x) median(x.nQuartets), areaResults), ...
    [areaResults.earlyDifference].', [areaResults.lateDifference].', ...
    'VariableNames', {'area', 'nSites', 'medianQuartets', ...
    'earlyTargetMinusDistractor', 'lateTargetMinusDistractor'});
if opt.SplitRFObject
    summary.rfObject = string({areaResults.rfObject}).';
end

OUT = struct();
OUT.description = ['Comp4 T and D time courses for sites significant in ' ...
    'the 300-500 ms paired-quartet attention analysis. Stimuli are averaged ' ...
    'equally within T and D, quartets equally within site, and sites equally ' ...
    'within area. Traces are normalized by each site''s spontaneous mean ' ...
    'and SD; shading is SEM across sites.'];
if opt.SplitRFObject
    OUT.description = [OUT.description ' The same pooled-effect significant ' ...
        'sites contribute to separate RF-on-monkey and RF-on-crocodile ' ...
        'panels; only the eligible quartets are split by RF object.'];
end
OUT.area = areaResults;
OUT.summary = summary;
OUT.timeMs = timeMs;
OUT.alpha = opt.Alpha;
OUT.smoothWindowMs = opt.SmoothWindowMs;
OUT.splitRFObject = opt.SplitRFObject;
OUT.sourceAttentionFile = attentionFile;
OUT.sourceRFFile = rfFile;
OUT.sourceTrialFile = trialFile;
OUT.figure = h;

fprintf('Comp4 significant-site attention time-course summary\n');
disp(summary);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_attention_timecourses_significant_V1_V4_IT';
    if opt.SplitRFObject
        stem = [stem '_by_rf_object'];
    end
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultFile = fullfile(metadataDir, [stem '.mat']);
    print(h, pngFile, '-dpng', '-r220');
    if opt.SplitRFObject
        set(h, 'PaperUnits', 'inches', 'PaperSize', [18 10.5], ...
            'PaperPosition', [0 0 18 10.5]);
        print(h, pdfFile, '-dpdf', '-painters');
    else
        print(h, pdfFile, '-dpdf', '-bestfit');
    end
    savefig(h, figFile);
    resultToSave = rmfield(OUT, 'figure');
    save(resultFile, 'resultToSave', '-v7.3');
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.resultFile = resultFile;
    fprintf('Saved %s\n', pngFile);
    fprintf('Saved %s\n', pdfFile);
end
end


function selection = loadSelectionNormalization(selectionFile, site)
persistent cachedFile cachedTable
if isempty(cachedFile) || ~strcmp(cachedFile, selectionFile)
    S = load(selectionFile, 'resultToSave');
    cachedTable = S.resultToSave.siteTable;
    cachedFile = selectionFile;
end
selection = cachedTable(site,:);
assert(selection.site == site && isfinite(selection.muSpont) && ...
    isfinite(selection.sdSpont) && selection.sdSpont > 0, ...
    'Invalid spontaneous normalization for site %d.', site);
end


function [target, distractor, nUsed] = siteTimecourses( ...
        siteData, sourceRow, source, trialsByStimulus, Tall, rfFilter)
eligibleQuartets = source.eligibleQuartets(:);
rfObject = source.rfObjectByQuartet(sourceRow,:);
useQuartet = rfObject ~= "";
if rfFilter ~= ""
    useQuartet = rfObject == rfFilter;
end
quartetIndices = find(useQuartet);
nUsed = numel(quartetIndices);
assert(nUsed > 0, 'No eligible RF-on-%s quartets.', rfFilter);
nTimes = size(siteData, 2);
targetByQuartet = nan(nUsed, nTimes);
distractorByQuartet = nan(nUsed, nTimes);

for useIndex = 1:nUsed
    quartetIndex = quartetIndices(useIndex);
    quartet = eligibleQuartets(quartetIndex);
    stimuli = 4 * (quartet - 1) + (1:4);
    objectName = rfObject(quartetIndex);
    attendedObject = string({Tall(stimuli).attendedObject});
    assert(nnz(attendedObject == "monkey") == 2 && ...
        nnz(attendedObject == "crocodile") == 2, ...
        'Quartet %d is not balanced across attended objects.', quartet);
    targetStimuli = stimuli(attendedObject == objectName);
    distractorStimuli = stimuli(attendedObject ~= objectName);
    assert(numel(targetStimuli) == 2 && numel(distractorStimuli) == 2, ...
        'Quartet %d has invalid T/D stimulus counts.', quartet);

    targetStimulusMean = nan(2, nTimes);
    distractorStimulusMean = nan(2, nTimes);
    for condition = 1:2
        targetTrials = trialsByStimulus{targetStimuli(condition)};
        distractorTrials = trialsByStimulus{distractorStimuli(condition)};
        assert(numel(targetTrials) >= 2 && numel(distractorTrials) >= 2, ...
            'Quartet %d violates the minimum trial criterion.', quartet);
        targetStimulusMean(condition,:) = mean( ...
            siteData(targetTrials,:), 1, 'omitnan');
        distractorStimulusMean(condition,:) = mean( ...
            siteData(distractorTrials,:), 1, 'omitnan');
    end
    targetByQuartet(useIndex,:) = mean(targetStimulusMean, 1);
    distractorByQuartet(useIndex,:) = mean(distractorStimulusMean, 1);
end
target = mean(targetByQuartet, 1, 'omitnan');
distractor = mean(distractorByQuartet, 1, 'omitnan');
end


function validateLateMean(timeMs, target, distractor, expectedTarget, ...
        expectedDistractor, site)
late = timeMs >= 300 & timeMs <= 500;
observedTarget = mean(target(late), 'omitnan');
observedDistractor = mean(distractor(late), 'omitnan');
assert(abs(observedTarget - expectedTarget) < 1e-6 && ...
    abs(observedDistractor - expectedDistractor) < 1e-6, ...
    'Time-course late mean does not reproduce site %d attention result.', ...
    site);
end


function result = summarizeArea(areaName, sites, target, distractor, ...
        nQuartets, timeMs, smoothWindowMs)
sampleInterval = median(diff(timeMs));
smoothSamples = max(1, round(smoothWindowMs / sampleInterval));
if mod(smoothSamples, 2) == 0
    smoothSamples = smoothSamples + 1;
end
targetSmooth = movmean(target, smoothSamples, 2, 'omitnan');
distractorSmooth = movmean(distractor, smoothSamples, 2, 'omitnan');
nSites = numel(sites);

result = struct();
result.area = areaName;
result.sites = sites;
result.nQuartets = nQuartets;
result.targetBySite = target;
result.distractorBySite = distractor;
result.targetSmoothBySite = targetSmooth;
result.distractorSmoothBySite = distractorSmooth;
result.targetMean = mean(targetSmooth, 1, 'omitnan');
result.distractorMean = mean(distractorSmooth, 1, 'omitnan');
result.targetSEM = std(targetSmooth, 0, 1, 'omitnan') / sqrt(nSites);
result.distractorSEM = std(distractorSmooth, 0, 1, 'omitnan') / sqrt(nSites);
result.smoothSamples = smoothSamples;
early = timeMs >= 40 & timeMs <= 240;
late = timeMs >= 300 & timeMs <= 500;
result.earlyDifference = mean( ...
    result.targetMean(early) - result.distractorMean(early), 'omitnan');
result.lateDifference = mean( ...
    result.targetMean(late) - result.distractorMean(late), 'omitnan');
end


function limits = sharedYLimits(areaResults)
values = [];
for areaIndex = 1:numel(areaResults)
    R = areaResults(areaIndex);
    values = [values, R.targetMean + R.targetSEM, ...
        R.targetMean - R.targetSEM, ...
        R.distractorMean + R.distractorSEM, ...
        R.distractorMean - R.distractorSEM]; %#ok<AGROW>
end
values = values(isfinite(values));
span = max(values) - min(values);
padding = max(0.06 * span, 0.05);
limits = [min(values) - padding, max(values) + padding];
end


function drawBand(ax, x, center, sem, color)
lower = center - sem;
upper = center + sem;
fill(ax, [x fliplr(x)], [lower fliplr(upper)], color, ...
    'FaceAlpha', 0.16, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
end
