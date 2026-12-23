function OUT = Plot_Comp4_V1_Crocodile_Cue_Distance_Timecourses(varargin)
%PLOT_COMP4_V1_CROCODILE_CUE_DISTANCE_TIMECOURSES Bin crocodile RFs by monkey-cue distance.

p = inputParser;
p.addParameter('RingEdgesDeg', [0 3 6 9 inf], @(x) isnumeric(x) && ...
    isrow(x) && numel(x) >= 3 && x(1) >= 0 && ...
    isinf(x(end)) && all(diff(x) > 0));
p.addParameter('Alpha', 0.05, @(x) isnumeric(x) && isscalar(x) && ...
    x > 0 && x < 1);
p.addParameter('SmoothWindowMs', 15, @(x) isnumeric(x) && ...
    isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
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
attentionFile = fullfile(metadataDir, ...
    'comp4_attention_index_histograms_V1_V4_IT_300_500ms.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
referenceFile = fullfile(metadataDir, ...
    'comp4_attention_timecourses_significant_V1_V4_IT_by_rf_object.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'temp_figs.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
assert(isfile(attentionFile) && isfile(selectionFile) && ...
    isfile(rfFile) && isfile(geometryFile) && isfile(trialFile) && ...
    isfile(referenceFile), 'Missing a required Comp4 source file.');

A = load(attentionFile, 'resultToSave');
S = load(selectionFile, 'resultToSave');
R = load(rfFile, 'OUT');
G = load(geometryFile, 'temp_figures');
C = load(referenceFile, 'resultToSave');
source = A.resultToSave.area(1);
assert(source.area == "V1", 'Expected V1 attention results first.');
selection = S.resultToSave.siteTable;
Tall = R.OUT.Tall_Comp4;
pixelsPerDegree = double(R.OUT.pixelsPerDegree);
monkeyCues = double(G.temp_figures.class2_complexity4.cues);
assert(all(size(monkeyCues) == [2 2]) && ...
    isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'Invalid monkey cues or display calibration.');

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
early = timeMs >= 60 & timeMs < 120;
late = timeMs >= 300 & timeMs <= 500;
assert(any(early) && any(late), 'Early or late window is empty.');
[nAllSites, nTrials, nTimes] = size(m, 'ALLMUA');
assert(nAllSites == 1024 && height(selection) == nAllSites && ...
    isequal(double(selection.site(:)), (1:nAllSites).') && ...
    size(ALLMAT,1) == nTrials && numel(timeMs) == nTimes, ...
    'Raw data and normalization table disagree.');
stimulus = double(ALLMAT(:,1));
correct = ALLMAT(:,9) == 1;
assert(all(stimulus == floor(stimulus) & stimulus >= 1 & ...
    stimulus <= numel(Tall)), 'Invalid stimulus indices.');
trialsByStimulus = cell(numel(Tall),1);
for stim = 1:numel(Tall)
    trialsByStimulus{stim} = find(correct & stimulus == stim);
end

selected = source.siteTable.validSite & ...
    source.siteTable.pValue < opt.Alpha;
sourceRows = find(selected);
sites = double(source.siteTable.site(selected));
quartets = double(source.eligibleQuartets(:));
nSites = numel(sites);
nRings = numel(opt.RingEdgesDeg) - 1;
assert(nSites > 0 && all(sites >= 1 & sites <= nAllSites), ...
    'No valid attention-significant V1 sites.');
targetBySite = nan(nSites, nTimes, nRings);
distractorBySite = nan(nSites, nTimes, nRings);
quartetCounts = zeros(nSites, nRings);
cueCounts = zeros(nRings,2);
quartetCountsByCue = zeros(nSites,nRings,2);
earlyDMinusTSumByCue = zeros(nSites,nRings,2);
lateTMinusDSumByCue = zeros(nSites,nRings,2);
nExpected = nnz(source.rfObjectByQuartet(sourceRows,:) == "crocodile");
sampleSite = nan(nExpected,1);
sampleQuartet = nan(nExpected,1);
sampleCue = nan(nExpected,1);
sampleDistance = nan(nExpected,1);
sampleRing = nan(nExpected,1);
next = 0;
nExcluded = 0;

for siteIndex = 1:nSites
    site = sites(siteIndex);
    sourceRow = sourceRows(siteIndex);
    siteData = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(siteData), [nTrials nTimes]), ...
        'Unexpected trial slice for site %d.', site);
    muSpont = double(selection.muSpont(site));
    sdSpont = double(selection.sdSpont(site));
    assert(isfinite(muSpont) && isfinite(sdSpont) && sdSpont > 0, ...
        'Invalid spontaneous normalization for site %d.', site);
    sumTarget = zeros(nRings,nTimes);
    sumDistractor = zeros(nRings,nTimes);
    used = find(source.rfObjectByQuartet(sourceRow,:) == "crocodile");
    for useIndex = 1:numel(used)
        quartet = quartets(used(useIndex));
        stimuli = 4 * (quartet - 1) + (1:4);
        geometry = Tall(stimuli(1));
        rfTable = geometry.T;
        cueIndex = double(geometry.monkeyCueIndex);
        assert(ismember(cueIndex, [1 2]) && ...
            logical(rfTable.onCrocodile(site)) && ...
            ~logical(rfTable.onMonkey(site)) && ...
            logical(rfTable.inBounds(site)), ...
            'Invalid crocodile-only RF for site %d, quartet %d.', ...
            site, quartet);
        cueDisplay = apply_comp4_similarity( ...
            monkeyCues(cueIndex,:), geometry.monkeyTransform);
        rfDisplay = [double(rfTable.xDisplay(site)), ...
            double(rfTable.yDisplay(site))];
        distanceDeg = norm(rfDisplay - cueDisplay) / pixelsPerDegree;
        if distanceDeg < opt.RingEdgesDeg(1)
            nExcluded = nExcluded + 1;
            continue;
        end
        ring = find(distanceDeg >= opt.RingEdgesDeg(1:end-1) & ...
            distanceDeg < opt.RingEdgesDeg(2:end), 1);
        assert(isscalar(ring) && isfinite(distanceDeg), ...
            'No distance ring for site %d, quartet %d.', site, quartet);

        attended = string({Tall(stimuli).attendedObject});
        target = attended == "crocodile";
        monkeyColor = string({Tall(stimuli).monkeyColor});
        assert(nnz(target) == 2 && ...
            nnz(target & monkeyColor == "purple") == 1 && ...
            nnz(~target & monkeyColor == "purple") == 1 && ...
            nnz(target & monkeyColor == "yellow") == 1 && ...
            nnz(~target & monkeyColor == "yellow") == 1, ...
            'Quartet %d lacks color-balanced T and D conditions.', quartet);
        stimulusMean = nan(4,nTimes);
        for condition = 1:4
            trials = trialsByStimulus{stimuli(condition)};
            assert(numel(trials) >= 2, ...
                'Quartet %d violates the minimum trial criterion.', quartet);
            stimulusMean(condition,:) = mean(siteData(trials,:), 1, ...
                'omitnan');
        end
        assert(all(isfinite(stimulusMean(:))), ...
            'Nonfinite time course at site %d, quartet %d.', site, quartet);
        sumTarget(ring,:) = sumTarget(ring,:) + ...
            mean(stimulusMean(target,:),1);
        sumDistractor(ring,:) = sumDistractor(ring,:) + ...
            mean(stimulusMean(~target,:),1);
        quartetCounts(siteIndex,ring) = quartetCounts(siteIndex,ring) + 1;
        cueCounts(ring,cueIndex) = cueCounts(ring,cueIndex) + 1;
        quartetCountsByCue(siteIndex,ring,cueIndex) = ...
            quartetCountsByCue(siteIndex,ring,cueIndex) + 1;
        earlyDMinusTSumByCue(siteIndex,ring,cueIndex) = ...
            earlyDMinusTSumByCue(siteIndex,ring,cueIndex) + ...
            mean(mean(stimulusMean(~target,early),1) - ...
            mean(stimulusMean(target,early),1))/sdSpont;
        lateTMinusDSumByCue(siteIndex,ring,cueIndex) = ...
            lateTMinusDSumByCue(siteIndex,ring,cueIndex) + ...
            mean(mean(stimulusMean(target,late),1) - ...
            mean(stimulusMean(~target,late),1))/sdSpont;
        next = next + 1;
        sampleSite(next) = site;
        sampleQuartet(next) = quartet;
        sampleCue(next) = cueIndex;
        sampleDistance(next) = distanceDeg;
        sampleRing(next) = ring;
    end
    for ring = 1:nRings
        if quartetCounts(siteIndex,ring) > 0
            targetBySite(siteIndex,:,ring) = ...
                (sumTarget(ring,:)/quartetCounts(siteIndex,ring) - ...
                muSpont)/sdSpont;
            distractorBySite(siteIndex,:,ring) = ...
                (sumDistractor(ring,:)/quartetCounts(siteIndex,ring) - ...
                muSpont)/sdSpont;
        end
    end
    if opt.Verbose && (siteIndex == 1 || mod(siteIndex,10) == 0 || ...
            siteIndex == nSites)
        fprintf('V1 crocodile cue-distance time courses: site %d/%d\n', ...
            siteIndex, nSites);
    end
end
assert(next + nExcluded == nExpected && ...
    sum(quartetCounts(:)) == next && ...
    all(isfinite(sampleDistance(1:next))), ...
    'Crocodile quartet count mismatch.');
sampleSite = sampleSite(1:next);
sampleQuartet = sampleQuartet(1:next);
sampleCue = sampleCue(1:next);
sampleDistance = sampleDistance(1:next);
sampleRing = sampleRing(1:next);
samples = table(sampleSite, sampleQuartet, sampleCue, ...
    sampleDistance, sampleRing, 'VariableNames', ...
    {'site', 'quartet', 'monkeyCueIndex', 'distanceDeg', 'ring'});

reference = C.resultToSave;
referenceRows = find(string({reference.area.area}) == "V1" & ...
    string({reference.area.rfObject}) == "crocodile");
assert(numel(referenceRows) == 1 && ...
    isequal(double(reference.area(referenceRows).sites(:)), sites(:)) && ...
    isequal(double(reference.timeMs(:)), timeMs(:)), ...
    'Saved crocodile time courses have a different selection or timebase.');
referenceArea = reference.area(referenceRows);
reconstructionError = zeros(nSites,1);
for siteIndex = 1:nSites
    counts = quartetCounts(siteIndex,:);
    assert(sum(counts) <= referenceArea.nQuartets(siteIndex), ...
        'Reference quartet count mismatch for site %d.', sites(siteIndex));
    if opt.RingEdgesDeg(1) > 0
        continue;
    end
    assert(sum(counts) == referenceArea.nQuartets(siteIndex), ...
        'Unfiltered quartet count mismatch for site %d.', ...
        sites(siteIndex));
    pooledTarget = zeros(1,nTimes);
    pooledDistractor = zeros(1,nTimes);
    for ring = find(counts > 0)
        pooledTarget = pooledTarget + ...
            targetBySite(siteIndex,:,ring) * counts(ring)/sum(counts);
        pooledDistractor = pooledDistractor + ...
            distractorBySite(siteIndex,:,ring) * counts(ring)/sum(counts);
    end
    reconstructionError(siteIndex) = max([max(abs(pooledTarget - ...
        referenceArea.targetBySite(siteIndex,:))), ...
        max(abs(pooledDistractor - ...
        referenceArea.distractorBySite(siteIndex,:)))]);
end
if opt.RingEdgesDeg(1) == 0
    assert(max(reconstructionError) < 1e-8, ...
        'Distance-ring traces do not reconstruct saved crocodile traces.');
else
    reconstructionError(:) = NaN;
end

sampleIntervalMs = median(diff(timeMs));
smoothSamples = max(1, round(opt.SmoothWindowMs/sampleIntervalMs));
if mod(smoothSamples,2) == 0
    smoothSamples = smoothSamples + 1;
end
results = struct([]);
summaryRows = cell(nRings,1);
for ring = 1:nRings
    included = quartetCounts(:,ring) > 0;
    ringSites = sites(included);
    assert(numel(ringSites) >= 2, ...
        'Ring %d has fewer than two sites.', ring);
    targetSmooth = movmean(targetBySite(included,:,ring), ...
        smoothSamples,2,'omitnan');
    distractorSmooth = movmean(distractorBySite(included,:,ring), ...
        smoothSamples,2,'omitnan');
    differenceSmooth = distractorSmooth - targetSmooth;
    n = numel(ringSites);
    ringResult = struct();
    ringResult.sites = ringSites;
    ringResult.nQuartetsBySite = quartetCounts(included,ring);
    ringResult.targetBySite = targetBySite(included,:,ring);
    ringResult.distractorBySite = distractorBySite(included,:,ring);
    ringResult.targetMean = mean(targetSmooth,1);
    ringResult.distractorMean = mean(distractorSmooth,1);
    ringResult.differenceMean = mean(differenceSmooth,1);
    ringResult.targetSEM = std(targetSmooth,0,1)/sqrt(n);
    ringResult.distractorSEM = std(distractorSmooth,0,1)/sqrt(n);
    ringResult.differenceSEM = std(differenceSmooth,0,1)/sqrt(n);
    ringResult.earlyDMinusTBySite = mean( ...
        distractorBySite(included,early,ring) - ...
        targetBySite(included,early,ring),2);
    ringResult.lateTMinusDBySite = mean( ...
        targetBySite(included,late,ring) - ...
        distractorBySite(included,late,ring),2);
    if isempty(results)
        results = ringResult;
    else
        results(end+1,1) = ringResult; %#ok<AGROW>
    end
    summaryRows{ring} = table(ring, opt.RingEdgesDeg(ring), ...
        opt.RingEdgesDeg(ring+1), n, sum(quartetCounts(:,ring)), ...
        cueCounts(ring,1), cueCounts(ring,2), ...
        mean(ringResult.earlyDMinusTBySite), ...
        std(ringResult.earlyDMinusTBySite)/sqrt(n), ...
        mean(ringResult.lateTMinusDBySite), ...
        std(ringResult.lateTMinusDBySite)/sqrt(n), ...
        'VariableNames', {'ring', 'lowerDeg', 'upperDeg', 'nSites', ...
        'nSiteQuartets', 'nCue1Quartets', 'nCue2Quartets', ...
        'earlyDMinusT', 'earlySEM', 'lateTMinusD', 'lateSEM'});
end
summary = vertcat(summaryRows{:});
cueRows = cell(nRings*2,1);
for ring = 1:nRings
    for cueIndex = 1:2
        counts = quartetCountsByCue(:,ring,cueIndex);
        included = counts > 0;
        earlyBySite = earlyDMinusTSumByCue(included,ring,cueIndex) ./ ...
            counts(included);
        lateBySite = lateTMinusDSumByCue(included,ring,cueIndex) ./ ...
            counts(included);
        cueRows{(ring-1)*2+cueIndex} = table(ring,cueIndex, ...
            nnz(included),sum(counts),mean(earlyBySite), ...
            mean(lateBySite),'VariableNames', ...
            {'ring','monkeyCueIndex','nSites','nSiteQuartets', ...
            'earlyDMinusT','lateTMinusD'});
    end
end
cueSummary = vertcat(cueRows{:});

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color','w','Visible',visibleState, ...
    'Name','V1 crocodile RFs by distance to monkey cue', ...
    'NumberTitle','off','Position',[50 60 1960 1020]);
layout = tiledlayout(h,2,nRings,'Padding','loose', ...
    'TileSpacing','loose');
targetColor = [0.10 0.43 0.75];
distractorColor = [0.84 0.20 0.16];
differenceColor = [0.40 0.25 0.51];
topValues = [];
bottomValues = [];
for ring = 1:nRings
    result = results(ring);
    topValues = [topValues, result.targetMean + result.targetSEM, ...
        result.targetMean - result.targetSEM, ...
        result.distractorMean + result.distractorSEM, ...
        result.distractorMean - result.distractorSEM]; %#ok<AGROW>
    bottomValues = [bottomValues, ...
        result.differenceMean + result.differenceSEM, ...
        result.differenceMean - result.differenceSEM]; %#ok<AGROW>
end
topLimits = paddedLimits(topValues,0.05);
bottomMax = max(abs(bottomValues));
bottomLimits = [-bottomMax-0.02 bottomMax+0.02];
for ring = 1:nRings
    result = results(ring);
    ax = nexttile(layout,ring);
    hold(ax,'on');
    drawBand(ax,timeMs,result.targetMean,result.targetSEM,targetColor);
    drawBand(ax,timeMs,result.distractorMean, ...
        result.distractorSEM,distractorColor);
    targetLine = plot(ax,timeMs,result.targetMean, ...
        'Color',targetColor,'LineWidth',1.9);
    distractorLine = plot(ax,timeMs,result.distractorMean, ...
        'Color',distractorColor,'LineWidth',1.9);
    xline(ax,0,'--','Color',[0.4 0.4 0.4]);
    yline(ax,0,':','Color',[0.6 0.6 0.6]);
    xlim(ax,[min(timeMs) max(timeMs)]);
    ylim(ax,topLimits);
    grid(ax,'on');
    box(ax,'off');
    ylabel(ax,'Response (spontaneous SD)');
    title(ax,sprintf('%s from monkey cue | %d sites, %d quartets\ncue 1: %d; cue 2: %d', ...
        ringLabel(opt.RingEdgesDeg(ring),opt.RingEdgesDeg(ring+1)), ...
        summary.nSites(ring),summary.nSiteQuartets(ring), ...
        summary.nCue1Quartets(ring),summary.nCue2Quartets(ring)), ...
        'FontWeight','bold');
    if ring == 1
        legend(ax,[targetLine distractorLine], ...
            {'Crocodile attended (T)','Crocodile unattended (D)'}, ...
            'Location','northeast');
    end

    ax = nexttile(layout,nRings+ring);
    hold(ax,'on');
    drawBand(ax,timeMs,result.differenceMean, ...
        result.differenceSEM,differenceColor);
    plot(ax,timeMs,result.differenceMean, ...
        'Color',differenceColor,'LineWidth',1.9);
    xline(ax,0,'--','Color',[0.4 0.4 0.4]);
    yline(ax,0,':','Color',[0.35 0.35 0.35]);
    xlim(ax,[min(timeMs) max(timeMs)]);
    ylim(ax,bottomLimits);
    grid(ax,'on');
    box(ax,'off');
    xlabel(ax,'Time from stimulus onset (ms)');
    ylabel(ax,'D - T (spontaneous SD)');
    title(ax,sprintf('Early D - T: %+.3f; late T - D: %+.3f SD', ...
        summary.earlyDMinusT(ring),summary.lateTMinusD(ring)), ...
        'FontWeight','normal');
end
title(layout,{'V1 crocodile-only RFs by distance to the monkey cue', ...
    sprintf(['RF centers >= %g deg from cue; attention-significant ' ...
    'sites (300-500 ms, p < %.2f); cues pooled; %g ms smoothing; SEM'], ...
    opt.RingEdgesDeg(1),opt.Alpha,opt.SmoothWindowMs)}, ...
    'FontWeight','bold');
xlabel(layout,['Each quartet contributes equally within a site and ring; ' ...
    'sites contribute equally within a ring. Positive D - T means ' ...
    'stronger response when the crocodile is unattended.']);

OUT = struct();
OUT.description = ['V1 crocodile-only RF attention time courses, binned ' ...
    'by Euclidean display distance from the transformed monkey cue. ' ...
    'Cue 1 and cue 2 are pooled. Selection is based on the pooled ' ...
    '300-500 ms attention test. T and D each average one purple and ' ...
    'one yellow stimulus per quartet. Quartets are equally weighted ' ...
    'within site and ring; sites are equally weighted within ring. ' ...
    'Traces are normalized by each site spontaneous mean and SD.'];
OUT.ringEdgesDeg = opt.RingEdgesDeg;
OUT.summary = summary;
OUT.cueSummary = cueSummary;
OUT.samples = samples;
OUT.results = results;
OUT.timeMs = timeMs;
OUT.selectedSites = sites;
OUT.quartetCounts = quartetCounts;
OUT.quartetCountsByCue = quartetCountsByCue;
OUT.nExcludedSiteQuartets = nExcluded;
OUT.maxReconstructionError = max(reconstructionError);
OUT.alpha = opt.Alpha;
OUT.smoothWindowMs = opt.SmoothWindowMs;
OUT.sourceAttentionFile = attentionFile;
OUT.sourceReferenceFile = referenceFile;
OUT.sourceRFFile = rfFile;
OUT.sourceTrialFile = trialFile;
OUT.figure = h;
fprintf('V1 crocodile cue-distance time-course summary\n');
fprintf('Excluded %d/%d site-quartets closer than %g deg to cue\n', ...
    nExcluded,nExpected,opt.RingEdgesDeg(1));
disp(summary);
fprintf('Effects by monkey cue (same site-level weighting)\n');
disp(cueSummary);
if opt.RingEdgesDeg(1) == 0
    fprintf('Maximum reconstruction error: %.3g SD\n', ...
        OUT.maxReconstructionError);
else
    fprintf(['Reference reconstruction is not applicable after ' ...
        'excluding the inner site-quartets.\n']);
end

if opt.SaveOutputs
    if exist(figuresDir,'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_V1_crocodile_RF_by_monkey_cue_distance_timecourses';
    if opt.RingEdgesDeg(1) > 0
        suffix = strrep(num2str(opt.RingEdgesDeg(1)),'.','p');
        stem = [stem '_min_' suffix 'deg'];
    end
    pngFile = fullfile(figuresDir,[stem '.png']);
    pdfFile = fullfile(figuresDir,[stem '.pdf']);
    figFile = fullfile(figuresDir,[stem '.fig']);
    resultFile = fullfile(metadataDir,[stem '.mat']);
    print(h,pngFile,'-dpng','-r200');
    paperWidth = 4.9*nRings;
    set(h,'PaperUnits','inches','PaperSize',[paperWidth 10.2], ...
        'PaperPosition',[0 0 paperWidth 10.2]);
    print(h,pdfFile,'-dpdf','-painters');
    savefig(h,figFile);
    resultToSave = rmfield(OUT,'figure');
    save(resultFile,'resultToSave','-v7.3');
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.resultFile = resultFile;
    fprintf('Saved %s\n',pngFile);
    fprintf('Saved %s\n',pdfFile);
end
end


function limits = paddedLimits(values,minPad)
values = values(isfinite(values));
span = max(values)-min(values);
pad = max(0.06*span,minPad);
limits = [min(values)-pad max(values)+pad];
end


function label = ringLabel(lower,upper)
if isinf(upper)
    label = sprintf('>= %g deg',lower);
else
    label = sprintf('%g-%g deg',lower,upper);
end
end


function drawBand(ax,x,center,sem,color)
fill(ax,[x fliplr(x)], ...
    [center-sem fliplr(center+sem)],color, ...
    'FaceAlpha',0.16,'EdgeColor','none', ...
    'HandleVisibility','off');
end
