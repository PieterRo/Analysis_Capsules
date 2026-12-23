function OUT = Plot_CompNat_Attention_Timecourses(varargin)
% Plot T and D time courses separately for monkey-only/crocodile-only RFs.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();

p = inputParser;
addParameter(p, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
addParameter(p, 'Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
addParameter(p, 'SmoothWindowMs', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
parse(p, varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot, 'metadata');
figuresDir = fullfile(outputRoot, 'figures');
attentionFile = fullfile(metadataDir, ...
    'comp_nat_attention_index_histograms_V1_V4_IT_300_500ms.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp_nat', ...
    'ObjAtt_Shapes_comp_nat_MUA_trials.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
assert(isfile(attentionFile) && isfile(trialFile) && ...
    isfile(sessionFile), 'A required CompNat input file is missing.');

A = load(attentionFile, 'OUT');
attention = A.OUT;
S = load(sessionFile, 'ALLMAT');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites == 1024 && size(trialInfo,1) == nTrials && ...
    nTimes == numel(timeMs) && ...
    isequal(timeMs, -200:499), ...
    'Unexpected CompNat raw-data dimensions or time base.');
assert(all(trialInfo(:,1)>=1 & trialInfo(:,1)<=160) && ...
    all(max(abs(trialInfo(:,1:8) - ...
    S.ALLMAT(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Neural-trial conditions disagree with the recorded session.');
correct = trialInfo(:,9)==1;
trialsByStimulus = cell(160,1);
for stimulus = 1:160
    trialsByStimulus{stimulus} = find(correct & ...
        trialInfo(:,1)==stimulus);
end
assert(all(cellfun(@numel,trialsByStimulus)>=2), ...
    'A recorded stimulus has fewer than two correct trials.');

areas = ["V1";"V4";"IT"];
objects = ["monkey";"crocodile"];
areaResults = struct([]);
for a = 1:3
    source = attention.area(a);
    assert(source.area == areas(a), ...
        'Attention-result area order is invalid.');
    significant = source.siteTable.validSite & ...
        source.siteTable.pValue < opt.Alpha;
    sourceRows = find(significant);
    sites = double(source.siteTable.site(significant));
    nSites = numel(sites);
    assert(nSites > 0, 'No significant %s sites.', areas(a));
    target = nan(nSites,nTimes,2);
    distractor = nan(nSites,nTimes,2);
    nPairs = zeros(nSites,2);
    for i = 1:nSites
        site = sites(i);
        siteData = double(squeeze(m.ALLMUA(site,:,:)));
        assert(isequal(size(siteData),[nTrials nTimes]), ...
            'Unexpected raw-data slice for site %d.', site);
        stimulusMean = nan(160,nTimes);
        for stimulus = 1:160
            stimulusMean(stimulus,:) = mean( ...
                siteData(trialsByStimulus{stimulus},:),1,'omitnan');
        end
        [pooledT,pooledD,nPooled] = siteTimecourses( ...
            stimulusMean,sourceRows(i),source,S.ALLMAT,"");
        selection = loadSelectionNormalization( ...
            attention.sourceSelectionFile,site);
        muSpont = double(selection.muSpont);
        sdSpont = double(selection.sdSpont);
        pooledT = (pooledT-muSpont)/sdSpont;
        pooledD = (pooledD-muSpont)/sdSpont;
        late = timeMs>=300 & timeMs<=499;
        assert(abs(mean(pooledT(late)) - ...
            source.siteTable.muT(sourceRows(i)))<1e-6 && ...
            abs(mean(pooledD(late)) - ...
            source.siteTable.muD(sourceRows(i)))<1e-6, ...
            'Raw time course does not reproduce site %d late T/D means.', ...
            site);
        for obj = 1:2
            [traceT,traceD,nUsed] = siteTimecourses( ...
                stimulusMean,sourceRows(i),source,S.ALLMAT,objects(obj));
            assert(nUsed>0,'Site %d has no %s RF pairs.',site,objects(obj));
            target(i,:,obj) = (traceT-muSpont)/sdSpont;
            distractor(i,:,obj) = (traceD-muSpont)/sdSpont;
            nPairs(i,obj) = nUsed;
        end
        reconstructedT = (reshape(target(i,:,1),1,[])*nPairs(i,1) + ...
            reshape(target(i,:,2),1,[])*nPairs(i,2))/nPooled;
        reconstructedD = (reshape(distractor(i,:,1),1,[])*nPairs(i,1) + ...
            reshape(distractor(i,:,2),1,[])*nPairs(i,2))/nPooled;
        assert(sum(nPairs(i,:))==nPooled && ...
            max(abs(reconstructedT-pooledT))<1e-9 && ...
            max(abs(reconstructedD-pooledD))<1e-9, ...
            'Monkey/crocodile split does not reconstruct site %d.',site);
        if i==1 || mod(i,20)==0 || i==nSites
            fprintf('CompNat time course %s: site %d/%d\n', ...
                areas(a),i,nSites);
        end
    end
    for obj = 1:2
        result = summarizeArea(areas(a),objects(obj),sites, ...
            target(:,:,obj),distractor(:,:,obj),nPairs(:,obj), ...
            timeMs,opt.SmoothWindowMs);
        if isempty(areaResults)
            areaResults = result;
        else
            areaResults(end+1,1) = result; %#ok<AGROW>
        end
    end
end

h = figure('Color','w','Visible','off', ...
    'Name','CompNat significant-site attention time courses by RF object', ...
    'NumberTitle','off','Position',[70 50 1800 1050]);
layout = tiledlayout(h,2,3,'Padding','compact', ...
    'TileSpacing','compact');
targetColor = [0.10 0.43 0.75];
distractorColor = [0.84 0.20 0.16];
limits = sharedYLimits(areaResults);
for obj = 1:2
    for a = 1:3
        result = areaResults((a-1)*2+obj);
        ax = nexttile(layout,(obj-1)*3+a);
        hold(ax,'on');
        drawBand(ax,timeMs,result.targetMean,result.targetSEM,targetColor);
        drawBand(ax,timeMs,result.distractorMean, ...
            result.distractorSEM,distractorColor);
        targetLine = plot(ax,timeMs,result.targetMean, ...
            'Color',targetColor,'LineWidth',2);
        distractorLine = plot(ax,timeMs,result.distractorMean, ...
            'Color',distractorColor,'LineWidth',2);
        xline(ax,0,'--','Color',[0.35 0.35 0.35], ...
            'LineWidth',1.1);
        yline(ax,0,':','Color',[0.55 0.55 0.55], ...
            'LineWidth',0.9);
        xlim(ax,[min(timeMs) max(timeMs)]);
        ylim(ax,limits);
        grid(ax,'on');
        box(ax,'off');
        xlabel(ax,'Time from stimulus onset (ms)');
        ylabel(ax,'Response relative to spontaneous activity (SD)');
        title(ax,sprintf(['RF on %s | %s: N=%d significant sites; ' ...
            'median %d pairs\nearly T-D %.3f; late T-D %.3f SD'], ...
            result.rfObject,areas(a),numel(result.sites), ...
            round(median(result.nPairs)), ...
            result.earlyDifference,result.lateDifference), ...
            'FontWeight','bold');
        if a==1
            legend(ax,[targetLine distractorLine], ...
                {'RF object attended (T)', ...
                'RF object unattended (D)'},'Location','best');
        end
    end
end
title(layout,{'CompNat T and D time courses by RF object', ...
    sprintf(['Sites selected by the 300-500 ms paired effect ' ...
    '(p<%.2f uncorrected); %g ms smoothing; SEM across sites'], ...
    opt.Alpha,opt.SmoothWindowMs)},'FontWeight','bold');

summary = table(string({areaResults.area}).', ...
    string({areaResults.rfObject}).', ...
    arrayfun(@(x) numel(x.sites),areaResults), ...
    arrayfun(@(x) median(x.nPairs),areaResults), ...
    [areaResults.earlyDifference].', ...
    [areaResults.lateDifference].', ...
    'VariableNames',{'area','rfObject','nSites','medianPairs', ...
    'earlyTargetMinusDistractor','lateTargetMinusDistractor'});
OUT = struct();
OUT.description = ['CompNat T and D time courses for sites significant ' ...
    'in the 300-500 ms paired-pair attention analysis. Each pair ' ...
    'contributes one T and one D image; pairs are averaged equally ' ...
    'within site, and sites equally within area. The same significant ' ...
    'sites contribute to monkey-RF and crocodile-RF panels, using only ' ...
    'their eligible pairs for that object. Traces use pooled ' ...
    'spontaneous mean and SD; shading is SEM across sites.'];
OUT.area = areaResults;
OUT.summary = summary;
OUT.timeMs = timeMs;
OUT.options = opt;
OUT.sourceAttentionFile = attentionFile;
OUT.sourceTrialFile = trialFile;
OUT.sourceSessionFile = sessionFile;
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
stem = 'comp_nat_attention_timecourses_significant_V1_V4_IT_by_rf_object';
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.figFile = fullfile(figuresDir,[stem '.fig']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r220');
savefig(h,OUT.figFile);
save(OUT.resultFile,'OUT','-v7.3');
fprintf('CompNat attention time-course summary:\n');
disp(summary);
fprintf('Saved %s\n',OUT.pngFile);
close(h);
end


function selection = loadSelectionNormalization(selectionFile,site)
persistent cachedFile cachedTable
if isempty(cachedFile) || ~strcmp(cachedFile,selectionFile)
    S = load(selectionFile,'OUT');
    cachedTable = S.OUT.siteTable;
    cachedFile = selectionFile;
end
selection = cachedTable(site,:);
assert(selection.site==site && isfinite(selection.muSpont) && ...
    isfinite(selection.sdSpont) && selection.sdSpont>0, ...
    'Invalid spontaneous normalization for site %d.',site);
end


function [target,distractor,nUsed] = siteTimecourses( ...
        stimulusMean,sourceRow,source,conditions,rfFilter)
rfObject = source.rfObjectByPair(sourceRow,:);
usePair = rfObject~="";
if rfFilter~=""
    usePair = rfObject==rfFilter;
end
pairColumns = find(usePair);
nUsed = numel(pairColumns);
assert(nUsed>0,'No eligible RF-on-%s pairs.',rfFilter);
nTimes = size(stimulusMean,2);
targetByPair = nan(nUsed,nTimes);
distractorByPair = nan(nUsed,nTimes);
for k = 1:nUsed
    pair = source.eligiblePairs(pairColumns(k));
    odd = 2*pair-1;
    even = odd+1;
    primaryClass = conditions(odd,5);
    assert(conditions(odd,4)==1 && conditions(even,4)==2 && ...
        conditions(even,5)==primaryClass, ...
        'Pair %d does not switch foreground.',pair);
    objectName = rfObject(pairColumns(k));
    onPrimary = (primaryClass==1 && objectName=="crocodile") || ...
        (primaryClass==2 && objectName=="monkey");
    if onPrimary
        targetByPair(k,:) = stimulusMean(even,:);
        distractorByPair(k,:) = stimulusMean(odd,:);
    else
        targetByPair(k,:) = stimulusMean(odd,:);
        distractorByPair(k,:) = stimulusMean(even,:);
    end
end
target = mean(targetByPair,1,'omitnan');
distractor = mean(distractorByPair,1,'omitnan');
end


function result = summarizeArea(areaName,rfObject,sites,target,distractor, ...
        nPairs,timeMs,smoothWindowMs)
sampleInterval = median(diff(timeMs));
smoothSamples = max(1,round(smoothWindowMs/sampleInterval));
if mod(smoothSamples,2)==0
    smoothSamples = smoothSamples+1;
end
targetSmooth = movmean(target,smoothSamples,2,'omitnan');
distractorSmooth = movmean(distractor,smoothSamples,2,'omitnan');
nSites = numel(sites);
result = struct();
result.area = areaName;
result.rfObject = rfObject;
result.sites = sites;
result.nPairs = nPairs;
result.targetBySite = target;
result.distractorBySite = distractor;
result.targetSmoothBySite = targetSmooth;
result.distractorSmoothBySite = distractorSmooth;
result.targetMean = mean(targetSmooth,1,'omitnan');
result.distractorMean = mean(distractorSmooth,1,'omitnan');
result.targetSEM = std(targetSmooth,0,1,'omitnan')/sqrt(nSites);
result.distractorSEM = std(distractorSmooth,0,1,'omitnan')/sqrt(nSites);
result.smoothSamples = smoothSamples;
early = timeMs>=40 & timeMs<=240;
late = timeMs>=300 & timeMs<=499;
result.earlyDifference = mean( ...
    result.targetMean(early)-result.distractorMean(early),'omitnan');
result.lateDifference = mean( ...
    result.targetMean(late)-result.distractorMean(late),'omitnan');
end


function limits = sharedYLimits(areaResults)
values = [];
for k = 1:numel(areaResults)
    R = areaResults(k);
    values = [values,R.targetMean+R.targetSEM, ...
        R.targetMean-R.targetSEM, ...
        R.distractorMean+R.distractorSEM, ...
        R.distractorMean-R.distractorSEM]; %#ok<AGROW>
end
values = values(isfinite(values));
span = max(values)-min(values);
padding = max(0.06*span,0.05);
limits = [min(values)-padding,max(values)+padding];
end


function drawBand(ax,x,center,sem,color)
fill(ax,[x fliplr(x)], ...
    [center-sem fliplr(center+sem)],color, ...
    'FaceAlpha',0.16,'EdgeColor','none', ...
    'HandleVisibility','off');
end
