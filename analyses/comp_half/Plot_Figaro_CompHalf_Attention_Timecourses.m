function OUT = Plot_Figaro_CompHalf_Attention_Timecourses(varargin)
% Attended and unattended traces at inferred single-animal Figaro RFs.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'Alpha',0.05);
addParameter(p,'SmoothWindowMs',15);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
attentionFile = fullfile(metadataDir, ...
    'figaro_comp_half_attention_index_histograms_V1_V4_IT_300_500ms.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_half', ...
    'ObjAtt_Shapes_comp_half_monkeyF_20240501_B1.mat');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
assert(isfile(attentionFile) && isfile(trialFile) && ...
    isfile(sessionFile) && isfile(selectionFile), ...
    'Required Figaro CompHalf inputs are missing.');
A = load(attentionFile,'OUT'); attention = A.OUT;
A = load(selectionFile,'OUT'); selection = A.OUT.siteTable;
S = load(sessionFile,'ALLMAT');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && size(trialInfo,1)==nTrials && ...
    nTimes==numel(timeMs) && isequal(timeMs,-200:499) && ...
    isequal(size(S.ALLMAT),[228 9]) && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=228) && ...
    all(trialInfo(:,10)==1) && ...
    all(max(abs(trialInfo(:,1:9)- ...
    S.ALLMAT(trialInfo(:,1),:)),[],2)<1e-9) && ...
    ~attention.bitmapValidated, ...
    'Raw trials, stimuli, or geometry flag differ from Figaro CompHalf.');
trialsByStimulus = cell(228,1);
for stimulus = 1:228
    trialsByStimulus{stimulus} = find( ...
        trialInfo(:,1)==stimulus);
end
correctCounts = reshape(cellfun(@numel,trialsByStimulus),4,57);
eligibleCounts = correctCounts(:,attention.eligibleQuartets);
assert(all(ismember(attention.eligibleQuartets,1:57)) && ...
    all(eligibleCounts(:)>= ...
    attention.options.MinimumTrialsPerStimulus), ...
    'An eligible stimulus has too few correct trials.');
areas = ["V1";"V4";"IT"];
objects = ["crocodile";"monkey";"cronkey";"moncodile"];
results = cell(4,3);
late = timeMs>=300 & timeMs<500;
for a = 1:3
    source = attention.area{a};
    assert(source.area==areas(a));
    significant = source.siteTable.validSite & ...
        source.siteTable.pValue<opt.Alpha;
    rows = find(significant);
    sites = double(source.siteTable.site(significant));
    assert(~isempty(sites),'No significant sites in %s.',areas(a));
    target = nan(numel(sites),nTimes,4);
    distractor = nan(numel(sites),nTimes,4);
    nQuartets = zeros(numel(sites),4);
    for i = 1:numel(sites)
        site = sites(i);
        siteData = double(squeeze(m.ALLMUA(site,:,:)));
        assert(isequal(size(siteData),[nTrials nTimes]), ...
            'Unexpected trial slice for site %d.',site);
        stimulusMean = nan(228,nTimes);
        for k = 1:numel(attention.eligibleQuartets)
            q = attention.eligibleQuartets(k);
            stimuli = 4*(q-1)+(1:4);
            for j = 1:4
                stim = stimuli(j);
                stimulusMean(stim,:) = mean( ...
                    siteData(trialsByStimulus{stim},:),1,'omitnan');
            end
        end
        mu = double(selection.muSpont(site));
        sd = double(selection.sdSpont(site));
        assert(selection.site(site)==site && isfinite(mu) && sd>0);
        pooledTarget = nan(57,nTimes);
        pooledDistractor = nan(57,nTimes);
        objectTarget = {nan(57,nTimes),nan(57,nTimes), ...
            nan(57,nTimes),nan(57,nTimes)};
        objectDistractor = {nan(57,nTimes),nan(57,nTimes), ...
            nan(57,nTimes),nan(57,nTimes)};
        for k = 1:numel(attention.eligibleQuartets)
            q = attention.eligibleQuartets(k);
            obj = double(source.rfObjectByQuartet(rows(i),k));
            if obj==0; continue; end
            stimuli = 4*(q-1)+(1:4);
            primary = 2*S.ALLMAT(stimuli(1),9)+ ...
                S.ALLMAT(stimuli(1),5);
            firstForeground = mean(stimulusMean(stimuli(1:2),:),1);
            secondForeground = mean(stimulusMean(stimuli(3:4),:),1);
            if obj==primary
                t = secondForeground;
                d = firstForeground;
            else
                t = firstForeground;
                d = secondForeground;
            end
            pooledTarget(q,:) = t;
            pooledDistractor(q,:) = d;
            objectTarget{obj}(q,:) = t;
            objectDistractor{obj}(q,:) = d;
        end
        meanPooledT = mean(pooledTarget,1,'omitnan');
        meanPooledD = mean(pooledDistractor,1,'omitnan');
        assert(abs(mean(meanPooledT(late))-mu - ...
            sd*source.siteTable.meanT(rows(i)))<1e-5 && ...
            abs(mean(meanPooledD(late))-mu - ...
            sd*source.siteTable.meanD(rows(i)))<1e-5, ...
            'Late trace does not reproduce site %d index means.',site);
        for obj = 1:4
            nQuartets(i,obj) = nnz(isfinite(objectTarget{obj}(:,1)));
            if nQuartets(i,obj)==0; continue; end
            target(i,:,obj) = ...
                (mean(objectTarget{obj},1,'omitnan')-mu)/sd;
            distractor(i,:,obj) = ...
                (mean(objectDistractor{obj},1,'omitnan')-mu)/sd;
        end
        assert(sum(nQuartets(i,:))== ...
            source.siteTable.nQuartets(rows(i)), ...
            'Object split does not reconstruct site %d quartet count.',site);
        if i==1 || mod(i,25)==0 || i==numel(sites)
            fprintf('Figaro CompHalf %s time course: site %d/%d\n', ...
                areas(a),i,numel(sites));
        end
    end
    for obj = 1:4
        use = nQuartets(:,obj)>0;
        results{obj,a} = summarize(areas(a),objects(obj), ...
            sites(use),target(use,:,obj),distractor(use,:,obj), ...
            nQuartets(use,obj),timeMs,opt.SmoothWindowMs);
    end
end

allValues = [];
for obj = 1:4
    for a = 1:3
        r = results{obj,a};
        allValues = [allValues,r.targetMean+r.targetSEM, ...
            r.targetMean-r.targetSEM, ...
            r.distractorMean+r.distractorSEM, ...
            r.distractorMean-r.distractorSEM]; %#ok<AGROW>
    end
end
allValues = allValues(isfinite(allValues));
assert(~isempty(allValues),'No finite attention time courses.');
span = max(allValues)-min(allValues);
ylimShared = [min(allValues)-0.06*span, ...
    max(allValues)+0.06*span];
if ~isfolder(figureDir); mkdir(figureDir); end
h = figure('Color','w','Visible','off', ...
    'Position',[30 30 2250 1780]);
layout = tiledlayout(h,4,3,'Padding','compact', ...
    'TileSpacing','compact');
targetColor = [0.10 0.43 0.75];
distractorColor = [0.84 0.20 0.16];
summaryRows = cell(12,1);
for obj = 1:4
    for a = 1:3
        r = results{obj,a};
        ax = nexttile(layout,(obj-1)*3+a);
        hold(ax,'on');
        if ~isempty(r.sites)
            drawBand(ax,timeMs,r.targetMean,r.targetSEM,targetColor);
            drawBand(ax,timeMs,r.distractorMean,r.distractorSEM, ...
                distractorColor);
            lineT = plot(ax,timeMs,r.targetMean, ...
                'Color',targetColor,'LineWidth',2);
            lineD = plot(ax,timeMs,r.distractorMean, ...
                'Color',distractorColor,'LineWidth',2);
        end
        xline(ax,0,'--','Color',[0.35 0.35 0.35], ...
            'HandleVisibility','off');
        yline(ax,0,':','Color',[0.55 0.55 0.55], ...
            'HandleVisibility','off');
        xlim(ax,[min(timeMs) max(timeMs)]);
        ylim(ax,ylimShared);
        grid(ax,'on'); box(ax,'off');
        xlabel(ax,'Time from stimulus onset (ms)');
        ylabel(ax,'Response relative to spontaneous activity (SD)');
        if isempty(r.sites)
            title(ax,sprintf('RF on %s | %s: no sites', ...
                r.object,areas(a)));
        else
            title(ax,sprintf(['RF on %s | %s: N=%d sites; ' ...
                'median %d quartets\nearly T-D %.3f; ' ...
                'late T-D %.3f SD'],r.object,areas(a), ...
                numel(r.sites),round(median(r.nQuartets)), ...
                r.earlyDifference,r.lateDifference));
            if a==1 && obj==1
                legend(ax,[lineT lineD], ...
                    {'RF object attended (T)', ...
                    'RF object unattended (D)'}, ...
                    'Location','best');
            end
        end
        summaryRows{(obj-1)*3+a} = table(areas(a),objects(obj), ...
            numel(r.sites),median(r.nQuartets), ...
            r.earlyDifference,r.lateDifference, ...
            'VariableNames',{'area','rfObject','nSites', ...
            'medianQuartets','earlyDifference','lateDifference'});
    end
end
title(layout,{'Figaro CompHalf attended and unattended response time courses', ...
    sprintf(['Sites selected by pooled 300-500 ms paired quartet ' ...
    'effect (p<%.2f uncorrected); %g ms smoothing; SEM across sites'], ...
    opt.Alpha,opt.SmoothWindowMs), ...
    'Inferred Nilson outlines; Figaro bitmaps not yet verified'});
summary = vertcat(summaryRows{:});
OUT = struct();
OUT.area = results;
OUT.summary = summary;
OUT.timeMs = timeMs;
OUT.options = opt;
OUT.bitmapValidated = false;
OUT.sourceAttentionFile = attentionFile;
OUT.sourceTrialFile = trialFile;
OUT.rfProvenanceNote = attention.rfProvenanceNote;
OUT.description = ['Late-attention-significant sites only. Inferred ' ...
    'single-animal RF quartets are split by crocodile, monkey, ' ...
    'cronkey, and moncodile. The two background stimulus means ' ...
    'are averaged within each foreground state, quartets equally ' ...
    'within site, and sites equally within panel. Traces are ' ...
    'normalized by pooled spontaneous mean and SD.'];
stem = 'figaro_comp_half_attention_timecourses_significant_V1_V4_IT_by_rf_object';
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r180');
save(OUT.resultFile,'OUT','-v7.3');
close(h);
disp(summary);
end

function result = summarize(area,object,sites,target,distractor, ...
        nQuartets,timeMs,smoothWindowMs)
result = struct();
result.area = area;
result.object = object;
result.sites = sites;
result.nQuartets = nQuartets;
result.targetBySite = target;
result.distractorBySite = distractor;
result.targetMean = nan(1,numel(timeMs));
result.distractorMean = nan(1,numel(timeMs));
result.targetSEM = nan(1,numel(timeMs));
result.distractorSEM = nan(1,numel(timeMs));
result.earlyDifference = NaN;
result.lateDifference = NaN;
if isempty(sites); return; end
smoothSamples = max(1,round(smoothWindowMs/median(diff(timeMs))));
if mod(smoothSamples,2)==0; smoothSamples = smoothSamples+1; end
targetSmooth = movmean(target,smoothSamples,2,'omitnan');
distractorSmooth = movmean(distractor,smoothSamples,2,'omitnan');
result.targetMean = mean(targetSmooth,1,'omitnan');
result.distractorMean = mean(distractorSmooth,1,'omitnan');
result.targetSEM = std(targetSmooth,0,1,'omitnan')/sqrt(numel(sites));
result.distractorSEM = ...
    std(distractorSmooth,0,1,'omitnan')/sqrt(numel(sites));
early = timeMs>=40 & timeMs<240;
late = timeMs>=300 & timeMs<500;
result.earlyDifference = mean( ...
    result.targetMean(early)-result.distractorMean(early));
result.lateDifference = mean( ...
    result.targetMean(late)-result.distractorMean(late));
end

function drawBand(ax,x,center,sem,color)
fill(ax,[x fliplr(x)], ...
    [center-sem fliplr(center+sem)],color, ...
    'FaceAlpha',0.16,'EdgeColor','none', ...
    'HandleVisibility','off');
end
