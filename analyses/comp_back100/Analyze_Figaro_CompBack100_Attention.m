function OUT = Analyze_Figaro_CompBack100_Attention(varargin)
% Attention-index histograms and object-split time courses for Figaro.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'Threshold',0.5);
addParameter(p,'MinimumQuartetsPerSite',5);
addParameter(p,'Alpha',0.05);
addParameter(p,'SmoothWindowMs',15);
parse(p,varargin{:});
opt = p.Results;
assert(opt.Threshold==0.5, ...
    'Run Figaro responsiveness at another threshold before changing this.');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
responseFile = fullfile(metadataDir, ...
    'figaro_comp_back100_responses_3window_raw.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_monkeyF_20240429_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
assert(all(cellfun(@isfile,{selectionFile,responseFile,sessionFile,trialFile})), ...
    'Run Figaro visual responsiveness before attention analysis.');
A = load(selectionFile,'OUT'); V = A.OUT;
A = load(responseFile,'CACHE'); C = A.CACHE;
S = load(sessionFile,'ALLMAT');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nSites==1024 && nTimes==700 && nTrials==2880 && ...
    isequal(timeMs,-200:499) && ...
    isequal(size(C.meanAct),[1024 120 3]) && ...
    isequal(size(V.visibleClass),[1024 120]) && ...
    isequal(double(C.timeWindows(3,:)),[300 500]) && ...
    isequal(size(S.ALLMAT),[120 8]) && ...
    all(trialInfo(:,9)==1) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    S.ALLMAT(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Figaro trial, cache, or condition definitions changed.');
trialCounts = accumarray(trialInfo(:,1),1,[120 1]);
eligible = find(all(reshape(trialCounts,4,30)>=2,1));
assert(numel(eligible)==30,'A Figaro quartet fails the two-trial rule.');

weights = double(C.nObservations(:,:,1));
means = C.meanAct(:,:,1);
squares = C.meanSqAct(:,:,1);
good = weights>0 & isfinite(means) & isfinite(squares);
weights(~good) = 0;
means(~good) = 0;
squares(~good) = 0;
nSpont = sum(weights,2);
mu = sum(weights.*means,2)./nSpont;
secondMoment = sum(weights.*squares,2)./nSpont;
sd = sqrt(max(0,secondMoment-mu.^2).*nSpont./(nSpont-1));
sd(nSpont<=1) = NaN;

objectOnly = zeros(1024,30,'uint8');
target = nan(1024,30);
distractor = nan(1024,30);
for q = eligible
    stimuli = 4*(q-1)+(1:4);
    rows = double(S.ALLMAT(stimuli,:));
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))), ...
        'Quartet %d is not a matched foreground/background crossing.',q);
    visible = V.visibleClass(:,stimuli);
    crocOnly = all(visible==1,2);
    monkeyOnly = all(visible==2,2);
    objectOnly(crocOnly,q) = 1;
    objectOnly(monkeyOnly,q) = 2;
    first = mean(C.meanAct(:,stimuli(1:2),3),2);
    second = mean(C.meanAct(:,stimuli(3:4),3),2);
    onPrimary = objectOnly(:,q)==rows(1,5);
    onSecondary = objectOnly(:,q)>0 & ~onPrimary;
    target(onPrimary,q) = second(onPrimary);
    distractor(onPrimary,q) = first(onPrimary);
    target(onSecondary,q) = first(onSecondary);
    distractor(onSecondary,q) = second(onSecondary);
end
target = (target-mu)./sd;
distractor = (distractor-mu)./sd;
nQuartets = sum(isfinite(target) & isfinite(distractor),2);
meanT = mean(target,2,'omitnan');
meanD = mean(distractor,2,'omitnan');
attentionIndex = (meanT-meanD)./max(abs((meanT+meanD)/2),1e-6);
selected = V.siteTable.included & V.siteTable.hasInBoundsRF & ...
    ~ismember(V.siteTable.site,analysis_excluded_sites('F'));
pValue = nan(1024,1);
for site = find(selected & nQuartets>=opt.MinimumQuartetsPerSite).'
    differences = target(site,:)-distractor(site,:);
    pValue(site) = pairedPvalue(differences(isfinite(differences)));
end
valid = selected & nQuartets>=opt.MinimumQuartetsPerSite & ...
    isfinite(attentionIndex) & isfinite(pValue);
significant = valid & pValue<opt.Alpha;
areas = {1:512,513:768,769:1024};
areaNames = {'V1','V4','IT'};
summary = table(string(areaNames(:)),zeros(3,1),zeros(3,1), ...
    zeros(3,1),zeros(3,1),zeros(3,1), ...
    'VariableNames',{'area','nSelectedPlottable','nValid', ...
    'nSignificant','nSignificantPositive','medianQuartets'});
for a = 1:3
    sites = areas{a};
    summary.nSelectedPlottable(a) = nnz(selected(sites));
    summary.nValid(a) = nnz(valid(sites));
    summary.nSignificant(a) = nnz(significant(sites));
    summary.nSignificantPositive(a) = nnz( ...
        significant(sites) & attentionIndex(sites)>0);
    summary.medianQuartets(a) = median(nQuartets(sites(valid(sites))));
end
if ~isfolder(figureDir); mkdir(figureDir); end
h = figure('Color','w','Visible','off','Position',[50 50 1800 610]);
layout = tiledlayout(h,1,3,'Padding','compact','TileSpacing','compact');
edges = linspace(-2,2,31);
for a = 1:3
    ax = nexttile(layout,a);
    sites = areas{a};
    values = min(max(attentionIndex(sites(valid(sites))),-2),2);
    sigValues = min(max(attentionIndex(sites(significant(sites))),-2),2);
    histogram(ax,values,'BinEdges',edges,'FaceColor',[.8 .8 .8], ...
        'EdgeColor','none');
    hold(ax,'on');
    histogram(ax,sigValues,'BinEdges',edges, ...
        'FaceColor',[.85 .2 .2],'EdgeColor','none');
    xline(ax,0,':','HandleVisibility','off');
    xlim(ax,[-2 2]); grid(ax,'on'); box(ax,'off');
    xlabel(ax,'Attention index'); ylabel(ax,'Number of sites');
    title(ax,sprintf('%s: N=%d; p<%.2f N=%d',areaNames{a}, ...
        numel(values),opt.Alpha,numel(sigValues)));
    legend(ax,{'All included sites','Significant sites'}, ...
        'Location','best');
end
title(layout,{['Figaro CompBack100 attention index at ' ...
    'object-only RFs, 300-500 ms'], ...
    'SNR > 0.5; city and jungle averaged within quartet; provisional RF geometry'});
histogramFile = fullfile(figureDir, ...
    'figaro_comp_back100_attention_index_histograms_threshold0p5_provisional.png');
print(h,histogramFile,'-dpng','-r220');
close(h);

trialsByStimulus = cell(120,1);
for stimulus = 1:120
    trialsByStimulus{stimulus} = find(trialInfo(:,1)==stimulus);
    assert(numel(trialsByStimulus{stimulus})==24);
end
tracesT = nan(1024,2,nTimes);
tracesD = nan(1024,2,nTimes);
traceQuartets = zeros(1024,2);
late = timeMs>=300 & timeMs<500;
for site = find(significant).'
    siteData = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(siteData),[nTrials nTimes]));
    stimulusMean = nan(120,nTimes);
    for stimulus = 1:120
        stimulusMean(stimulus,:) = mean( ...
            siteData(trialsByStimulus{stimulus},:),1,'omitnan');
    end
    byObjectT = {nan(30,nTimes),nan(30,nTimes)};
    byObjectD = {nan(30,nTimes),nan(30,nTimes)};
    for q = eligible
        object = double(objectOnly(site,q));
        if object==0; continue; end
        stimuli = 4*(q-1)+(1:4);
        first = mean(stimulusMean(stimuli(1:2),:),1);
        second = mean(stimulusMean(stimuli(3:4),:),1);
        if object==S.ALLMAT(stimuli(1),5)
            byObjectT{object}(q,:) = second;
            byObjectD{object}(q,:) = first;
        else
            byObjectT{object}(q,:) = first;
            byObjectD{object}(q,:) = second;
        end
    end
    allT = [byObjectT{1};byObjectT{2}];
    allD = [byObjectD{1};byObjectD{2}];
    assert(abs(mean(allT(:,late),'all','omitnan')-mu(site)- ...
        sd(site)*meanT(site))<1e-5 && ...
        abs(mean(allD(:,late),'all','omitnan')-mu(site)- ...
        sd(site)*meanD(site))<1e-5, ...
        'Raw late response does not reproduce site %d index.',site);
    for object = 1:2
        traceQuartets(site,object) = nnz(isfinite(byObjectT{object}(:,1)));
        if traceQuartets(site,object)==0; continue; end
        tracesT(site,object,:) = reshape( ...
            (mean(byObjectT{object},1,'omitnan')-mu(site))/sd(site), ...
            1,1,nTimes);
        tracesD(site,object,:) = reshape( ...
            (mean(byObjectD{object},1,'omitnan')-mu(site))/sd(site), ...
            1,1,nTimes);
    end
    assert(sum(traceQuartets(site,:))==nQuartets(site));
end
smoothSamples = max(1,round(opt.SmoothWindowMs/median(diff(timeMs))));
if mod(smoothSamples,2)==0; smoothSamples = smoothSamples+1; end
tracesT = movmean(tracesT,smoothSamples,3,'omitnan');
tracesD = movmean(tracesD,smoothSamples,3,'omitnan');
panel = cell(2,3);
allValues = [];
for object = 1:2
    for a = 1:3
        sites = areas{a};
        sites = sites(traceQuartets(sites,object)>0);
        if isempty(sites); continue; end
        t = reshape(tracesT(sites,object,:),numel(sites),nTimes);
        d = reshape(tracesD(sites,object,:),numel(sites),nTimes);
        result = struct('sites',sites,'nQuartets',traceQuartets(sites,object), ...
            'meanT',mean(t,1,'omitnan'),'meanD',mean(d,1,'omitnan'), ...
            'semT',std(t,0,1,'omitnan')/sqrt(numel(sites)), ...
            'semD',std(d,0,1,'omitnan')/sqrt(numel(sites)));
        panel{object,a} = result;
        allValues = [allValues,result.meanT-result.semT, ...
            result.meanT+result.semT,result.meanD-result.semD, ...
            result.meanD+result.semD]; %#ok<AGROW>
    end
end
span = max(allValues)-min(allValues);
sharedY = [min(allValues)-.06*span,max(allValues)+.06*span];
h = figure('Color','w','Visible','off','Position',[30 30 1800 1080]);
layout = tiledlayout(h,2,3,'Padding','compact','TileSpacing','compact');
objectNames = {'Crocodile','Monkey'};
for row = 1:2
    object = 3-row;
    for a = 1:3
        ax = nexttile(layout,(row-1)*3+a);
        r = panel{object,a};
        if isempty(r)
            text(ax,.5,.5,'No qualifying sites','Units','normalized', ...
                'HorizontalAlignment','center');
            continue;
        end
        hold(ax,'on');
        drawBand(ax,timeMs,r.meanT,r.semT,[.10 .43 .75]);
        drawBand(ax,timeMs,r.meanD,r.semD,[.84 .20 .16]);
        lineT = plot(ax,timeMs,r.meanT,'Color',[.10 .43 .75],'LineWidth',2);
        lineD = plot(ax,timeMs,r.meanD,'Color',[.84 .20 .16],'LineWidth',2);
        xline(ax,0,'--','HandleVisibility','off');
        yline(ax,0,':','HandleVisibility','off');
        xlim(ax,[min(timeMs) max(timeMs)]); ylim(ax,sharedY);
        grid(ax,'on'); box(ax,'off');
        title(ax,sprintf('RF on %s | %s: N=%d; median %d quartets', ...
            lower(objectNames{object}),areaNames{a},numel(r.sites), ...
            round(median(r.nQuartets))));
        xlabel(ax,'Time from stimulus onset (ms)');
        ylabel(ax,'Response vs. spontaneous (SD)');
        if a==1
            legend(ax,[lineT lineD], ...
                {'RF object attended (T)','RF object unattended (D)'}, ...
                'Location','best');
        end
    end
end
title(layout,{'Figaro CompBack100 attended and unattended time courses', ...
    sprintf(['Selected by 300-500 ms paired quartet p<%.2f; ' ...
    '%g ms smoothing; SEM across sites; provisional RF geometry'], ...
    opt.Alpha,opt.SmoothWindowMs)});
timecourseFile = fullfile(figureDir, ...
    'figaro_comp_back100_attention_timecourses_threshold0p5_provisional.png');
print(h,timecourseFile,'-dpng','-r220');
close(h);

OUT = struct('summary',summary,'objectOnly',objectOnly, ...
    'eligibleQuartets',eligible, ...
    'targetByQuartet',target,'distractorByQuartet',distractor, ...
    'nQuartets',nQuartets,'attentionIndex',attentionIndex, ...
    'pValue',pValue,'valid',valid,'significant',significant, ...
    'timeMs',timeMs,'timecoursePanels',{panel}, ...
    'histogramFile',histogramFile,'timecourseFile',timecourseFile, ...
    'options',opt,'sourceSelectionFile',selectionFile, ...
    'sourceResponseFile',responseFile,'sourceTrialFile',trialFile, ...
    'bitmapValidated',false);
OUT.resultFile = fullfile(metadataDir, ...
    'figaro_comp_back100_attention_threshold0p5_provisional.mat');
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end

function p = pairedPvalue(differences)
differences = double(differences(:));
meanDifference = mean(differences);
sdDifference = std(differences,0);
if sdDifference<=1e-12
    p = double(abs(meanDifference)<=1e-12);
    return;
end
t = meanDifference/(sdDifference/sqrt(numel(differences)));
if exist('tcdf','file')==2 || exist('tcdf','builtin')==5
    p = 2*tcdf(-abs(t),numel(differences)-1);
else
    p = erfc(abs(t)/sqrt(2));
end
end

function drawBand(ax,x,center,sem,color)
fill(ax,[x fliplr(x)], ...
    [center-sem fliplr(center+sem)],color, ...
    'FaceAlpha',.16,'EdgeColor','none','HandleVisibility','off');
end
