function OUT = Analyze_Figaro_CompBack100_IT_Attended_Object_Preference(varargin)
% Audit the confounded pooled-trial IT preference and its time courses.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'MinimumTrialsPerStimulus',2);
addParameter(p,'PermutationSamples',20000);
addParameter(p,'SmoothWindowMs',15);
addParameter(p,'Alpha',0.05);
addParameter(p,'RandomSeed',240926);
parse(p,varargin{:});
opt = p.Results;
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
assert(all(cellfun(@isfile, ...
    {selectionFile,responseFile,sessionFile,trialFile})), ...
    'Run Figaro visual responsiveness before attended-object preference.');
V = load(selectionFile,'OUT'); selection = V.OUT;
C = load(responseFile,'CACHE'); cache = C.CACHE;
S = load(sessionFile,'ALLMAT'); conditions = double(S.ALLMAT);
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nSites==1024 && nTrials==2880 && nTimes==700 && ...
    isequal(timeMs,-200:499) && isequal(size(conditions),[120 8]) && ...
    isequal(size(cache.meanAct),[1024 120 3]) && ...
    isequal(double(cache.timeWindows),[-200 0;40 240;300 500]) && ...
    size(trialInfo,1)==nTrials && all(trialInfo(:,9)==1) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    selection.threshold==0.5, ...
    'Figaro conditions, response windows, or site selection changed.');
siteTable = selection.siteTable;
sites = find(siteTable.area=="IT" & siteTable.included & ...
    isfinite(siteTable.sdSpont) & siteTable.sdSpont>0);
assert(~isempty(sites),'No selected IT sites.');
counts = accumarray(trialInfo(:,1),1,[120 1]);
eligible = find(all(reshape(counts,4,30)>= ...
    opt.MinimumTrialsPerStimulus,1));
assert(numel(eligible)>=20,'Too few complete matched quartets.');
nQuartets = numel(eligible);
monkeyStimuli = zeros(nQuartets,2);
crocodileStimuli = zeros(nQuartets,2);
for k = 1:nQuartets
    stimuli = 4*(eligible(k)-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))), ...
        'Quartet %d is not a matched foreground/background crossing.', ...
        eligible(k));
    if rows(1,5)==1
        monkeyStimuli(k,:) = stimuli(1:2);
        crocodileStimuli(k,:) = stimuli(3:4);
    else
        monkeyStimuli(k,:) = stimuli(3:4);
        crocodileStimuli(k,:) = stimuli(1:2);
    end
end
sigma = double(siteTable.sdSpont(sites));
late = double(cache.meanAct(sites,:,3));
spont = double(cache.meanAct(sites,:,1));
shape = [numel(sites) nQuartets 2];
monkeyLate = mean(reshape(late(:,monkeyStimuli(:)),shape),3);
crocodileLate = mean(reshape(late(:,crocodileStimuli(:)),shape),3);
monkeySpont = mean(reshape(spont(:,monkeyStimuli(:)),shape),3);
crocodileSpont = mean(reshape(spont(:,crocodileStimuli(:)),shape),3);
differenceSD = (monkeyLate-crocodileLate)./sigma;
baselineSD = (monkeySpont-crocodileSpont)./sigma;
adjustedSD = differenceSD-baselineSD;
assert(isequal(size(differenceSD),[numel(sites) nQuartets]) && ...
    all(isfinite(differenceSD(:))) && all(isfinite(baselineSD(:))), ...
    'A selected IT site has missing quartet responses.');

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(opt.RandomSeed,'twister');
signs = 2*(rand(nQuartets,opt.PermutationSamples)>=0.5)-1;
[effect,pValue,qValue] = testQuartets(differenceSD,signs);
[adjustedEffect,adjustedP,adjustedQ] = testQuartets(adjustedSD,signs);
preference = repmat("not significant",numel(sites),1);
preference(qValue<opt.Alpha & effect>0) = "monkey";
preference(qValue<opt.Alpha & effect<0) = "crocodile";
siteResults = table(sites(:),effect,mean(baselineSD,2), ...
    adjustedEffect,pValue,qValue,adjustedP,adjustedQ,preference, ...
    'VariableNames',{'site','monkeyMinusCrocodileSD', ...
    'baselineDifferenceSD','baselineAdjustedDifferenceSD', ...
    'pPermutation','qFDR','pBaselineAdjusted', ...
    'qBaselineAdjustedFDR','preference'});

if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
limit = max(0.1,ceil(10*max(abs(effect)))/10);
edges = linspace(-limit,limit,25);
centers = (edges(1:end-1)+edges(2:end))/2;
groups = ["not significant" "monkey" "crocodile"];
histogramCounts = zeros(numel(centers),3);
for g = 1:3
    histogramCounts(:,g) = histcounts( ...
        effect(preference==groups(g)),edges).';
end
assert(sum(histogramCounts(:))==numel(sites));
h = figure('Color','w','Visible','off','Position',[80 80 1320 800]);
ax = axes(h);
bars = bar(ax,centers,histogramCounts,'stacked','BarWidth',0.92);
colors = [0.68 0.70 0.72;0.82 0.21 0.17;0.15 0.43 0.74];
for g = 1:3
    bars(g).FaceColor = colors(g,:);
    bars(g).EdgeColor = 'none';
end
hold(ax,'on');
xline(ax,0,':','Color',[.25 .25 .25]);
xlim(ax,[-limit limit]); grid(ax,'on'); box(ax,'off');
xlabel(ax,'Monkey-attended - crocodile-attended response (spontaneous SD)');
ylabel(ax,'Number of IT sites');
title(ax,{'Figaro IT pooled-trial preference audit | 300-500 ms', ...
    sprintf('%d responsive sites; %d quartets; FDR q<%.2f: monkey %d, crocodile %d', ...
    numel(sites),nQuartets,opt.Alpha,nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"))});
legend(ax,bars,{'Not significant','Monkey attended', ...
    'Crocodile attended'},'Location','northwest');
OUT.histogramFile = fullfile(figureDir, ...
    'figaro_comp_back100_IT_attended_object_preference_histogram.png');
print(h,OUT.histogramFile,'-dpng','-r200');
close(h);

selected = preference~="not significant";
traceSites = sites(selected);
selectedEffect = effect(selected);
trialsByStimulus = cell(120,1);
for stimulus = 1:120
    trialsByStimulus{stimulus} = find(trialInfo(:,1)==stimulus);
end
weights = double(cache.nObservations(:,:,1));
means = double(cache.meanAct(:,:,1));
good = weights>0 & isfinite(means);
weights(~good) = 0;
means(~good) = 0;
muSpont = sum(weights.*means,2)./sum(weights,2);
monkeyTrace = nan(numel(traceSites),nTimes);
crocodileTrace = nan(numel(traceSites),nTimes);
lateSamples = timeMs>=300 & timeMs<500;
for i = 1:numel(traceSites)
    site = traceSites(i);
    trialTrace = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(trialTrace),[nTrials nTimes]));
    stimulusTrace = nan(120,nTimes);
    for stimulus = 1:120
        stimulusTrace(stimulus,:) = mean( ...
            trialTrace(trialsByStimulus{stimulus},:),1,'omitnan');
    end
    monkeyByQuartet = nan(nQuartets,nTimes);
    crocodileByQuartet = nan(nQuartets,nTimes);
    for k = 1:nQuartets
        monkeyByQuartet(k,:) = mean( ...
            stimulusTrace(monkeyStimuli(k,:),:),1);
        crocodileByQuartet(k,:) = mean( ...
            stimulusTrace(crocodileStimuli(k,:),:),1);
    end
    monkeyTrace(i,:) = (mean(monkeyByQuartet,1)-muSpont(site))/ ...
        siteTable.sdSpont(site);
    crocodileTrace(i,:) = (mean(crocodileByQuartet,1)- ...
        muSpont(site))/siteTable.sdSpont(site);
    assert(abs(mean(monkeyTrace(i,lateSamples)- ...
        crocodileTrace(i,lateSamples))-selectedEffect(i))<1e-5, ...
        'Site %d raw trace does not reproduce its late preference.',site);
end
smoothSamples = max(1,round(opt.SmoothWindowMs/median(diff(timeMs))));
if mod(smoothSamples,2)==0; smoothSamples = smoothSamples+1; end
monkeyTrace = movmean(monkeyTrace,smoothSamples,2);
crocodileTrace = movmean(crocodileTrace,smoothSamples,2);
h = figure('Color','w','Visible','off','Position',[80 80 1500 860]);
layout = tiledlayout(h,2,2,'Padding','compact','TileSpacing','compact');
for g = 1:2
    name = groups(g+1);
    take = preference(selected)==name;
    n = nnz(take);
    ax = nexttile(layout,2*g-1);
    hold(ax,'on');
    if n>0
        plotSeries(ax,timeMs,monkeyTrace(take,:),[.82 .21 .17], ...
            'Monkey attended');
        plotSeries(ax,timeMs,crocodileTrace(take,:),[.15 .43 .74], ...
            'Crocodile attended');
        legend(ax,'Location','northwest');
    end
    decorateAxis(ax,timeMs);
    ylabel(ax,'Response relative to spontaneous activity (SD)');
    title(ax,sprintf('%s-preferring IT sites | n=%d', ...
        upperFirst(name),n));
    ax = nexttile(layout,2*g);
    hold(ax,'on');
    if n>0
        color = [.82 .21 .17];
        if name=="crocodile"; color = [.15 .43 .74]; end
        plotSeries(ax,timeMs,monkeyTrace(take,:)- ...
            crocodileTrace(take,:),color,'Monkey - crocodile');
    end
    decorateAxis(ax,timeMs);
    yline(ax,0,':','Color',[.45 .45 .45], ...
        'HandleVisibility','off');
    ylabel(ax,'Monkey - crocodile attended (SD)');
    title(ax,'Attended-object difference');
end
title(layout,{'Figaro CompBack100 IT attended-object time courses', ...
    sprintf('Selected at 300-500 ms; %d matched quartets; %g-ms smoothing', ...
    nQuartets,opt.SmoothWindowMs)});
OUT.timecourseFile = fullfile(figureDir, ...
    'figaro_comp_back100_IT_attended_object_preference_timecourses.png');
print(h,OUT.timecourseFile,'-dpng','-r180');
close(h);

OUT.siteResults = siteResults;
OUT.eligibleQuartets = eligible(:);
OUT.monkeyStimuli = monkeyStimuli;
OUT.crocodileStimuli = crocodileStimuli;
OUT.differenceSD = differenceSD;
OUT.baselineSD = baselineSD;
OUT.timeMs = timeMs;
OUT.traceSites = traceSites;
OUT.monkeyTrace = monkeyTrace;
OUT.crocodileTrace = crocodileTrace;
OUT.options = opt;
OUT.caveat = ['Attended animal is always foreground. ' ...
    'The pooled-trial result is confounded by unequal condition counts ' ...
    'across recording blocks with different spontaneous activity. ' ...
    'Use the block-balanced analysis for inference. ' ...
    'Late-window selected time courses are descriptive.'];
OUT.resultFile = fullfile(metadataDir, ...
    'figaro_comp_back100_IT_attended_object_preference.mat');
save(OUT.resultFile,'OUT','-v7.3');
fprintf('Figaro IT sites %d; monkey %d, crocodile %d; baseline-adjusted FDR %d\n', ...
    numel(sites),nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"),nnz(adjustedQ<opt.Alpha));
end

function [effect,pValue,qValue] = testQuartets(differences,signs)
nQuartets = size(differences,2);
nSites = size(differences,1);
effect = mean(differences,2);
nullMeans = abs(differences*signs/nQuartets);
pValue = (1+sum(nullMeans>=abs(effect),2))/(size(signs,2)+1);
[ordered,index] = sort(pValue);
adjusted = flipud(cummin(flipud(ordered.*nSites./(1:nSites)')));
qValue = nan(nSites,1);
qValue(index) = min(adjusted,1);
end

function plotSeries(ax,timeMs,values,color,label)
n = size(values,1);
center = mean(values,1);
sem = zeros(size(center));
if n>1; sem = std(values,0,1)/sqrt(n); end
fill(ax,[timeMs fliplr(timeMs)], ...
    [center-sem fliplr(center+sem)],color,'FaceAlpha',0.15, ...
    'EdgeColor','none','HandleVisibility','off');
plot(ax,timeMs,center,'Color',color,'LineWidth',2, ...
    'DisplayName',label);
end

function decorateAxis(ax,timeMs)
xline(ax,0,'--','Color',[.35 .35 .35], ...
    'HandleVisibility','off');
xlim(ax,[min(timeMs) max(timeMs)]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Time from stimulus onset (ms)');
end

function label = upperFirst(value)
label = char(value);
label(1) = upper(label(1));
end
