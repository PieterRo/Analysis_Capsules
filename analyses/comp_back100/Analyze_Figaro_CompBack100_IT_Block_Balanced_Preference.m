function OUT = Analyze_Figaro_CompBack100_IT_Block_Balanced_Preference(varargin)
% IT attended-animal preference with each recording block balanced separately.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'MinimumTrialsPerStimulusBlock',2);
addParameter(p,'PermutationSamples',20000);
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
    'Run Figaro visual responsiveness before this analysis.');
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
    size(trialInfo,1)==nTrials && all(trialInfo(:,9)==1) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    selection.threshold==0.5, ...
    'Figaro trial, response, or inclusion definitions changed.');
blocks = unique(trialInfo(:,10));
assert(isequal(blocks(:),[6;7]), ...
    'Expected recording blocks 6 and 7.');
siteTable = selection.siteTable;
sites = find(siteTable.area=="IT" & siteTable.included & ...
    isfinite(siteTable.sdSpont) & siteTable.sdSpont>0);
assert(~isempty(sites),'No selected IT sites.');
nQuartets = 30;
stimulus = trialInfo(:,1);
trialsByStimulusBlock = cell(120,2);
for s = 1:120
    for b = 1:2
        trialsByStimulusBlock{s,b} = find( ...
            stimulus==s & trialInfo(:,10)==blocks(b));
        assert(numel(trialsByStimulusBlock{s,b})>= ...
            opt.MinimumTrialsPerStimulusBlock, ...
            'Stimulus %d lacks trials in block %d.',s,blocks(b));
    end
end
monkeyStimuli = zeros(nQuartets,2);
crocodileStimuli = zeros(nQuartets,2);
for q = 1:nQuartets
    stimuli = 4*(q-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))), ...
        'Quartet %d is not a matched foreground/background crossing.',q);
    if rows(1,5)==1
        monkeyStimuli(q,:) = stimuli(1:2);
        crocodileStimuli(q,:) = stimuli(3:4);
    else
        monkeyStimuli(q,:) = stimuli(3:4);
        crocodileStimuli(q,:) = stimuli(1:2);
    end
end

preSamples = timeMs>=-200 & timeMs<=0;
lateSamples = timeMs>=300 & timeMs<500;
differenceSD = nan(numel(sites),nQuartets);
baselineSD = nan(size(differenceSD));
blockDriftSD = nan(numel(sites),1);
extremePreTrials = zeros(numel(sites),2);
for i = 1:numel(sites)
    site = sites(i);
    trialTrace = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(trialTrace),[nTrials nTimes]));
    preTrial = mean(trialTrace(:,preSamples),2,'omitnan');
    lateTrial = mean(trialTrace(:,lateSamples),2,'omitnan');
    preByStimulusBlock = nan(120,2);
    lateByStimulusBlock = nan(120,2);
    blockPre = nan(1,2);
    for b = 1:2
        blockTrials = trialInfo(:,10)==blocks(b);
        blockPre(b) = mean(preTrial(blockTrials),'omitnan');
        center = median(preTrial(blockTrials),'omitnan');
        robustSD = 1.4826*median( ...
            abs(preTrial(blockTrials)-center),'omitnan');
        extremePreTrials(i,b) = nnz( ...
            abs(preTrial(blockTrials)-center)>5*robustSD);
        for s = 1:120
            rows = trialsByStimulusBlock{s,b};
            preByStimulusBlock(s,b) = mean(preTrial(rows),'omitnan');
            lateByStimulusBlock(s,b) = mean(lateTrial(rows),'omitnan');
        end
    end
    sigma = double(siteTable.sdSpont(site));
    blockDriftSD(i) = (blockPre(2)-blockPre(1))/sigma;
    for q = 1:nQuartets
        monkeyPre = mean(preByStimulusBlock(monkeyStimuli(q,:),:),1);
        crocodilePre = mean(preByStimulusBlock(crocodileStimuli(q,:),:),1);
        monkeyLate = mean(lateByStimulusBlock(monkeyStimuli(q,:),:),1);
        crocodileLate = mean(lateByStimulusBlock(crocodileStimuli(q,:),:),1);
        baselineSD(i,q) = mean(monkeyPre-crocodilePre)/sigma;
        differenceSD(i,q) = mean(monkeyLate-crocodileLate)/sigma;
    end
end
assert(all(isfinite(differenceSD(:))) && ...
    all(isfinite(baselineSD(:))), ...
    'A block-balanced IT response is missing.');

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(opt.RandomSeed,'twister');
signs = 2*(rand(nQuartets,opt.PermutationSamples)>=0.5)-1;
[effect,pValue,qValue] = testQuartets(differenceSD,signs);
[adjustedEffect,adjustedP,adjustedQ] = testQuartets( ...
    differenceSD-baselineSD,signs);
preference = repmat("not significant",numel(sites),1);
preference(qValue<opt.Alpha & effect>0) = "monkey";
preference(qValue<opt.Alpha & effect<0) = "crocodile";
siteResults = table(sites(:),effect,mean(baselineSD,2), ...
    adjustedEffect,pValue,qValue,adjustedP,adjustedQ, ...
    blockDriftSD,extremePreTrials(:,1),extremePreTrials(:,2), ...
    preference,'VariableNames',{'site', ...
    'monkeyMinusCrocodileSD','baselineDifferenceSD', ...
    'baselineAdjustedDifferenceSD','pPermutation','qFDR', ...
    'pBaselineAdjusted','qBaselineAdjustedFDR','blockDriftSD', ...
    'extremePreTrialsBlock6','extremePreTrialsBlock7','preference'});

if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
h = figure('Color','w','Visible','off','Position',[80 80 1320 800]);
ax = axes(h);
limit = max(0.1,ceil(10*max(abs(effect)))/10);
edges = linspace(-limit,limit,25);
centers = (edges(1:end-1)+edges(2:end))/2;
groups = ["not significant" "monkey" "crocodile"];
counts = zeros(numel(centers),3);
for g = 1:3
    counts(:,g) = histcounts(effect(preference==groups(g)),edges).';
end
assert(sum(counts(:))==numel(sites));
bars = bar(ax,centers,counts,'stacked','BarWidth',0.92);
colors = [0.68 0.70 0.72;0.82 0.21 0.17;0.15 0.43 0.74];
for g = 1:3
    bars(g).FaceColor = colors(g,:);
    bars(g).EdgeColor = 'none';
end
hold(ax,'on'); xline(ax,0,':','Color',[.25 .25 .25]);
xlim(ax,[-limit limit]); grid(ax,'on'); box(ax,'off');
xlabel(ax,'Monkey-attended - crocodile-attended response (spontaneous SD)');
ylabel(ax,'Number of IT sites');
title(ax,{'Figaro IT block-balanced attended-object preference | 300-500 ms', ...
    sprintf('%d sites; %d quartets; FDR q<%.2f: monkey %d, crocodile %d', ...
    numel(sites),nQuartets,opt.Alpha,nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"))});
legend(ax,bars,{'Not significant','Monkey attended', ...
    'Crocodile attended'},'Location','northwest');
OUT.figureFile = fullfile(figureDir, ...
    'figaro_comp_back100_IT_block_balanced_preference_histogram.png');
print(h,OUT.figureFile,'-dpng','-r200'); close(h);
OUT.siteResults = siteResults;
OUT.differenceSD = differenceSD;
OUT.baselineSD = baselineSD;
OUT.monkeyStimuli = monkeyStimuli;
OUT.crocodileStimuli = crocodileStimuli;
OUT.blocks = blocks;
OUT.options = opt;
OUT.description = ['Monkey versus crocodile attended is compared within ' ...
    'each quartet and block, averaging the two backgrounds, then blocks ' ...
    'equally. Sites are selected by Figaro best-quartet SNR > 0.5.'];
OUT.caveat = ['Attended animal is always foreground. Do not interpret ' ...
    'the pooled-trial result as an evoked object preference because ' ...
    'recording-block imbalance creates a prestimulus difference.'];
OUT.resultFile = fullfile(metadataDir, ...
    'figaro_comp_back100_IT_block_balanced_preference.mat');
OUT.siteTableFile = fullfile(metadataDir, ...
    'figaro_comp_back100_IT_block_balanced_preference_sites.csv');
writetable(siteResults,OUT.siteTableFile);
save(OUT.resultFile,'OUT','-v7.3');
fprintf('Figaro IT block-balanced: monkey %d, crocodile %d, baseline-adjusted %d; sites %d\n', ...
    nnz(preference=="monkey"),nnz(preference=="crocodile"), ...
    nnz(adjustedQ<opt.Alpha),numel(sites));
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
