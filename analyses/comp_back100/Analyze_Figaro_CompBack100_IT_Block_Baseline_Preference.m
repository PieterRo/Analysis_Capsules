function OUT = Analyze_Figaro_CompBack100_IT_Block_Baseline_Preference(varargin)
% IT attended-animal preference after site- and block-specific baseline subtraction.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'PermutationSamples',20000);
addParameter(p,'Alpha',0.05);
addParameter(p,'RandomSeed',240926);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_monkeyF_20240429_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
assert(all(cellfun(@isfile,{selectionFile,sessionFile,trialFile})), ...
    'Run Figaro visual responsiveness before IT preference.');
V = load(selectionFile,'OUT');
selection = V.OUT;
S = load(sessionFile,'ALLMAT');
conditions = double(S.ALLMAT);
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nSites==1024 && nTrials==2880 && nTimes==700 && ...
    isequal(timeMs,-200:499) && isequal(size(conditions),[120 8]) && ...
    size(trialInfo,1)==nTrials && all(trialInfo(:,9)==1) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    selection.threshold==0.5, ...
    'Figaro trial or site-selection definitions changed.');
blocks = unique(trialInfo(:,10));
assert(isequal(blocks(:),[6;7]),'Expected recording blocks 6 and 7.');
siteTable = selection.siteTable;
sites = find(siteTable.area=="IT" & siteTable.included & ...
    isfinite(siteTable.sdSpont) & siteTable.sdSpont>0);
assert(~isempty(sites),'No selected IT sites.');

stimulus = trialInfo(:,1);
trialsByStimulus = cell(120,1);
for s = 1:120
    trialsByStimulus{s} = find(stimulus==s);
    assert(numel(trialsByStimulus{s})>=2, ...
        'Stimulus %d has fewer than two correct trials.',s);
end
monkeyStimuli = zeros(30,2);
crocodileStimuli = zeros(30,2);
for q = 1:30
    ids = 4*(q-1)+(1:4);
    rows = conditions(ids,:);
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))), ...
        'Quartet %d is not a matched foreground/background crossing.',q);
    if rows(1,5)==1
        monkeyStimuli(q,:) = ids(1:2);
        crocodileStimuli(q,:) = ids(3:4);
    else
        monkeyStimuli(q,:) = ids(3:4);
        crocodileStimuli(q,:) = ids(1:2);
    end
end

preSamples = timeMs>=-200 & timeMs<=0;
lateSamples = timeMs>=300 & timeMs<500;
differenceSD = nan(numel(sites),30);
blockSpontaneous = nan(numel(sites),2);
for i = 1:numel(sites)
    trace = double(squeeze(m.ALLMUA(sites(i),:,:)));
    assert(isequal(size(trace),[nTrials nTimes]));
    preTrial = mean(trace(:,preSamples),2,'omitnan');
    lateTrial = mean(trace(:,lateSamples),2,'omitnan');
    for b = 1:2
        blockSpontaneous(i,b) = mean( ...
            preTrial(trialInfo(:,10)==blocks(b)),'omitnan');
    end
    corrected = lateTrial;
    for b = 1:2
        corrected(trialInfo(:,10)==blocks(b)) = ...
            lateTrial(trialInfo(:,10)==blocks(b))-blockSpontaneous(i,b);
    end
    byStimulus = nan(120,1);
    for s = 1:120
        byStimulus(s) = mean(corrected(trialsByStimulus{s}),'omitnan');
    end
    monkey = mean(byStimulus(monkeyStimuli),2);
    crocodile = mean(byStimulus(crocodileStimuli),2);
    differenceSD(i,:) = ((monkey-crocodile)/ ...
        double(siteTable.sdSpont(sites(i)))).';
end
assert(all(isfinite(differenceSD(:))), ...
    'A selected IT site has missing quartet responses.');

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(opt.RandomSeed,'twister');
signs = 2*(rand(30,opt.PermutationSamples)>=0.5)-1;
effect = mean(differenceSD,2);
nullMeans = abs(differenceSD*signs/30);
pValue = (1+sum(nullMeans>=abs(effect),2))/(opt.PermutationSamples+1);
[ordered,index] = sort(pValue);
n = numel(sites);
adjusted = flipud(cummin(flipud(ordered.*n./(1:n)')));
qValue = nan(n,1);
qValue(index) = min(adjusted,1);
preference = repmat("not significant",n,1);
preference(qValue<opt.Alpha & effect>0) = "monkey";
preference(qValue<opt.Alpha & effect<0) = "crocodile";
siteResults = table(sites(:),effect,pValue,qValue,preference, ...
    'VariableNames',{'site','monkeyMinusCrocodileSD', ...
    'pPermutation','qFDR','preference'});

if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
limit = max(0.1,ceil(10*max(abs(effect)))/10);
edges = linspace(-limit,limit,25);
centers = (edges(1:end-1)+edges(2:end))/2;
groups = ["not significant" "monkey" "crocodile"];
counts = zeros(numel(centers),3);
for g = 1:3
    counts(:,g) = histcounts(effect(preference==groups(g)),edges).';
end
assert(sum(counts(:))==n);
h = figure('Color','w','Visible','off','Position',[80 80 1320 800]);
ax = axes(h);
bars = bar(ax,centers,counts,'stacked','BarWidth',0.92);
colors = [0.68 0.70 0.72;0.82 0.21 0.17;0.15 0.43 0.74];
for g = 1:3
    bars(g).FaceColor = colors(g,:);
    bars(g).EdgeColor = 'none';
end
hold(ax,'on'); xline(ax,0,':','Color',[.25 .25 .25]);
xlim(ax,[-limit limit]); grid(ax,'on'); box(ax,'off');
xlabel(ax,'Monkey attended - crocodile attended response (spontaneous SD)');
ylabel(ax,'Number of IT sites');
title(ax,{'Figaro IT preference | per-block spontaneous subtraction | 300-500 ms', ...
    sprintf('%d sites; 30 quartets; FDR q<%.2f: monkey %d, crocodile %d', ...
    n,opt.Alpha,nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"))});
legend(ax,bars,{'Not significant','Monkey attended', ...
    'Crocodile attended'},'Location','northwest');
OUT.figureFile = fullfile(figureDir, ...
    'figaro_comp_back100_IT_block_baseline_preference_histogram.png');
print(h,OUT.figureFile,'-dpng','-r200'); close(h);
OUT.siteResults = siteResults;
OUT.differenceSD = differenceSD;
OUT.blockSpontaneous = blockSpontaneous;
OUT.blocks = blocks;
OUT.monkeyStimuli = monkeyStimuli;
OUT.crocodileStimuli = crocodileStimuli;
OUT.options = opt;
OUT.caveat = ['Site inclusion retains the original pooled-baseline ' ...
    'SNR > 0.5 cohort. Attended animal is always foreground.'];
OUT.siteTableFile = fullfile(metadataDir, ...
    'figaro_comp_back100_IT_block_baseline_preference_sites.csv');
OUT.resultFile = fullfile(metadataDir, ...
    'figaro_comp_back100_IT_block_baseline_preference.mat');
writetable(siteResults,OUT.siteTableFile);
save(OUT.resultFile,'OUT','-v7.3');
fprintf('Figaro IT per-block baseline: %d sites, monkey %d, crocodile %d, min q %.4f\n', ...
    n,nnz(preference=="monkey"),nnz(preference=="crocodile"),min(qValue));
end
