function OUT = Plot_CompBack100_Behavioral_Accuracy(varargin)
% Compare Nilson's completed-trial accuracy by animal, cue, and background.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'PermutationSamples',20000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=100);
addParameter(p,'BootstrapSamples',5000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=100);
addParameter(p,'RandomSeed',240928, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
parse(p,varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
figuresDir = fullfile(outputRoot,'figures');
metadataDir = fullfile(outputRoot,'metadata');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
assert(isfile(sessionFile) && isfile(trialFile), ...
    'A required Comp_back100 session or trial file is missing.');
S = load(sessionFile,'ALLMAT');
m = matfile(trialFile);
trials = double(m.ALLMAT);
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[320 8]) && ...
    size(trials,2)>=9 && ...
    all(trials(:,1)>=1 & trials(:,1)<=320 & ...
    trials(:,1)==floor(trials(:,1))) && ...
    all(max(abs(trials(:,1:8)- ...
    conditions(trials(:,1),:)),[],2)<1e-9) && ...
    all(ismember(unique(trials(:,9)),[-1 1])), ...
    'Trial outcomes or condition definitions are invalid.');

correctByStimulus = accumarray(trials(trials(:,9)==1,1),1,[320 1]);
incorrectByStimulus = accumarray(trials(trials(:,9)==-1,1),1,[320 1]);
trialsByStimulus = correctByStimulus+incorrectByStimulus;
assert(all(trialsByStimulus>0) && ...
    sum(trialsByStimulus)==size(trials,1), ...
    'The per-stimulus counts do not cover all trials.');
accuracyByStimulus = correctByStimulus./trialsByStimulus;
primaryClass = conditions(:,5);
foreground = conditions(:,4);
primaryCue = conditions(:,7);
background = conditions(:,8);
assert(all(ismember(primaryClass,[1 2])) && ...
    all(ismember(foreground,[1 2])) && ...
    all(ismember(primaryCue,[1 2])) && ...
    all(ismember(background,[1 2])), ...
    'Unexpected animal, cue, foreground, or background code.');
frontClass = primaryClass;
frontClass(foreground==1) = 3-primaryClass(foreground==1);
frontCue = ones(320,1);
frontCue(foreground==2) = primaryCue(foreground==2);
group = nan(320,1);
group(frontClass==2) = frontCue(frontClass==2);
group(frontClass==1) = 2+frontCue(frontClass==1);
assert(all(ismember(group,1:4)), ...
    'The animal/cue assignment did not cover all stimuli.');

pairedDifference = nan(80,2);
pairedGroup = nan(80,2);
for quartet = 1:80
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Quartet %d is not a two-by-two foreground/background crossing.', ...
        quartet);
    for front = 1:2
        jungle = stimuli(2*front-1);
        city = jungle+1;
        assert(group(jungle)==group(city), ...
            'Quartet %d changes animal or cue with background.',quartet);
        pairedDifference(quartet,front) = 100*( ...
            accuracyByStimulus(city)-accuracyByStimulus(jungle));
        pairedGroup(quartet,front) = group(jungle);
    end
end

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
animal = ["Monkey";"Monkey";"Crocodile";"Crocodile"];
cue = [1;2;1;2];
nQuartets = nan(4,1);
nStimuli = nan(4,1);
nTrials = nan(4,1);
nCorrect = nan(4,1);
accuracyPct = nan(4,1);
ciLowPct = nan(4,1);
ciHighPct = nan(4,1);
backgroundTrials = nan(4,2);
backgroundCorrect = nan(4,2);
backgroundAccuracyPct = nan(4,2);
pairedDifferencePct = nan(4,1);
pairedDifferenceCILow = nan(4,1);
pairedDifferenceCIHigh = nan(4,1);
pairedP = nan(4,1);
for g = 1:4
    use = group==g;
    quartetIds = unique(ceil(find(use)/4));
    nQuartets(g) = numel(quartetIds);
    nStimuli(g) = nnz(use);
    nCorrect(g) = sum(correctByStimulus(use));
    nTrials(g) = sum(trialsByStimulus(use));
    accuracyPct(g) = 100*nCorrect(g)/nTrials(g);
    bootstrapAccuracy = nan(opt.BootstrapSamples,1);
    for b = 1:opt.BootstrapSamples
        draw = quartetIds(randi(numel(quartetIds),numel(quartetIds),1));
        ids = reshape(4*(draw-1)+(1:4),[],1);
        ids = ids(group(ids)==g);
        bootstrapAccuracy(b) = 100*sum(correctByStimulus(ids))/ ...
            sum(trialsByStimulus(ids));
    end
    ci = prctile(bootstrapAccuracy,[2.5 97.5]);
    ciLowPct(g) = ci(1);
    ciHighPct(g) = ci(2);
    for bg = 1:2
        ids = use & background==bg;
        backgroundTrials(g,bg) = sum(trialsByStimulus(ids));
        backgroundCorrect(g,bg) = sum(correctByStimulus(ids));
        backgroundAccuracyPct(g,bg) = 100* ...
            backgroundCorrect(g,bg)/backgroundTrials(g,bg);
    end
    d = pairedDifference(pairedGroup==g);
    assert(numel(d)==nQuartets(g), ...
        'Each animal/cue group must have one background pair per quartet.');
    [pairedDifferencePct(g),ci,pairedP(g)] = ...
        pairedTest(d,opt.BootstrapSamples,opt.PermutationSamples);
    pairedDifferenceCILow(g) = ci(1);
    pairedDifferenceCIHigh(g) = ci(2);
end
assert(sum(nStimuli)==320 && sum(nTrials)==size(trials,1) && ...
    all(nStimuli==2*nQuartets) && ...
    all(nQuartets==[56;24;56;24]), ...
    'Animal/cue totals do not reconstruct the recorded conditions.');
summary = table(animal,cue,nQuartets,nStimuli,nTrials,nCorrect, ...
    accuracyPct,ciLowPct,ciHighPct);
backgroundSummary = table(animal,cue,nQuartets, ...
    backgroundTrials(:,1),backgroundCorrect(:,1), ...
    backgroundAccuracyPct(:,1), ...
    backgroundTrials(:,2),backgroundCorrect(:,2), ...
    backgroundAccuracyPct(:,2),pairedDifferencePct, ...
    pairedDifferenceCILow,pairedDifferenceCIHigh,pairedP, ...
    'VariableNames',{'animal','cue','nQuartets', ...
    'jungleTrials','jungleCorrect','jungleAccuracyPct', ...
    'cityTrials','cityCorrect','cityAccuracyPct', ...
    'meanPairedCityMinusJunglePct', ...
    'pairedCILowPct','pairedCIHighPct','pairedPermutationP'});
pooledDifference = mean(pairedDifference,2);
[pooledMean,pooledCI,pooledP] = pairedTest( ...
    pooledDifference,opt.BootstrapSamples,opt.PermutationSamples);

if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
if ~isfolder(metadataDir)
    mkdir(metadataDir);
end
labels = {'Monkey cue 1','Monkey cue 2', ...
    'Crocodile cue 1','Crocodile cue 2'};
colors = [0.13 0.49 0.68;0.42 0.69 0.80; ...
    0.17 0.48 0.38;0.45 0.69 0.55];
positions = [1 2 4 5];
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1120 680], ...
    'Name','CompBack100 behavioral accuracy');
ax = axes(h);
hold(ax,'on');
for g = 1:4
    bar(ax,positions(g),accuracyPct(g),0.72, ...
        'FaceColor',colors(g,:),'EdgeColor','none');
end
errorbar(ax,positions,accuracyPct, ...
    accuracyPct-ciLowPct,ciHighPct-accuracyPct, ...
    'k','LineStyle','none','LineWidth',1.3,'CapSize',9);
for g = 1:4
    text(ax,positions(g),ciHighPct(g)+1.4, ...
        sprintf('%.1f%%\n%d/%d',accuracyPct(g), ...
        nCorrect(g),nTrials(g)), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom');
end
set(ax,'XTick',positions,'XTickLabel',labels, ...
    'TickDir','out','Box','off');
xlim(ax,[0.3 5.7]);
ylim(ax,[0 112]);
yticks(ax,0:10:100);
ylabel(ax,'Correct completed trials (%)');
title(ax,'CompBack100 | accuracy by foreground animal and cue', ...
    'FontWeight','bold');
grid(ax,'on');
ax.XGrid = 'off';
stem = 'comp_back100_accuracy_by_foreground_animal_and_cue';
accuracyFile = fullfile(figuresDir,[stem '.png']);
print(h,accuracyFile,'-dpng','-r220');
close(h);

h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1240 690], ...
    'Name','CompBack100 background comparison');
ax = axes(h);
hold(ax,'on');
bars = bar(ax,positions,backgroundAccuracyPct, ...
    'grouped','BarWidth',0.8);
bars(1).FaceColor = [0.22 0.55 0.42];
bars(2).FaceColor = [0.29 0.48 0.76];
for g = 1:4
    for bg = 1:2
        xpos = positions(g)+(-1.5+bg)*0.28;
        text(ax,xpos,backgroundAccuracyPct(g,bg)+1.5, ...
            sprintf('%.1f%%',backgroundAccuracyPct(g,bg)), ...
            'HorizontalAlignment','center','FontSize',9);
    end
end
set(ax,'XTick',positions,'XTickLabel',labels, ...
    'TickDir','out','Box','off');
xlim(ax,[0.3 5.7]);
ylim(ax,[0 110]);
yticks(ax,0:10:100);
ylabel(ax,'Correct completed trials (%)');
title(ax,{'CompBack100 | matched jungle and city backgrounds', ...
    sprintf(['City - jungle within quartet: %+.1f pp ' ...
    '(95%% bootstrap CI [%+.1f, %+.1f]); ' ...
    'paired permutation p=%.4g'], ...
    pooledMean,pooledCI(1),pooledCI(2),pooledP)}, ...
    'FontWeight','bold');
legend(ax,bars,{'Jungle','City'},'Location','southwest');
grid(ax,'on');
ax.XGrid = 'off';
stem = 'comp_back100_accuracy_jungle_vs_city';
backgroundFile = fullfile(figuresDir,[stem '.png']);
print(h,backgroundFile,'-dpng','-r220');
close(h);

OUT = struct();
OUT.description = ['Completed-trial accuracy; foreground animal and ' ...
    'cue groups; jungle versus city paired within quartet.'];
OUT.backgroundTest = ['Mean city-minus-jungle stimulus accuracy, ' ...
    'averaged over the two foreground orders within each quartet; ' ...
    'quartet bootstrap CI and paired sign-flip permutation.'];
OUT.options = opt;
OUT.summary = summary;
OUT.backgroundSummary = backgroundSummary;
OUT.pooledBackgroundDifferencePct = pooledMean;
OUT.pooledBackgroundCI = pooledCI;
OUT.pooledBackgroundP = pooledP;
OUT.pairedDifferencePct = pairedDifference;
OUT.correctByStimulus = correctByStimulus;
OUT.incorrectByStimulus = incorrectByStimulus;
OUT.accuracyFile = accuracyFile;
OUT.backgroundFile = backgroundFile;
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.resultFile = fullfile(metadataDir, ...
    'comp_back100_behavioral_accuracy.mat');
save(OUT.resultFile,'OUT','-v7.3');
writetable(summary,fullfile(metadataDir, ...
    'comp_back100_behavioral_accuracy_by_cue.csv'));
writetable(backgroundSummary,fullfile(metadataDir, ...
    'comp_back100_behavioral_accuracy_by_background.csv'));
disp(summary);
disp(backgroundSummary);
fprintf('Pooled city-jungle: %+.3f pp, CI [%+.3f,%+.3f], p=%.6g\n', ...
    pooledMean,pooledCI(1),pooledCI(2),pooledP);
end

function [effect,ci,pValue] = pairedTest( ...
        difference,nBootstrap,nPermutation)
difference = difference(:);
n = numel(difference);
assert(n>0 && all(isfinite(difference)), ...
    'Paired background differences must be finite.');
effect = mean(difference);
boot = nan(nBootstrap,1);
for b = 1:nBootstrap
    boot(b) = mean(difference(randi(n,n,1)));
end
ci = prctile(boot,[2.5 97.5]);
signs = 2*(rand(n,nPermutation)>=0.5)-1;
null = mean(difference.*signs,1);
pValue = (1+nnz(abs(null)>=abs(effect)))/(nPermutation+1);
end
