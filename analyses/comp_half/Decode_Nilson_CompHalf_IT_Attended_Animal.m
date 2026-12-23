function OUT = Decode_Nilson_CompHalf_IT_Attended_Animal(varargin)
% Compare IT attended-foreground identity codes for intact and chimera pairs.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITDecode'));
addParameter(p,'SNRThreshold',0.7);
addParameter(p,'NumFolds',5);
addParameter(p,'BinWidthMs',25);
addParameter(p,'BootstrapSamples',3000);
addParameter(p,'RandomSeed',261003);
parse(p,varargin{:});
opt = p.Results;
assert(opt.NumFolds==5 && opt.BinWidthMs==25 && ...
    opt.SNRThreshold==0.7 && opt.BootstrapSamples>=100);
selectionFile = fullfile(char(opt.InputRoot),'metadata', ...
    'comp_half_visual_responsiveness_object_windows_N.mat');
attentionFile = fullfile(char(opt.InputRoot),'metadata', ...
    'comp_half_attention_index_histograms_V1_V4_IT_300_500ms.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
assert(all(cellfun(@isfile,{selectionFile,attentionFile,trialFile})), ...
    'Required Nilson input is missing.');
S = load(selectionFile,'OUT'); selection = S.OUT.siteTable;
A = load(attentionFile,'OUT'); eligible = A.OUT.eligibleQuartets(:);
sites = double(selection.site(selection.area=="IT" & ...
    isfinite(selection.itQuartetMax) & ...
    selection.itQuartetMax>opt.SNRThreshold & ...
    isfinite(selection.muSpont) & ...
    isfinite(selection.sdSpont) & selection.sdSpont>0));
assert(numel(sites)==95 && all(sites>=769) && all(sites<=1024) && ...
    numel(eligible)==145,'IT selection or quartet rule changed.');
m = matfile(trialFile);
info = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nAllTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && nTimes==700 && ...
    isequal(timeMs,-200:499) && ...
    isequal(size(info),[nAllTrials 12]));
allQuartet = ceil(info(:,1)/4);
use = info(:,10)==1 & ismember(allQuartet,eligible);
trials = find(use);
stimulus = info(trials,1);
quartet = allQuartet(trials);
kind = info(trials,9); % 0 intact, 1 chimera.
frontClass = info(trials,5);
swapped = info(trials,4)==1;
frontClass(swapped) = 3-frontClass(swapped);
label = frontClass==2; % Monkey or moncodile attended.
assert(all(ismember(kind,[0 1])) && ...
    all(ismember(frontClass,[1 2])));
quartetKind = nan(149,1);
for q = eligible.'
    rows = quartet==q;
    ids = unique(stimulus(rows));
    assert(isequal(ids(:),4*(q-1)+(1:4).') && ...
        all(accumarray(stimulus(rows)-4*(q-1),1,[4 1])>=2) && ...
        numel(unique(kind(rows)))==1 && ...
        all(ismember(unique(frontClass(rows)),[1 2])) && ...
        numel(unique(frontClass(rows)))==2);
    quartetKind(q) = kind(find(rows,1));
end
assert(nnz(quartetKind(eligible)==0)==78 && ...
    nnz(quartetKind(eligible)==1)==67);

outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
binTime = mean(reshape(timeMs,opt.BinWidthMs,[]),1);
nBins = numel(binTime);
lateBins = binTime>=300 & binTime<500;
assert(nBins==28 && nnz(lateBins)==8);
cacheFile = fullfile(metadataDir, ...
    'nilson_comp_half_IT_95sites_trial_response_25ms.mat');
if isfile(cacheFile)
    C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
    assert(isequal(C.savedSites,sites) && ...
        isequal(C.savedTrials,trials) && ...
        isequal(C.savedTime,binTime), ...
        'Existing binned IT response cache is incompatible.');
    binned = C.binned;
else
    binned = zeros(numel(trials),numel(sites),nBins,'single');
    for s = 1:numel(sites)
        raw = double(squeeze(m.ALLMUA(sites(s),:,:)));
        assert(isequal(size(raw),[nAllTrials nTimes]));
        raw = (raw(trials,:)-selection.muSpont(sites(s)))/ ...
            selection.sdSpont(sites(s));
        average = mean(reshape(raw,numel(trials), ...
            opt.BinWidthMs,nBins),2,'omitnan');
        binned(:,s,:) = single(reshape(average,numel(trials),1,nBins));
        if mod(s,10)==0 || s==numel(sites)
            fprintf('Nilson IT: read %d/%d sites.\n',s,numel(sites));
        end
    end
    savedSites = sites; savedTrials = trials; savedTime = binTime;
    save(cacheFile,'binned','savedSites','savedTrials', ...
        'savedTime','-v7.3');
end
assert(isequal(size(binned),[numel(trials) numel(sites) nBins]) && ...
    all(isfinite(binned(:))));
lateResponse = double(mean(binned(:,:,lateBins),3));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldByQuartet = zeros(149,1);
for type = 0:1
    q = eligible(quartetKind(eligible)==type);
    q = q(randperm(numel(q)));
    foldByQuartet(q) = mod((0:numel(q)-1).',opt.NumFolds)+1;
end
fold = foldByQuartet(quartet);
assert(all(fold>=1 & fold<=opt.NumFolds));

scoreLate = nan(numel(trials),4);
scoreTime = nan(numel(trials),nBins,4);
fitAccuracy = nan(2,opt.NumFolds);
models = cell(2,opt.NumFolds);
matchedTrainQuartets = 53;
for type = 0:1
    for f = 1:opt.NumFolds
        available = eligible(quartetKind(eligible)==type & ...
            foldByQuartet(eligible)~=f);
        assert(numel(available)>=matchedTrainQuartets);
        selectedTrainQuartets = available(randperm( ...
            numel(available),matchedTrainQuartets));
        train = kind==type & ismember(quartet,selectedTrainQuartets);
        test = kind==type & fold==f;
        model = fitDecoder(lateResponse(train,:),label(train), ...
            stimulus(train));
        model.trainingQuartets = selectedTrainQuartets;
        column = type+1;
        scoreLate(test,column) = evaluate(model,lateResponse(test,:));
        scoreTime(test,:,column) = ...
            evaluateTime(model,binned(test,:,:));
        fitAccuracy(column,f) = mean((scoreLate(test,column)>0)== ...
            label(test));
        models{column,f} = model;
        fprintf('%s fold %d: ridge lambda %.3g; raw accuracy %.1f%%.\n', ...
            typeName(type),f,model.lambda,100*fitAccuracy(column,f));
    end
end
for sourceType = 0:1
    available = eligible(quartetKind(eligible)==sourceType);
    selectedTrainQuartets = available(randperm(numel(available),67));
    train = kind==sourceType & ismember(quartet,selectedTrainQuartets);
    test = kind~=sourceType;
    model = fitDecoder(lateResponse(train,:),label(train), ...
        stimulus(train));
    model.trainingQuartets = selectedTrainQuartets;
    column = sourceType+3;
    scoreLate(test,column) = evaluate(model,lateResponse(test,:));
    scoreTime(test,:,column) = ...
        evaluateTime(model,binned(test,:,:));
    models{column,1} = model;
    fprintf('%s transfer: ridge lambda %.3g.\n', ...
        typeName(sourceType),model.lambda);
end

testType = [0;1;1;0];
names = ["intact within";"chimera within"; ...
    "intact to chimera";"chimera to intact"];
quartetAccuracy = nan(149,4);
quartetTime = nan(149,nBins,4);
summaryRows = cell(4,1);
timeRows = cell(4,1);
for c = 1:4
    testQuartets = eligible(quartetKind(eligible)==testType(c));
    for q = testQuartets.'
        indices = find(quartet==q);
        accuracyByStim = nan(4,1);
        accuracyTimeByStim = nan(4,nBins);
        for j = 1:4
            these = indices(stimulus(indices)==4*(q-1)+j);
            accuracyByStim(j) = mean((scoreLate(these,c)>0)== ...
                label(these));
            accuracyTimeByStim(j,:) = mean( ...
                (scoreTime(these,:,c)>0)==label(these),1);
        end
        quartetAccuracy(q,c) = mean(accuracyByStim);
        quartetTime(q,:,c) = mean(accuracyTimeByStim,1);
    end
    values = quartetAccuracy(testQuartets,c);
    curves = quartetTime(testQuartets,:,c);
    assert(all(isfinite(values)) && all(isfinite(curves(:))));
    boot = nan(opt.BootstrapSamples,1);
    bootTime = nan(opt.BootstrapSamples,nBins);
    for b = 1:opt.BootstrapSamples
        draw = randi(numel(testQuartets),numel(testQuartets),1);
        boot(b) = mean(values(draw));
        bootTime(b,:) = mean(curves(draw,:),1);
    end
    ci = prctile(boot,[2.5 97.5]);
    timeCi = prctile(bootTime,[2.5 97.5],1);
    preAccuracy = mean(curves(:,binTime<0),'all');
    earlyAccuracy = mean(curves(:,binTime>=0 & binTime<200),'all');
    summaryRows{c} = table(names(c),numel(testQuartets), ...
        nnz(kind==testType(c)),numel(sites),mean(values),ci(1),ci(2), ...
        preAccuracy,earlyAccuracy, ...
        'VariableNames',{'comparison','nQuartets','nTrials', ...
        'nITSites','accuracy','ciLow','ciHigh', ...
        'preAccuracy','earlyAccuracy'});
    timeRows{c} = table(repmat(names(c),nBins,1),binTime(:), ...
        mean(curves,1).',timeCi(1,:).',timeCi(2,:).', ...
        'VariableNames',{'comparison','timeMs','accuracy', ...
        'ciLow','ciHigh'});
end
summary = vertcat(summaryRows{:});
timeSummary = vertcat(timeRows{:});
intact = quartetAccuracy(eligible(quartetKind(eligible)==0),1);
chimera = quartetAccuracy(eligible(quartetKind(eligible)==1),2);
comparisonBoot = nan(opt.BootstrapSamples,1);
for b = 1:opt.BootstrapSamples
    comparisonBoot(b) = mean(intact(randi(numel(intact), ...
        numel(intact),1)))-mean(chimera(randi(numel(chimera), ...
        numel(chimera),1)));
end
differenceCi = prctile(comparisonBoot,[2.5 97.5]);
comparison = table(mean(intact)-mean(chimera),differenceCi(1), ...
    differenceCi(2),'VariableNames', ...
    {'intactMinusChimera','ciLow','ciHigh'});
stem = 'nilson_comp_half_IT_attended_animal_decode';
summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
timeFile = fullfile(metadataDir,[stem '_timecourse.csv']);
comparisonFile = fullfile(metadataDir,[stem '_intact_vs_chimera.csv']);
figureFile = fullfile(figureDir,[stem '_accuracy.png']);
timeFigureFile = fullfile(figureDir,[stem '_timecourse.png']);
writetable(summary,summaryFile);
writetable(timeSummary,timeFile);
writetable(comparison,comparisonFile);
plotAccuracy(summary,figureFile);
plotTimecourses(timeSummary,timeFigureFile);
OUT = struct('summary',summary,'timeSummary',timeSummary, ...
    'comparison',comparison, ...
    'sites',sites,'eligibleQuartets',eligible, ...
    'foldByQuartet',foldByQuartet,'fitAccuracy',fitAccuracy, ...
    'models',{models},'quartetAccuracy',quartetAccuracy, ...
    'quartetTime',quartetTime,'options',opt, ...
    'sourceSelectionFile',selectionFile,'sourceTrialFile',trialFile, ...
    'trialResponseCache',cacheFile,'summaryFile',summaryFile, ...
    'timeFile',timeFile,'comparisonFile',comparisonFile, ...
    'figureFile',figureFile, ...
    'timeFigureFile',timeFigureFile, ...
    'caveat',['Attended foreground identity is confounded with ' ...
    'visibility/occlusion at the overlap. The 95-site inclusion ' ...
    'was computed on the full data and is exploratory. ' ...
    'Within-pair ridge models use 53 training quartets per fold ' ...
    'in both stimulus types; transfer models use 67. ' ...
    'Penalty is chosen by three-fold quartet-grouped training CV.']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
disp(comparison);
end

function model = fitDecoder(X,y,stimulus)
quartets = unique(ceil(stimulus/4));
quartets = quartets(randperm(numel(quartets)));
foldByQuartet = zeros(149,1);
foldByQuartet(quartets) = mod((0:numel(quartets)-1).',3)+1;
fold = foldByQuartet(ceil(stimulus/4));
lambdaGrid = [0.001 0.01 0.1 1 10];
validation = nan(3,numel(lambdaGrid));
for f = 1:3
    train = fold~=f;
    test = fold==f;
    for k = 1:numel(lambdaGrid)
        trialModel = trainRidge(X(train,:),y(train), ...
            stimulus(train),lambdaGrid(k));
        predicted = evaluate(trialModel,X(test,:))>0;
        testStimulus = unique(stimulus(test));
        stimulusAccuracy = nan(numel(testStimulus),1);
        for j = 1:numel(testStimulus)
            rows = test & stimulus==testStimulus(j);
            stimulusAccuracy(j) = mean(predicted(rows(test))==y(rows));
        end
        validation(f,k) = mean(stimulusAccuracy);
    end
end
meanValidation = mean(validation,1);
chosen = find(meanValidation==max(meanValidation),1,'last');
model = trainRidge(X,y,stimulus,lambdaGrid(chosen));
model.validationAccuracy = meanValidation(chosen);
end

function model = trainRidge(X,y,stimulus,lambda)
counts = accumarray(stimulus,1,[596 1]);
w = 1./counts(stimulus);
w = w/sum(w);
center = sum(X.*w,1);
scale = sqrt(sum(((X-center).^2).*w,1));
scale(scale<1e-8) = 1;
Z = (X-center)./scale;
signedLabel = 2*double(y)-1;
intercept = sum(signedLabel.*w);
weightedZ = Z.*sqrt(w);
weightedY = (signedLabel-intercept).*sqrt(w);
beta = (weightedZ.'*weightedZ+lambda*eye(size(Z,2))) \ ...
    (weightedZ.'*weightedY);
model = struct('center',center,'scale',scale, ...
    'beta',beta,'intercept',intercept,'lambda',lambda);
end

function score = evaluate(model,X)
score = ((X-model.center)./model.scale)*model.beta+ ...
    model.intercept;
end

function score = evaluateTime(model,X)
[nTrials,~,nBins] = size(X);
score = nan(nTrials,nBins);
for b = 1:nBins
    score(:,b) = evaluate(model,double(X(:,:,b)));
end
end

function name = typeName(type)
name = 'intact';
if type==1; name = 'chimera'; end
end

function plotAccuracy(S,figureFile)
h = figure('Color','w','Visible','off','Position',[60 60 1050 600]);
ax = axes(h);
colors = [0.18 0.47 0.69;0.85 0.42 0.20; ...
    0.27 0.62 0.48;0.60 0.43 0.66];
bars = bar(ax,1:4,S.accuracy,0.67,'FaceColor','flat');
bars.CData = colors;
hold(ax,'on');
errorbar(ax,1:4,S.accuracy,S.accuracy-S.ciLow, ...
    S.ciHigh-S.accuracy,'k.','LineWidth',1.5,'CapSize',10);
yline(ax,0.5,':','Chance');
ylim(ax,[0 1]); xticks(ax,1:4);
xticklabels(ax,{'Intact within','Chimera within', ...
    'Intact -> chimera','Chimera -> intact'});
ylabel(ax,'Quartet-balanced accuracy');
title(ax,{'Nilson CompHalf | IT attended-foreground identity', ...
    '95 sites; 300-500 ms; 95% quartet-bootstrap intervals'});
grid(ax,'on'); box(ax,'off');
print(h,figureFile,'-dpng','-r200'); close(h);
end

function plotTimecourses(T,figureFile)
h = figure('Color','w','Visible','off','Position',[60 60 1300 590]);
layout = tiledlayout(h,1,2,'Padding','compact','TileSpacing','compact');
names = ["intact within" "chimera within" ...
    "intact to chimera" "chimera to intact"];
labels = {'Intact','Chimera','Intact -> chimera', ...
    'Chimera -> intact'};
colors = [0.18 0.47 0.69;0.85 0.42 0.20; ...
    0.27 0.62 0.48;0.60 0.43 0.66];
for panel = 1:2
    ax = nexttile(layout,panel);
    hold(ax,'on');
    for k = (2*panel-1):(2*panel)
        rows = T.comparison==names(k);
        fill(ax,[T.timeMs(rows);flipud(T.timeMs(rows))], ...
            [T.ciLow(rows);flipud(T.ciHigh(rows))],colors(k,:), ...
            'FaceAlpha',0.14,'EdgeColor','none', ...
            'HandleVisibility','off');
        plot(ax,T.timeMs(rows),T.accuracy(rows), ...
            'Color',colors(k,:),'LineWidth',2.4, ...
            'DisplayName',labels{k});
    end
    yline(ax,0.5,':','HandleVisibility','off');
    xline(ax,0,':','HandleVisibility','off');
    xlim(ax,[-200 500]); ylim(ax,[0 1]);
    xlabel(ax,'Time from stimulus onset (ms)');
    ylabel(ax,'Quartet-balanced accuracy');
    grid(ax,'on'); box(ax,'off');
    legend(ax,'Location','northwest');
    if panel==1
        title(ax,'Held-out quartets');
    else
        title(ax,'Cross-pair transfer');
    end
end
title(layout,{'Nilson CompHalf | IT attended-foreground identity', ...
    'Fixed 300-500 ms decoder weights applied to 25 ms bins'});
print(h,figureFile,'-dpng','-r200'); close(h);
end
