function OUT = Transfer_Nilson_CompHalf_IT_Factorial_Parts_To_CompBack100(varargin)
% Apply frozen attended-front/back CompHalf decoders to matched CompBack100.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompBack100ITParts'));
addParameter(p,'BootstrapSamples',500);
addParameter(p,'RandomSeed',261014);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

decoderFile = fullfile(repoRoot,'results','NilsonCompHalfITParts', ...
    'metadata','nilson_comp_half_IT_attended_parts_factorial.mat');
selectionFile = fullfile(cfg.resultsRoot,'CompHalf','metadata', ...
    'comp_half_visual_responsiveness_object_windows_N.mat');
rfFile = fullfile(cfg.resultsRoot,'CompBack100','metadata', ...
    'comp_back100_rf_visible_object_N.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
assert(all(cellfun(@isfile,{decoderFile,selectionFile,rfFile, ...
    sessionFile,trialFile})),'A required input is missing.');
S = load(decoderFile,'OUT'); D = S.OUT;
S = load(selectionFile,'OUT'); selection = S.OUT.siteTable;
S = load(rfFile,'OUT'); RF = S.OUT;
S = load(sessionFile,'ALLMAT'); conditions = double(S.ALLMAT);
sites = double(D.sites(:));
assert(numel(sites)==95 && isequal(double(selection.site(sites)),sites) && ...
    all(selection.area(sites)=="IT") && ...
    isequal(size(RF.cueIndex),[80 2]) && ...
    isequal(size(conditions),[320 8]) && ...
    numel(D.fullModels)==2);
mu = double(selection.muSpont(sites));
sd = double(selection.sdSpont(sites));
assert(all(isfinite(mu)) && all(isfinite(sd) & sd>0));

% Class 1 is crocodile, class 2 is monkey. The same canonical cue indices
% and channel IDs are used in the two Nilson sessions.
cuePart = 1+(RF.cueIndex~=[2 1]);
cuePair = pairType(cuePart);
matched = find(ismember(cuePair,[1 2]));
assert(numel(matched)==48 && nnz(cuePair(matched)==1)==24 && ...
    nnz(cuePair(matched)==2)==24);
for q = matched.'
    rows = conditions(4*(q-1)+(1:4),:);
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        RF.cueIndex(q,rows(1,5))==rows(1,7));
end

M = matfile(trialFile);
trialInfo = double(M.ALLMAT);
timeBase = double(M.tb(1,:));
[nSites,nAllTrials,nTimes] = size(M,'ALLMUA');
assert(nSites==1024 && nTimes==700 && ...
    isequal(timeBase,-200:499) && ...
    size(trialInfo,1)==nAllTrials && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9));
stimulusAll = trialInfo(:,1);
correct = trialInfo(:,9)==1;
counts = accumarray(stimulusAll(correct),1,[320 1]);
eligible = find(all(reshape(counts,4,[]).'>=2,2));
assert(numel(eligible)==80 && all(ismember(matched,eligible)));
use = correct & ismember(ceil(stimulusAll/4),matched);
trialIds = find(use);
stimulus = stimulusAll(use);
quartet = ceil(stimulus/4);
foreground = conditions(stimulus,5);
foreground(conditions(stimulus,4)==1) = ...
    3-foreground(conditions(stimulus,4)==1);
label = foreground==2;
timeMs = mean(reshape(timeBase,25,[]),1);
assert(isequal(timeMs,double(D.timeMs)) && numel(timeMs)==28);

bins = zeros(numel(trialIds),numel(sites),numel(timeMs),'single');
for s = 1:numel(sites)
    raw = double(squeeze(M.ALLMUA(sites(s),:,:)));
    assert(isequal(size(raw),[nAllTrials nTimes]));
    raw = (raw(trialIds,:)-mu(s))/sd(s);
    average = mean(reshape(raw,numel(trialIds),25,[]),2,'omitnan');
    bins(:,s,:) = single(reshape(average,numel(trialIds),1,[]));
    if mod(s,20)==0 || s==numel(sites)
        fprintf('Factorial transfer: read %d/%d IT sites.\n', ...
            s,numel(sites));
    end
end
assert(all(isfinite(bins(:))));
for q = matched.'
    rows = quartet==q;
    base = zeros(1,numel(sites),numel(timeMs),'single');
    for j = 1:4
        base = base+mean(bins(rows & ...
            stimulus==4*(q-1)+j,:,:),1)/4;
    end
    bins(rows,:,:) = bins(rows,:,:)-base;
end

late = timeMs>=300 & timeMs<500;
X = double(mean(bins(:,:,late),3));
scores = nan(numel(trialIds),numel(timeMs),2,'single');
lateScores = nan(numel(trialIds),2);
for decoder = 1:2
    model = D.fullModels{decoder};
    assert(numel(model.beta)==numel(sites) && ...
        numel(model.trainingQuartets)==145);
    lateScores(:,decoder) = evaluate(model,X);
    for b = 1:numel(timeMs)
        scores(:,b,decoder) = single(evaluate(model, ...
            double(bins(:,:,b))));
    end
end
qEvidence = nan(80,numel(timeMs),2);
qAccuracy = nan(80,2);
qPreAccuracy = nan(80,2);
for q = matched.'
    cueDecoder = 1+double(cuePair(q)==2);
    targetDecoder = 3-cueDecoder;
    for side = 1:2
        if side==1; decoder = cueDecoder;
        else; decoder = targetDecoder; end
        byStimulus = nan(4,numel(timeMs));
        lateAcc = nan(4,1);
        preAcc = nan(4,1);
        for j = 1:4
            rows = stimulus==4*(q-1)+j;
            assert(nnz(rows)>=2 && numel(unique(label(rows)))==1);
            signLabel = 2*double(label(rows))-1;
            byStimulus(j,:) = mean(double(scores(rows,:,decoder)).* ...
                signLabel,1);
            lateAcc(j) = mean((lateScores(rows,decoder)>0)==label(rows));
            pre = mean(double(scores(rows,timeMs<0,decoder)),2);
            preAcc(j) = mean((pre>0)==label(rows));
        end
        qEvidence(q,:,side) = mean(byStimulus,1);
        qAccuracy(q,side) = mean(lateAcc);
        qPreAccuracy(q,side) = mean(preAcc);
    end
end
assert(all(isfinite(qEvidence(matched,:,:)),'all'));

groups = {matched,matched(cuePair(matched)==1), ...
    matched(cuePair(matched)==2)};
names = ["all matched";"front at cue";"back at cue"];
rawTraces = cell(3,1);
normTraces = cell(3,1);
fitCurves = cell(3,1);
bootResults = cell(3,1);
fitStatus = strings(3,1);
cueT50 = nan(3,1); targetT50 = nan(3,1);
delta = nan(3,1); ciLow = nan(3,1); ciHigh = nan(3,1);
pTwoSided = nan(3,1); validBootstraps = zeros(3,1);
cuePlateau = nan(3,1); targetPlateau = nan(3,1);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
for g = 1:3
    qs = groups{g};
    curve = squeeze(mean(qEvidence(qs,:,:),1));
    rawTraces{g} = curve;
    baseline = mean(curve(timeMs<0,:),1);
    plateau = mean(curve(timeMs>=350 & timeMs<450,:),1)-baseline;
    cuePlateau(g) = plateau(1);
    targetPlateau(g) = plateau(2);
    if any(plateau<=0.01)
        fitStatus(g) = "not estimable: cue or target evidence does not rise";
        continue;
    end
    normTraces{g} = (curve-baseline)./plateau;
    fit = fitPair(normTraces{g},timeMs);
    if fit.exitflag<=0 || any(~isfinite(fit.summary.t50))
        fitStatus(g) = "not estimable: sigmoid fit failed";
        continue;
    end
    fitStatus(g) = "fit";
    fitCurves{g} = fit.yFit;
    cueT50(g) = fit.summary.t50(1);
    targetT50(g) = fit.summary.t50(2);
    delta(g) = targetT50(g)-cueT50(g);
    bootstrap = nan(opt.BootstrapSamples,3);
    for b = 1:opt.BootstrapSamples
        sampleQ = qs(randi(numel(qs),numel(qs),1));
        sample = squeeze(mean(qEvidence(sampleQ,:,:),1));
        sample = sample-mean(sample(timeMs<0,:),1);
        samplePlateau = mean(sample(timeMs>=350 & timeMs<450,:),1);
        if any(samplePlateau<=0.01)
            continue;
        end
        try
            bootFit = fitPair(sample./samplePlateau,timeMs);
            if bootFit.exitflag>0 && all(isfinite(bootFit.summary.t50))
                pair = bootFit.summary.t50;
                bootstrap(b,:) = [pair(1) pair(2) pair(2)-pair(1)];
            end
        catch
            % Failed fits remain NaN and count against fit stability.
        end
    end
    bootResults{g} = bootstrap;
    valid = all(isfinite(bootstrap),2);
    validBootstraps(g) = nnz(valid);
    if nnz(valid)<0.8*opt.BootstrapSamples
        fitStatus(g) = "unstable: fewer than 80% valid bootstrap fits";
        cueT50(g) = NaN;
        targetT50(g) = NaN;
        delta(g) = NaN;
        continue;
    end
    ci = prctile(bootstrap(valid,3),[2.5 97.5]);
    ciLow(g) = ci(1); ciHigh(g) = ci(2);
    pTwoSided(g) = min(1,2*min( ...
        (nnz(bootstrap(valid,3)>=0)+1)/(nnz(valid)+1), ...
        (nnz(bootstrap(valid,3)<=0)+1)/(nnz(valid)+1)));
end
lateCue = cellfun(@(q) mean(qAccuracy(q,1)),groups).';
lateTarget = cellfun(@(q) mean(qAccuracy(q,2)),groups).';
preCue = cellfun(@(q) mean(qPreAccuracy(q,1)),groups).';
preTarget = cellfun(@(q) mean(qPreAccuracy(q,2)),groups).';
summary = table(names,cellfun(@numel,groups).', ...
    lateCue,lateTarget,preCue,preTarget,fitStatus, ...
    cuePlateau,targetPlateau,cueT50,targetT50,delta, ...
    ciLow,ciHigh,pTwoSided,validBootstraps, ...
    'VariableNames',{'quartetSet','nQuartets', ...
    'cueLateAccuracy','targetLateAccuracy', ...
    'cuePreAccuracy','targetPreAccuracy','fitStatus', ...
    'cueLateEvidence','targetLateEvidence', ...
    'cueT50Ms','targetT50Ms','targetMinusCueMs', ...
    'differenceCiLow','differenceCiHigh', ...
    'bootstrapP','validBootstraps'});
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'nilson_comp_back100_IT_factorial_parts_transfer';
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
figureFile = fullfile(figureDir,[stem '.png']);
plotResults(timeMs,rawTraces,summary,figureFile);
OUT = struct('summary',summary,'qEvidence',qEvidence, ...
    'qAccuracy',qAccuracy,'qPreAccuracy',qPreAccuracy, ...
    'matchedQuartets',matched,'cuePair',cuePair,'timeMs',timeMs, ...
    'rawTraces',{rawTraces},'normalizedTraces',{normTraces}, ...
    'fitCurves',{fitCurves},'bootstrap',{bootResults}, ...
    'sites',sites,'trialIds',trialIds,'sourceDecoder',decoderFile, ...
    'sourceSession',sessionFile,'sourceTrials',trialFile, ...
    'figureFile',figureFile,'options',opt, ...
    'method',['Frozen full-data CompHalf attended-front/back ridge decoders ' ...
    'on the same 95 IT channel IDs. CompHalf spontaneous normalization ' ...
    'followed by within-quartet centering. Correct trials, four stimuli ' ...
    'and quartets equally weighted. Only 48 matched CompBack100 quartets. ' ...
    'Separate pre-stimulus subtraction and 350-450 ms normalization; ' ...
    'shared-tau sigmoid fit 80-450 ms where both evidence plateaus rise; ' ...
    'paired quartet bootstrap. No CompBack100 decoder fitting.']);
save(fullfile(metadataDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
end

function pair = pairType(parts)
pair = zeros(size(parts,1),1);
pair(parts(:,1)==1 & parts(:,2)==1) = 1;
pair(parts(:,1)==2 & parts(:,2)==2) = 2;
pair(parts(:,1)==2 & parts(:,2)==1) = 3;
pair(parts(:,1)==1 & parts(:,2)==2) = 4;
assert(all(pair>0));
end

function score = evaluate(model,X)
score = ((X-model.center)./model.scale)*model.beta+model.intercept;
end

function fit = fitPair(curve,timeMs)
G = struct('groupMeanSigned',curve.', ...
    'timeWindows',[timeMs(:)-12.5 timeMs(:)+12.5]);
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',80,'fitEndMs',450,'smoothW',3, ...
    'plotMode','none','verbose',false);
end

function plotResults(timeMs,raw,summary,path)
fig = figure('Color','w','Visible','off', ...
    'Position',[100 100 1500 480]);
colors = [0.18 0.42 0.78;0.83 0.29 0.18];
for g = 1:3
    subplot(1,3,g); hold on;
    for side = 1:2
        plot(timeMs,raw{g}(:,side),'-', ...
            'Color',colors(side,:),'LineWidth',2);
    end
    xline(0,':'); yline(0,':');
    xlim([-200 500]); ylim([-0.45 1.05]);
    grid on;
    xlabel('Time from stimulus onset (ms)');
    ylabel('Signed decoder evidence');
    title(sprintf('%s | N=%d | cue %.0f%%, target %.0f%%', ...
        char(summary.quartetSet(g)),summary.nQuartets(g), ...
        100*summary.cueLateAccuracy(g), ...
        100*summary.targetLateAccuracy(g)));
    if g==1; legend('cue','target','Location','northwest'); end
end
saveas(fig,path); close(fig);
end
