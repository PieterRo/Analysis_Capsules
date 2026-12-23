function OUT = Decode_Nilson_CompHalf_IT_Cue_Target_Combined(varargin)
% Decode the species of the cue/target half from global and local IT activity.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'SplitFraction',0.5);
addParameter(p,'BootstrapSamples',1000);
addParameter(p,'RandomSeed',261005);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

cacheFile = fullfile(repoRoot,'results','NilsonCompHalfITDecode', ...
    'metadata','nilson_comp_half_IT_95sites_trial_response_25ms.mat');
assert(isfile(cacheFile),'Run Decode_Nilson_CompHalf_IT_Attended_Animal first.');
C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
globalBins = C.binned;
globalSites = double(C.savedSites(:));
trials = double(C.savedTrials(:));
timeMs = double(C.savedTime(:).');
assert(numel(globalSites)==95 && isequal(timeMs,-188:25:487));

M = Build_CompHalf_IT_Cue_Target_RF_Masks( ...
    'SplitFraction',opt.SplitFraction,'OutputRoot',opt.OutputRoot);
localSites = M.sites(M.valid);
selectionFile = fullfile(cfg.resultsRoot,'CompHalf','metadata', ...
    'comp_half_visual_responsiveness_object_windows_N.mat');
S = load(selectionFile,'OUT');
siteTable = S.OUT.siteTable;
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
rawFile = matfile(trialFile);
info = double(rawFile.ALLMAT);
info = info(trials,:);
stimulus = info(:,1);
quartet = ceil(stimulus/4);
kind = info(:,9);
foreground = info(:,5);
flipped = info(:,4)==1;
foreground(flipped) = 3-foreground(flipped);
headClass = foreground;
rearClass = foreground;
rearClass(kind==1) = 3-foreground(kind==1);
headCue = [2 1;1 2];
atHead = M.cueIndex(sub2ind(size(M.cueIndex),quartet,foreground)) == ...
    headCue(sub2ind(size(headCue),kind+1,foreground));
cueClass = rearClass;
cueClass(atHead) = headClass(atHead);
targetClass = headClass;
targetClass(atHead) = rearClass(atHead);
label = [cueClass==2 targetClass==2]; % 2 is monkey-derived.
assert(all(info(:,10)==1) && all(ismember(kind,[0 1])) && ...
    numel(unique(quartet))==145 && numel(trials)==3430);
informative = false(149,1);
for q = unique(quartet).'
    informative(q) = numel(unique(label(quartet==q,1)))==2 && ...
        numel(unique(label(quartet==q,2)))==2;
end
assert(nnz(informative)==108);
keep = informative(quartet);
trials = trials(keep);
globalBins = globalBins(keep,:,:);
stimulus = stimulus(keep);
quartet = quartet(keep);
kind = kind(keep);
label = label(keep,:);

localBins = zeros(numel(trials),numel(localSites),numel(timeMs),'single');
for j = 1:numel(localSites)
    site = localSites(j);
    ix = find(globalSites==site,1);
    if ~isempty(ix)
        localBins(:,j,:) = globalBins(:,ix,:);
    else
        activity = double(squeeze(rawFile.ALLMUA(site,:,:)));
        activity = (activity(trials,:)-siteTable.muSpont(site)) / ...
            siteTable.sdSpont(site);
        assert(all(isfinite(activity(:))));
        localBins(:,j,:) = single(reshape(mean(reshape(activity, ...
            numel(trials),25,numel(timeMs)),2), ...
            numel(trials),1,numel(timeMs)));
    end
end
assert(all(isfinite(localBins(:))) && numel(localSites)==141);

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldByQuartet = zeros(149,1);
for k = 0:1
    q = unique(quartet(kind==k));
    q = q(randperm(numel(q)));
    foldByQuartet(q) = mod((0:numel(q)-1).',5)+1;
end
fold = foldByQuartet(quartet);
late = timeMs>=300 & timeMs<500;
sideNames = {'cue','target'};
modeNames = {'shape','RF','combined'};
lateScores = nan(numel(trials),2,3);
timeScores = nan(numel(trials),numel(timeMs),2,3,'single');
models = cell(2,3,5);
support = zeros(numel(trials),2);
for side = 1:2
    if side==1
        sideMask = M.cueMask;
    else
        sideMask = M.targetMask;
    end
    % The union of both potential animals is fixed within a quartet.
    localMask = squeeze(any(sideMask(M.valid,:,:),3));
    assert(isequal(size(localMask),[numel(localSites) 149]));
    localMask = single(localMask(:,quartet).');
    support(:,side) = sum(localMask,2);
    localPart = localBins.*reshape(localMask, ...
        numel(trials),numel(localSites),1);
    for mode = 1:3
        if mode==1
            bins = globalBins;
        elseif mode==2
            bins = localPart;
        else
            bins = cat(2,globalBins,localPart);
        end
        bins = centerWithinQuartet(bins,quartet,stimulus);
        X = double(mean(bins(:,:,late),3));
        for f = 1:5
            train = fold~=f;
            test = fold==f;
            model = fitDecoder(X(train,:),label(train,side), ...
                stimulus(train),kind(train),quartet(train));
            model.trainQuartets = unique(quartet(train));
            models{side,mode,f} = model;
            lateScores(test,side,mode) = evaluate(model,X(test,:));
            for t = 1:numel(timeMs)
                timeScores(test,t,side,mode) = single(evaluate(model, ...
                    double(bins(test,:,t))));
            end
            fprintf('%s %s fold %d: lambda %.3g, %d held-out quartets.\n', ...
                sideNames{side},modeNames{mode},f,model.lambda, ...
                numel(unique(quartet(test))));
        end
    end
end

qAccuracy = nan(149,2,3);
qTime = nan(149,numel(timeMs),2,3);
for q = unique(quartet).'
    for side = 1:2
        for mode = 1:3
            stimAcc = nan(4,1);
            stimTime = nan(4,numel(timeMs));
            for j = 1:4
                rows = stimulus==4*(q-1)+j;
                stimAcc(j) = mean((lateScores(rows,side,mode)>0)== ...
                    label(rows,side));
                stimTime(j,:) = mean((timeScores(rows,:,side,mode)>0)== ...
                    label(rows,side),1);
            end
            qAccuracy(q,side,mode) = mean(stimAcc);
            qTime(q,:,side,mode) = mean(stimTime,1);
        end
    end
end
qIntact = unique(quartet(kind==0));
qChimera = unique(quartet(kind==1));
summaryRows = cell(18,1);
timeRows = cell(18,1);
row = 0;
for side = 1:2
    for mode = 1:3
        for group = 1:3
            row = row+1;
            if group==1
                qs = qIntact;
                groupName = 'intact';
            elseif group==2
                qs = qChimera;
                groupName = 'chimera';
            else
                qs = [qIntact;qChimera];
                groupName = 'balanced pooled';
            end
            values = qAccuracy(qs,side,mode);
            curves = squeeze(qTime(qs,:,side,mode));
            if group==3
                estimate = mean([mean(qAccuracy(qIntact,side,mode)), ...
                    mean(qAccuracy(qChimera,side,mode))]);
                trace = mean([mean(qTime(qIntact,:,side,mode),1); ...
                    mean(qTime(qChimera,:,side,mode),1)],1);
            else
                estimate = mean(values);
                trace = mean(curves,1);
            end
            boot = nan(opt.BootstrapSamples,1);
            for b = 1:opt.BootstrapSamples
                if group==3
                    a = qIntact(randi(numel(qIntact),numel(qIntact),1));
                    c = qChimera(randi(numel(qChimera),numel(qChimera),1));
                    boot(b) = mean([mean(qAccuracy(a,side,mode)), ...
                        mean(qAccuracy(c,side,mode))]);
                else
                    boot(b) = mean(values(randi(numel(qs),numel(qs),1)));
                end
            end
            ci = prctile(boot,[2.5 97.5]);
            summaryRows{row} = table(string(sideNames{side}), ...
                string(modeNames{mode}),string(groupName),numel(qs), ...
                estimate,ci(1),ci(2),'VariableNames', ...
                {'side','channel','testSet','nQuartets','accuracy', ...
                'ciLow','ciHigh'});
            timeRows{row} = table(repmat(string(sideNames{side}), ...
                numel(timeMs),1),repmat(string(modeNames{mode}), ...
                numel(timeMs),1),repmat(string(groupName), ...
                numel(timeMs),1),timeMs.',trace.', ...
                'VariableNames',{'side','channel','testSet','timeMs', ...
                'accuracy'});
        end
    end
end
summary = vertcat(summaryRows{:});
timeSummary = vertcat(timeRows{:});
comparison = table('Size',[2 4], ...
    'VariableTypes',{'string','double','double','double'}, ...
    'VariableNames',{'side','combinedMinusShape','ciLow','ciHigh'});
for side = 1:2
    delta0 = qAccuracy(qIntact,side,3)-qAccuracy(qIntact,side,1);
    delta1 = qAccuracy(qChimera,side,3)-qAccuracy(qChimera,side,1);
    boot = nan(opt.BootstrapSamples,1);
    for b = 1:opt.BootstrapSamples
        boot(b) = mean([mean(delta0(randi(numel(delta0), ...
            numel(delta0),1))),mean(delta1(randi(numel(delta1), ...
            numel(delta1),1)))]);
    end
    ci = prctile(boot,[2.5 97.5]);
    comparison(side,:) = {string(sideNames{side}), ...
        mean([mean(delta0) mean(delta1)]),ci(1),ci(2)};
end
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = sprintf('nilson_comp_half_IT_cue_target_combined_paired_split_%02d', ...
    round(100*opt.SplitFraction));
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
writetable(timeSummary,fullfile(metadataDir,[stem '_timecourse.csv']));
writetable(comparison,fullfile(metadataDir,[stem '_comparison.csv']));
plotResults(summary,timeSummary,fullfile(figureDir,[stem '.png']));
OUT = struct('summary',summary,'timeSummary',timeSummary, ...
    'comparison',comparison, ...
    'lateScores',lateScores,'timeScores',timeScores,'labels',label, ...
    'support',support,'quartetAccuracy',qAccuracy,'quartetTime',qTime, ...
    'foldByQuartet',foldByQuartet,'models',{models}, ...
    'globalSites',globalSites,'localSites',localSites, ...
    'informativeQuartets',find(informative), ...
    'maskNote',M.note,'options',opt, ...
    'interpretation',['Blind paired monkey-versus-crocodile half identity ' ...
    'in quartets where the half identity changes. Each time bin is ' ...
    'centered on the four-stimulus quartet mean. ' ...
    'the known identity may be used afterward to sign the margin, ' ...
    'but is not a predictor. RF masks are fixed per quartet.']);
save(fullfile(metadataDir,[stem '.mat']),'OUT','-v7.3');
disp(summary); disp(comparison);
end

function bins = centerWithinQuartet(bins,quartet,stimulus)
for q = unique(quartet).'
    rows = quartet==q;
    base = zeros(1,size(bins,2),size(bins,3));
    for j = 1:4
        base = base + mean(bins(rows & ...
            stimulus==4*(q-1)+j,:,:),1)/4;
    end
    bins(rows,:,:) = bins(rows,:,:) - base;
end
end

function model = fitDecoder(X,y,stimulus,kind,quartet)
foldByQuartet = zeros(149,1);
for k = 0:1
    q = unique(quartet(kind==k));
    q = q(randperm(numel(q)));
    foldByQuartet(q) = mod((0:numel(q)-1).',3)+1;
end
inner = foldByQuartet(quartet);
lambdaGrid = [0.01 0.1 1 10];
score = nan(3,numel(lambdaGrid));
for f = 1:3
    training = inner~=f;
    testing = inner==f;
    for k = 1:numel(lambdaGrid)
        candidate = trainRidge(X(training,:),y(training), ...
            stimulus(training),kind(training),lambdaGrid(k));
        prediction = evaluate(candidate,X(testing,:))>0;
        stim = stimulus(testing);
        ids = unique(stim);
        acc = nan(numel(ids),1);
        for j = 1:numel(ids)
            rows = stim==ids(j);
            acc(j) = mean(prediction(rows)==y(testing & stimulus==ids(j)));
        end
        score(f,k) = mean(acc);
    end
end
meanScore = mean(score,1);
chosen = find(meanScore==max(meanScore),1,'last');
model = trainRidge(X,y,stimulus,kind,lambdaGrid(chosen));
model.innerAccuracy = meanScore(chosen);
end

function model = trainRidge(X,y,stimulus,kind,lambda)
counts = accumarray(stimulus,1,[596 1]);
w = 1./counts(stimulus);
for k = 0:1
    for c = 0:1
        rows = kind==k & y==c;
        assert(any(rows));
        w(rows) = w(rows)/(4*sum(w(rows)));
    end
end
center = sum(X.*w,1);
scale = sqrt(sum(((X-center).^2).*w,1));
scale(scale<1e-8) = 1;
Z = (X-center)./scale;
signed = 2*double(y)-1;
intercept = sum(signed.*w);
beta = ((Z.*sqrt(w)).'*(Z.*sqrt(w)) + ...
    lambda*eye(size(Z,2))) \ ((Z.*sqrt(w)).'* ...
    ((signed-intercept).*sqrt(w)));
model = struct('center',center,'scale',scale, ...
    'intercept',intercept,'beta',beta,'lambda',lambda);
end

function score = evaluate(model,X)
score = ((X-model.center)./model.scale)*model.beta + model.intercept;
end

function plotResults(summary,timeSummary,path)
fig = figure('Color','w','Position',[100 100 1100 720], ...
    'Visible','off');
colors = [0.25 0.43 0.78;0.2 0.62 0.45;0.85 0.36 0.24];
channels = {'shape','RF','combined'};
sides = {'cue','target'};
for side = 1:2
    subplot(2,2,2*side-1); hold on;
    for k = 1:3
        rows = summary.side==sides{side} & ...
            summary.channel==channels{k} & ...
            summary.testSet=="balanced pooled";
        errorbar(k,summary.accuracy(rows), ...
            summary.accuracy(rows)-summary.ciLow(rows), ...
            summary.ciHigh(rows)-summary.accuracy(rows),'o', ...
            'Color',colors(k,:),'MarkerFaceColor',colors(k,:));
    end
    plot([0.5 3.5],[0.5 0.5],'k:');
    set(gca,'XTick',1:3,'XTickLabel',channels);
    xlim([0.5 3.5]); ylim([0 1]); ylabel('Held-out quartet accuracy');
    title([upper(sides{side}(1)) sides{side}(2:end) ' half']);
    subplot(2,2,2*side); hold on;
    for k = 1:3
        rows = timeSummary.side==sides{side} & ...
            timeSummary.channel==channels{k} & ...
            timeSummary.testSet=="balanced pooled";
        plot(timeSummary.timeMs(rows),timeSummary.accuracy(rows), ...
            'LineWidth',2,'Color',colors(k,:));
    end
    plot([-200 500],[0.5 0.5],'k:');
    xlim([-200 500]); ylim([0 1]); xlabel('Time from stimulus onset (ms)');
    ylabel('Held-out quartet accuracy'); legend(channels,'Location','best');
    title([upper(sides{side}(1)) sides{side}(2:end) ' half']);
end
saveas(fig,path); close(fig);
end
