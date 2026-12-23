function OUT = Decode_Nilson_CompHalf_IT_Four_Half_Pairs(varargin)
% Decode attended monkey vs crocodile part for four cue/target pairings.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'analyses','comp_half'));
p = inputParser;
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'RandomSeed',261006);
parse(p,varargin{:});
opt = p.Results;

A = Audit_Nilson_CompHalf_IT_Half_Pairs('OutputRoot',opt.OutputRoot);
T = A.stimuli;
cacheFile = fullfile(repoRoot,'results','NilsonCompHalfITDecode', ...
    'metadata','nilson_comp_half_IT_95sites_trial_response_25ms.mat');
assert(isfile(cacheFile),'Run Decode_Nilson_CompHalf_IT_Attended_Animal first.');
C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
assert(numel(C.savedSites)==95 && size(C.binned,2)==95 && ...
    size(C.binned,1)==numel(C.savedTrials));
cfg = config();
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
M = matfile(trialFile);
info = double(M.ALLMAT);
stimulus = info(C.savedTrials,1);
quartet = ceil(stimulus/4);
assert(all(info(C.savedTrials,10)==1) && ...
    all(ismember(stimulus,1:596)) && numel(unique(quartet))==145);
timeMs = double(C.savedTime(:).');
late = timeMs>=300 & timeMs<500;
assert(isequal(timeMs,-188:25:487) && nnz(late)==8);
X = double(mean(C.binned(:,:,late),3));
animalSet = T.animalSet(stimulus);
label = T.foregroundClass(stimulus)==2;

% Each quartet is used once per pair decoder, at either cue or target.
pairAtCue = T.cueDecoder(stimulus);
pairAtTarget = T.targetDecoder(stimulus);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldByQuartet = zeros(149,1);
for k = 1:2
    for g = 0:1
        qs = unique(quartet(pairAtCue==k & animalSet==g));
        qs = qs(randperm(numel(qs)));
        foldByQuartet(qs) = mod((0:numel(qs)-1).',5)+1;
    end
end
for k = 3:4
    qs = unique(quartet(pairAtCue==k));
    qs = qs(randperm(numel(qs)));
    foldByQuartet(qs) = mod((0:numel(qs)-1).',5)+1;
end
assert(all(foldByQuartet(unique(quartet))>0));
fold = foldByQuartet(quartet);

lateScore = nan(numel(stimulus),4);
timeScore = nan(numel(stimulus),numel(timeMs),4,'single');
models = cell(4,5);
for decoder = 1:4
    selected = pairAtCue==decoder | pairAtTarget==decoder;
    assert(all(xor(pairAtCue(selected)==decoder, ...
        pairAtTarget(selected)==decoder)));
    for f = 1:5
        train = selected & fold~=f;
        test = selected & fold==f;
        model = fitRidgeCV(X(train,:),label(train),stimulus(train), ...
            quartet(train),animalSet(train));
        model.trainQuartets = unique(quartet(train));
        models{decoder,f} = model;
        lateScore(test,decoder) = evaluate(model,X(test,:));
        for b = 1:numel(timeMs)
            timeScore(test,b,decoder) = single(evaluate(model, ...
                double(C.binned(test,:,b))));
        end
        fprintf('Pair %d fold %d: %d test quartets; lambda %.3g.\n', ...
            decoder,f,numel(unique(quartet(test))),model.lambda);
    end
    assert(all(isfinite(lateScore(selected,decoder))));
end

% A quartet contributes four stimulus-balanced accuracies, never a raw
% trial-weighted average. Pre-stimulus performance is a leakage check.
qLate = nan(149,4);
qTime = nan(149,numel(timeMs),4);
for decoder = 1:4
    qs = unique(quartet(isfinite(lateScore(:,decoder))));
    for q = qs.'
        stimAcc = nan(4,1);
        stimTime = nan(4,numel(timeMs));
        for j = 1:4
            ix = stimulus==4*(q-1)+j;
            assert(nnz(ix)>=2 && all(isfinite(lateScore(ix,decoder))));
            stimAcc(j) = mean((lateScore(ix,decoder)>0)==label(ix));
            stimTime(j,:) = mean((timeScore(ix,:,decoder)>0)== ...
                label(ix),1);
        end
        qLate(q,decoder) = mean(stimAcc);
        qTime(q,:,decoder) = mean(stimTime,1);
    end
end
summaryRows = cell(4,1);
timeRows = cell(4,1);
for decoder = 1:4
    qs = find(isfinite(qLate(:,decoder)));
    curve = mean(qTime(qs,:,decoder),1);
    summaryRows{decoder} = table(decoder,A.counts.pair(decoder), ...
        numel(qs),mean(qLate(qs,decoder)), ...
        mean(curve(timeMs<0)), ...
        'VariableNames',{'decoder','pair','nQuartets', ...
        'lateAccuracy','preStimAccuracy'});
    timeRows{decoder} = table(repmat(decoder,numel(timeMs),1), ...
        timeMs.',curve.', ...
        'VariableNames',{'decoder','timeMs','accuracy'});
end
summary = vertcat(summaryRows{:});
timecourse = vertcat(timeRows{:});
usedQuartets = unique(quartet);
qSideTime = nan(numel(usedQuartets),numel(timeMs),2);
for j = 1:numel(usedQuartets)
    q = usedQuartets(j);
    cueDecoder = T.cueDecoder(4*(q-1)+1);
    targetDecoder = T.targetDecoder(4*(q-1)+1);
    qSideTime(j,:,1) = qTime(q,:,cueDecoder);
    qSideTime(j,:,2) = qTime(q,:,targetDecoder);
end
assert(all(isfinite(qSideTime(:))));
sideTimecourse = table(timeMs.', ...
    mean(qSideTime(:,:,1),1).',mean(qSideTime(:,:,2),1).', ...
    'VariableNames',{'timeMs','cueAccuracy','targetAccuracy'});
transferRows = cell(8,1);
row = 0;
for decoder = 1:4
    selected = pairAtCue==decoder | pairAtTarget==decoder;
    for trainSet = 0:1
        row = row+1;
        train = selected & animalSet==trainSet;
        test = selected & animalSet~=trainSet;
        model = fitRidgeCV(X(train,:),label(train),stimulus(train), ...
            quartet(train),animalSet(train));
        prediction = evaluate(model,X(test,:))>0;
        testStimulus = stimulus(test);
        testLabel = label(test);
        testQ = unique(quartet(test));
        qAcc = nan(numel(testQ),1);
        for j = 1:numel(testQ)
            q = testQ(j);
            sAcc = nan(4,1);
            for s = 1:4
                ix = testStimulus==4*(q-1)+s;
                sAcc(s) = mean(prediction(ix)==testLabel(ix));
            end
            qAcc(j) = mean(sAcc);
        end
        transferRows{row} = table(decoder,trainSet,1-trainSet, ...
            numel(testQ),mean(qAcc), ...
            'VariableNames',{'decoder','trainAnimalSet', ...
            'testAnimalSet','nTestQuartets','lateAccuracy'});
    end
end
transfer = vertcat(transferRows{:});
outputDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(outputDir); mkdir(outputDir); end
stem = 'nilson_comp_half_IT_four_half_pair_decode';
writetable(summary,fullfile(outputDir,[stem '_summary.csv']));
writetable(timecourse,fullfile(outputDir,[stem '_timecourse.csv']));
writetable(sideTimecourse,fullfile(outputDir, ...
    [stem '_cue_target_timecourse.csv']));
writetable(transfer,fullfile(outputDir,[stem '_transfer.csv']));
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(figureDir); mkdir(figureDir); end
plotTimecourses(timeMs,timecourse,sideTimecourse, ...
    fullfile(figureDir,[stem '_timecourses.png']));
OUT = struct('summary',summary,'timecourse',timecourse, ...
    'sideTimecourse',sideTimecourse,'quartetSideTime',qSideTime, ...
    'transfer',transfer,'quartetAccuracy',qLate,'quartetTime',qTime, ...
    'foldByQuartet',foldByQuartet,'models',{models}, ...
    'sites',C.savedSites,'trialIds',C.savedTrials, ...
    'sourceAudit',A,'options',opt, ...
    'caveat',['Full IT population only. A cue/target label describes ' ...
    'which part is compared, not the spatial source of the IT signal.']);
save(fullfile(outputDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
disp(transfer);
end

function model = fitRidgeCV(X,y,stimulus,quartet,animalSet)
q = unique(quartet);
q = q(randperm(numel(q)));
foldByQ = zeros(149,1);
foldByQ(q) = mod((0:numel(q)-1).',3)+1;
fold = foldByQ(quartet);
lambdaGrid = [0.001 0.01 0.1 1 10];
score = nan(3,numel(lambdaGrid));
for f = 1:3
    train = fold~=f;
    test = fold==f;
    for k = 1:numel(lambdaGrid)
        m = trainRidge(X(train,:),y(train),stimulus(train), ...
            animalSet(train),lambdaGrid(k));
        predicted = evaluate(m,X(test,:))>0;
        testStim = unique(stimulus(test));
        testLabel = y(test);
        testStimulus = stimulus(test);
        acc = nan(numel(testStim),1);
        for j = 1:numel(testStim)
            ix = testStimulus==testStim(j);
            acc(j) = mean(predicted(ix)==testLabel(ix));
        end
        score(f,k) = mean(acc);
    end
end
score = mean(score,1);
chosen = find(score==max(score),1,'last');
model = trainRidge(X,y,stimulus,animalSet,lambdaGrid(chosen));
model.validationAccuracy = score(chosen);
end

function model = trainRidge(X,y,stimulus,animalSet,lambda)
count = accumarray(stimulus,1,[596 1]);
w = 1./count(stimulus);
for g = unique(animalSet).'
    ix = animalSet==g;
    w(ix) = w(ix)/sum(w(ix));
end
w = w/sum(w);
center = sum(X.*w,1);
scale = sqrt(sum(((X-center).^2).*w,1));
scale(scale<1e-8) = 1;
Z = (X-center)./scale;
signed = 2*double(y)-1;
intercept = sum(signed.*w);
beta = ((Z.*sqrt(w)).'*(Z.*sqrt(w)) + ...
    lambda*eye(size(Z,2))) \ ((Z.*sqrt(w)).'* ...
    ((signed-intercept).*sqrt(w)));
model = struct('center',center,'scale',scale,'beta',beta, ...
    'intercept',intercept,'lambda',lambda);
end

function score = evaluate(model,X)
score = ((X-model.center)./model.scale)*model.beta + model.intercept;
end

function plotTimecourses(timeMs,timecourse,sideTimecourse,path)
fig = figure('Visible','off','Color','w', ...
    'Position',[100 100 1050 420]);
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
nexttile; hold on;
colors = [0.08 0.40 0.73;0.23 0.62 0.40; ...
    0.88 0.58 0.10;0.76 0.25 0.27];
for k = 1:4
    plot(timeMs,timecourse.accuracy(timecourse.decoder==k), ...
        'LineWidth',2,'Color',colors(k,:));
end
plot([0 0],[0.35 0.9],'k:');
plot([-200 500],[0.5 0.5],'k:');
xlim([-200 500]); ylim([0.35 0.9]);
xlabel('Time from stimulus onset (ms)');
ylabel('Held-out accuracy');
title('Four half-part decoders');
legend({'front/front','back/back','monkey front/crocodile back', ...
    'monkey back/crocodile front'},'Location','northwest');
nexttile; hold on;
plot(timeMs,sideTimecourse.cueAccuracy,'LineWidth',2, ...
    'Color',[0.08 0.40 0.73]);
plot(timeMs,sideTimecourse.targetAccuracy,'LineWidth',2, ...
    'Color',[0.76 0.25 0.27]);
plot([0 0],[0.35 0.9],'k:');
plot([-200 500],[0.5 0.5],'k:');
xlim([-200 500]); ylim([0.35 0.9]);
xlabel('Time from stimulus onset (ms)');
ylabel('Held-out accuracy');
title('Pairing at cue versus opposite end');
legend({'cue pair','opposite-end pair'},'Location','northwest');
saveas(fig,path);
close(fig);
end
