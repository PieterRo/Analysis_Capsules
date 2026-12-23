function OUT = Decode_Nilson_CompHalf_IT_Visible_Half_Pairs(varargin)
% Decode visible attended half identity without IT RF masks.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'analyses','comp_half'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'RandomSeed',261009);
parse(p,varargin{:});
opt = p.Results;

A = Audit_Nilson_CompHalf_IT_Half_Pairs('OutputRoot',opt.OutputRoot);
T = A.stimuli;
cacheFile = fullfile(repoRoot,'results','NilsonCompHalfITDecode', ...
    'metadata','nilson_comp_half_IT_95sites_trial_response_25ms.mat');
assert(isfile(cacheFile),'The 95-site IT response cache is missing.');
C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
timeMs = double(C.savedTime(:).');
assert(numel(C.savedSites)==95 && isequal(timeMs,-188:25:487));
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
M = matfile(trialFile);
trialInfo = double(M.ALLMAT);
stimulus = trialInfo(C.savedTrials,1);
quartet = ceil(stimulus/4);
assert(numel(unique(quartet))==145 && all(trialInfo(C.savedTrials,10)==1));

% The template names identify an animal's silhouette, not necessarily
% the visible species of its back half in a chimera.
[cuePair,cueLabel] = visiblePair(T,'cue');
[targetPair,targetLabel] = visiblePair(T,'target');
qCuePair = cuePair(1:4:end);
qTargetPair = targetPair(1:4:end);
assert(isequal(cuePair, repelem(qCuePair,4)) && ...
    isequal(targetPair,repelem(qTargetPair,4)));
assert(qCuePair(1)==5 && qTargetPair(1)==6 && ...
    qCuePair(3)==2 && qTargetPair(3)==1);
eligibleQ = unique(quartet);
useQ = eligibleQ(qCuePair(eligibleQ)<=4 & qTargetPair(eligibleQ)<=4);
matchedQ = useQ(ismember(qCuePair(useQ),[1 2]) & ...
    ismember(qTargetPair(useQ),[1 2]));
assert(numel(useQ)==108 && numel(matchedQ)==77 && ...
    numel(setdiff(eligibleQ,useQ))==37);
oldFile = fullfile(char(opt.OutputRoot),'metadata', ...
    'nilson_comp_half_IT_cue_target_combined_paired_split_50.mat');
if isfile(oldFile)
    old = load(oldFile,'OUT');
    assert(isequal(useQ(:),old.OUT.informativeQuartets(:)), ...
        'Visible half selection differs from the earlier 108-quartet set.');
end

useTrial = ismember(quartet,useQ);
stimulus = stimulus(useTrial);
quartet = quartet(useTrial);
kind = T.animalSet(stimulus);
cuePair = cuePair(stimulus);
targetPair = targetPair(stimulus);
cueLabel = cueLabel(stimulus);
targetLabel = targetLabel(stimulus);
assert(all(cueLabel~=targetLabel | kind==0));
for q = useQ.'
    rows = quartet==q;
    assert(numel(unique(cueLabel(rows)))==2 && ...
        numel(unique(targetLabel(rows)))==2 && ...
        isequal(unique(stimulus(rows)),(4*(q-1)+(1:4)).') && ...
        all(accumarray(stimulus(rows)-4*(q-1),1,[4 1])>=2));
end

bins = C.binned(useTrial,:,:);
for q = useQ.'
    rows = quartet==q;
    base = zeros(1,size(bins,2),size(bins,3),'single');
    for j = 1:4
        base = base + mean(bins(rows & ...
            stimulus==4*(q-1)+j,:,:),1)/4;
    end
    bins(rows,:,:) = bins(rows,:,:) - base;
end
late = timeMs>=300 & timeMs<500;
X = double(mean(bins(:,:,late),3));
assert(all(isfinite(X(:))));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldByQuartet = zeros(149,1);
for g = 0:1
    for code = unique(qCuePair(useQ(kindByQ(T,useQ)==g))).'
        qs = useQ(kindByQ(T,useQ)==g & qCuePair(useQ)==code);
        qs = qs(randperm(numel(qs)));
        foldByQuartet(qs) = mod((0:numel(qs)-1).',5)+1;
    end
end
assert(all(foldByQuartet(useQ)>0));
fold = foldByQuartet(quartet);
scores = nan(numel(stimulus),numel(timeMs),4,'single');
lateScore = nan(numel(stimulus),4);
models = cell(4,5);
pairNames = ["crocodile front vs monkey front"; ...
    "crocodile back vs monkey back"; ...
    "crocodile back vs monkey front"; ...
    "crocodile front vs monkey back"];
for decoder = 1:4
    selected = cuePair==decoder | targetPair==decoder;
    assert(all(xor(cuePair(selected)==decoder, ...
        targetPair(selected)==decoder)));
    y = cueLabel;
    y(targetPair==decoder) = targetLabel(targetPair==decoder);
    for f = 1:5
        train = selected & fold~=f;
        test = selected & fold==f;
        model = fitDecoder(X(train,:),y(train),stimulus(train), ...
            quartet(train),kind(train));
        model.trainingQuartets = unique(quartet(train));
        models{decoder,f} = model;
        lateScore(test,decoder) = evaluate(model,X(test,:));
        for b = 1:numel(timeMs)
            scores(test,b,decoder) = single(evaluate(model, ...
                double(bins(test,:,b))));
        end
        fprintf('Pair %d fold %d: lambda %.3g, %d test quartets.\n', ...
            decoder,f,model.lambda,numel(unique(quartet(test))));
    end
    assert(all(isfinite(lateScore(selected,decoder))));
end

qEvidence = nan(149,numel(timeMs),2);
qAccuracy = nan(149,2);
qPreAccuracy = nan(149,2);
for q = useQ.'
    for side = 1:2
        if side==1
            decoder = qCuePair(q);
            label = cueLabel;
        else
            decoder = qTargetPair(q);
            label = targetLabel;
        end
        byStimulus = nan(4,numel(timeMs));
        lateAcc = nan(4,1);
        preAcc = nan(4,1);
        for j = 1:4
            rows = stimulus==4*(q-1)+j;
            signLabel = 2*double(label(rows))-1;
            byStimulus(j,:) = mean(double(scores(rows,:,decoder)).* ...
                signLabel,1);
            lateAcc(j) = mean((lateScore(rows,decoder)>0)==label(rows));
            pre = mean(double(scores(rows,timeMs<0,decoder)),2);
            preAcc(j) = mean((pre>0)==label(rows));
        end
        qEvidence(q,:,side) = mean(byStimulus,1);
        qAccuracy(q,side) = mean(lateAcc);
        qPreAccuracy(q,side) = mean(preAcc);
    end
end
assert(all(isfinite(qEvidence(useQ,:,:)),'all'));
summary = table((1:4).',pairNames,zeros(4,1),zeros(4,1), ...
    zeros(4,1),'VariableNames',{'decoder','pair', ...
    'nQuartets','lateAccuracy','preStimAccuracy'});
for decoder = 1:4
    q = useQ(qCuePair(useQ)==decoder | qTargetPair(useQ)==decoder);
    side = 1+double(qTargetPair(q)==decoder);
    lateAcc = nan(numel(q),1);
    preAcc = lateAcc;
    for j = 1:numel(q)
        lateAcc(j) = qAccuracy(q(j),side(j));
        preAcc(j) = qPreAccuracy(q(j),side(j));
    end
    summary.nQuartets(decoder) = numel(q);
    summary.lateAccuracy(decoder) = mean(lateAcc);
    summary.preStimAccuracy(decoder) = mean(preAcc);
end
outputDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(outputDir); mkdir(outputDir); end
stem = 'nilson_comp_half_IT_visible_half_pairs';
writetable(summary,fullfile(outputDir,[stem '_summary.csv']));
OUT = struct('summary',summary,'qEvidence',qEvidence, ...
    'qAccuracy',qAccuracy,'qPreAccuracy',qPreAccuracy, ...
    'useQuartets',useQ,'matchedQuartets',matchedQ, ...
    'excludedQuartets',setdiff(eligibleQ,useQ), ...
    'qCuePair',qCuePair,'qTargetPair',qTargetPair, ...
    'foldByQuartet',foldByQuartet,'timeMs',timeMs, ...
    'models',{models},'sites',C.savedSites,'trialIds',C.savedTrials, ...
    'sourceAudit',A,'options',opt, ...
    'method',['Visible animal-part labels; quartet-held-out ridge ' ...
    'decoders, 300-500 ms training; equal stimulus weights, ' ...
    'balanced intact/chimera and label strata when available; ' ...
    'quartet-centered 25-ms bins. No IT RF mask.']);
save(fullfile(outputDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
end

function [pair,label] = visiblePair(T,side)
if strcmp(side,'cue')
    crocodilePart = T.crocodileAtCue;
    monkeyPart = T.monkeyAtCue;
else
    crocodilePart = T.crocodileAtTarget;
    monkeyPart = T.monkeyAtTarget;
end
isChimera = T.animalSet==1;
crocSpecies = ones(height(T),1);
monkeySpecies = 2*ones(height(T),1);
crocSpecies(isChimera & crocodilePart=="back") = 2;
monkeySpecies(isChimera & monkeyPart=="back") = 1;
pair = zeros(height(T),1);
for s = 1:height(T)
    parts = sort([crocSpecies(s) monkeySpecies(s)]);
    if all(parts==[1 2])
        if crocodilePart(s)=="front" && monkeyPart(s)=="front"
            pair(s) = 1;
        elseif crocodilePart(s)=="back" && monkeyPart(s)=="back"
            pair(s) = 2;
        elseif crocodilePart(s)=="back" && monkeyPart(s)=="front"
            pair(s) = 3;
        else
            pair(s) = 4;
        end
    elseif all(parts==[1 1])
        pair(s) = 5;
    else
        pair(s) = 6;
    end
end
label = crocSpecies==2;
label(T.foregroundClass==2) = monkeySpecies(T.foregroundClass==2)==2;
end

function kind = kindByQ(T,q)
kind = T.animalSet(4*(q-1)+1);
end

function model = fitDecoder(X,y,stimulus,quartet,kind)
q = unique(quartet);
innerByQ = zeros(149,1);
for g = unique(kind).'
    qs = unique(quartet(kind==g));
    qs = qs(randperm(numel(qs)));
    innerByQ(qs) = mod((0:numel(qs)-1).',3)+1;
end
assert(all(innerByQ(q)>0));
inner = innerByQ(quartet);
lambdaGrid = [0.01 0.1 1 10];
accuracy = nan(3,numel(lambdaGrid));
for f = 1:3
    train = inner~=f;
    test = inner==f;
    for k = 1:numel(lambdaGrid)
        m = trainRidge(X(train,:),y(train),stimulus(train), ...
            kind(train),lambdaGrid(k));
        prediction = evaluate(m,X(test,:))>0;
        testStimulus = stimulus(test);
        testLabel = y(test);
        ids = unique(testStimulus);
        byStimulus = nan(numel(ids),1);
        for j = 1:numel(ids)
            rows = testStimulus==ids(j);
            byStimulus(j) = mean(prediction(rows)==testLabel(rows));
        end
        accuracy(f,k) = mean(byStimulus);
    end
end
score = mean(accuracy,1);
chosen = find(score==max(score),1,'last');
model = trainRidge(X,y,stimulus,kind,lambdaGrid(chosen));
model.validationAccuracy = score(chosen);
end

function model = trainRidge(X,y,stimulus,kind,lambda)
counts = accumarray(stimulus,1,[596 1]);
w = 1./counts(stimulus);
groups = unique(kind).';
for g = groups
    for c = 0:1
        rows = kind==g & y==c;
        assert(any(rows));
        w(rows) = w(rows)/(2*numel(groups)*sum(w(rows)));
    end
end
center = sum(X.*w,1);
scale = sqrt(sum(((X-center).^2).*w,1));
scale(scale<1e-8) = 1;
Z = (X-center)./scale;
signed = 2*double(y)-1;
intercept = sum(signed.*w);
Zw = Z.*sqrt(w);
beta = (Zw.'*Zw+lambda*eye(size(Z,2))) \ ...
    (Zw.'*((signed-intercept).*sqrt(w)));
model = struct('center',center,'scale',scale, ...
    'intercept',intercept,'beta',beta,'lambda',lambda);
end

function score = evaluate(model,X)
score = ((X-model.center)./model.scale)*model.beta+model.intercept;
end
