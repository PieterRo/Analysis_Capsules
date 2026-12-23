function OUT = Decode_Figaro_CompHalf_IT_Attended_Parts_Factorial(varargin)
% Decode the attended object's front and back species independently.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'analyses','comp_half'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','FigaroCompHalfITParts'));
addParameter(p,'RandomSeed',261012);
addParameter(p,'BlockCorrected',false);
parse(p,varargin{:});
opt = p.Results;

sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_half', ...
    'ObjAtt_Shapes_comp_half_monkeyF_20240501_B1.mat');
selectionFile = fullfile(cfg.resultsRoot,'FigaroCompHalf','metadata', ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
assert(all(cellfun(@isfile,{sessionFile,selectionFile,trialFile})), ...
    'A required CompHalf input is missing.');
S0 = load(sessionFile,'ALLMAT','ALLCOORDS');
T = stimulusTable(double(S0.ALLMAT),S0.ALLCOORDS);
A = struct('stimuli',T,'sourceSession',sessionFile);
S = load(selectionFile,'OUT'); selection = S.OUT.siteTable;
sites = double(selection.site(selection.area=="IT" & ...
    isfinite(selection.itQuartetMax) & ...
    selection.itQuartetMax>0.5 & ...
    isfinite(selection.muSpont) & selection.sdSpont>0));
M = matfile(trialFile);
info = double(M.ALLMAT);
allStimulus = info(:,1);
allQuartet = ceil(allStimulus/4);
eligible = unique(allQuartet(info(:,10)==1));
eligible = eligible(arrayfun(@(q) all(accumarray( ...
    allStimulus(info(:,10)==1 & allQuartet==q)-4*(q-1),1,[4 1])>=2),eligible));
trials = find(info(:,10)==1 & ismember(allQuartet,eligible));
cacheFile = fullfile(char(opt.OutputRoot),'metadata', ...
    'figaro_comp_half_IT_trial_response_25ms.mat');
if isfile(cacheFile)
    C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
    assert(isequal(C.savedSites,sites) && isequal(C.savedTrials,trials));
else
    tb = double(M.tb(1,:));
    assert(isequal(tb,-200:499));
    savedTime = mean(reshape(tb,25,[]),1);
    savedSites = sites; savedTrials = trials;
    binned = zeros(numel(trials),numel(sites),numel(savedTime),'single');
    for s = 1:numel(sites)
        raw = double(squeeze(M.ALLMUA(sites(s),:,:)));
        raw = (raw(trials,:)-selection.muSpont(sites(s)))/ ...
            selection.sdSpont(sites(s));
        average = mean(reshape(raw,numel(trials),25,[]),2,'omitnan');
        binned(:,s,:) = single(reshape(average,numel(trials),1,[]));
        if mod(s,10)==0 || s==numel(sites)
            fprintf('Figaro IT: read %d/%d sites.\n',s,numel(sites));
        end
    end
    if ~isfolder(fileparts(cacheFile)); mkdir(fileparts(cacheFile)); end
    save(cacheFile,'binned','savedSites','savedTrials','savedTime','-v7.3');
    C = struct('binned',binned,'savedSites',savedSites, ...
        'savedTrials',savedTrials,'savedTime',savedTime);
end
timeMs = double(C.savedTime(:).');
assert(isequal(C.savedSites,sites) && numel(sites)==167 && ...
    isequal(timeMs,-188:25:487) && ...
    size(C.binned,2)==numel(sites));
stimulus = info(C.savedTrials,1);
quartet = ceil(stimulus/4);
assert(numel(eligible)==57 && ...
    all(info(C.savedTrials,10)==1));

animalSet = T.animalSet(stimulus);
foregroundClass = T.foregroundClass(stimulus);
class = 2*animalSet+foregroundClass; % Crocodile, monkey, cronkey, moncodile.
frontLabel = foregroundClass==2;
backLabel = xor(frontLabel,animalSet==1);
frontAtCue = false(numel(stimulus),1);
frontAtCue(foregroundClass==1) = ...
    T.crocodileAtCue(stimulus(foregroundClass==1))=="front";
frontAtCue(foregroundClass==2) = ...
    T.monkeyAtCue(stimulus(foregroundClass==2))=="front";
stratum = 2*(class-1)+1+double(frontAtCue);
assert(all(ismember(class,1:4)) && ...
    all(accumarray(stratum,1,[8 1])>0));
for q = eligible.'
    rows = quartet==q;
    assert(isequal(unique(stimulus(rows)),(4*(q-1)+(1:4)).') && ...
        all(accumarray(stimulus(rows)-4*(q-1),1,[4 1])>=2));
end

bins = C.binned;
if opt.BlockCorrected
    auditFile = fullfile(char(opt.OutputRoot),'metadata', ...
        'figaro_comp_half_IT_block_baseline_audit.mat');
    assert(isfile(auditFile),'Run the block-baseline audit first.');
    B = load(auditFile,'OUT');
    assert(isequal(B.OUT.siteTable.site,sites));
    trialBlock = B.OUT.trialBlock(C.savedTrials);
    baseline = single(B.OUT.siteTable.blockMeanSD.');
    bins = bins-baseline(trialBlock,:);
    for b = 1:size(baseline,1)
        blockPre = squeeze(mean(mean( ...
            bins(trialBlock==b,:,timeMs<0),1),3));
        assert(max(abs(blockPre))<1e-5, ...
            'Block-specific spontaneous correction failed.');
    end
end
for q = eligible.'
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
assert(all(isfinite(X(:))) && all(isfinite(bins(:))));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldByQuartet = zeros(57,1);
for kind = 0:1
    for pair = 1:4
        qs = eligible(T.animalSet(4*(eligible-1)+1)==kind & ...
            T.cueDecoder(4*(eligible-1)+1)==pair);
        qs = qs(randperm(numel(qs)));
        foldByQuartet(qs) = mod((0:numel(qs)-1).',5)+1;
    end
end
assert(all(foldByQuartet(eligible)>0));
fold = foldByQuartet(quartet);
labels = [frontLabel backLabel];
scores = nan(numel(stimulus),numel(timeMs),2,'single');
lateScores = nan(numel(stimulus),2);
models = cell(2,5);
for decoder = 1:2
    for f = 1:5
        train = fold~=f;
        test = fold==f;
        model = fitDecoder(X(train,:),labels(train,decoder), ...
            stimulus(train),quartet(train),stratum(train));
        model.trainingQuartets = unique(quartet(train));
        models{decoder,f} = model;
        lateScores(test,decoder) = evaluate(model,X(test,:));
        for b = 1:numel(timeMs)
            scores(test,b,decoder) = single(evaluate(model, ...
                double(bins(test,:,b))));
        end
        fprintf('%s fold %d: lambda %.3g, %d held-out quartets.\n', ...
            decoderName(decoder),f,model.lambda, ...
            numel(unique(quartet(test))));
    end
end
assert(all(isfinite(scores(:))) && all(isfinite(lateScores(:))));
fullModels = cell(2,1);
for decoder = 1:2
    fullModels{decoder} = fitDecoder(X,labels(:,decoder), ...
        stimulus,quartet,stratum);
    fullModels{decoder}.trainingQuartets = eligible;
end

qDecoderEvidence = nan(57,numel(timeMs),2);
qDecoderAccuracy = nan(57,2);
qDecoderPreAccuracy = nan(57,2);
for q = eligible.'
    for decoder = 1:2
        byStimulus = nan(4,numel(timeMs));
        lateAcc = nan(4,1);
        preAcc = nan(4,1);
        for j = 1:4
            rows = stimulus==4*(q-1)+j;
            y = labels(rows,decoder);
            signLabel = 2*double(y)-1;
            byStimulus(j,:) = mean(double(scores(rows,:,decoder)).* ...
                signLabel,1);
            lateAcc(j) = mean((lateScores(rows,decoder)>0)==y);
            pre = mean(double(scores(rows,timeMs<0,decoder)),2);
            preAcc(j) = mean((pre>0)==y);
        end
        qDecoderEvidence(q,:,decoder) = mean(byStimulus,1);
        qDecoderAccuracy(q,decoder) = mean(lateAcc);
        qDecoderPreAccuracy(q,decoder) = mean(preAcc);
    end
end
cuePair = T.cueDecoder(1:4:end);
matchedQ = eligible(ismember(cuePair(eligible),[1 2]));
assert(numel(matchedQ)==30 && ...
    nnz(T.animalSet(4*(matchedQ-1)+1)==0)==18 && ...
    nnz(T.animalSet(4*(matchedQ-1)+1)==1)==12);
qEvidence = nan(57,numel(timeMs),2);
qAccuracy = nan(57,2);
qPreAccuracy = nan(57,2);
for q = matchedQ.'
    cueDecoder = 1+double(cuePair(q)==2);
    targetDecoder = 3-cueDecoder;
    qEvidence(q,:,1) = qDecoderEvidence(q,:,cueDecoder);
    qEvidence(q,:,2) = qDecoderEvidence(q,:,targetDecoder);
    qAccuracy(q,:) = qDecoderAccuracy(q,[cueDecoder targetDecoder]);
    qPreAccuracy(q,:) = ...
        qDecoderPreAccuracy(q,[cueDecoder targetDecoder]);
end
assert(all(isfinite(qEvidence(matchedQ,:,:)),'all'));

groupNames = ["all";"intact";"chimera"];
summary = table(groupNames,zeros(3,1),zeros(3,1), ...
    zeros(3,1),zeros(3,1),zeros(3,1),zeros(3,1), ...
    'VariableNames',{'trainingSet','nQuartets', ...
    'frontLateAccuracy','backLateAccuracy', ...
    'frontPreAccuracy','backPreAccuracy', ...
    'matchedCueLateAccuracy'});
for g = 1:3
    if g==1
        qs = eligible;
    else
        qs = eligible(T.animalSet(4*(eligible-1)+1)==g-2);
    end
    summary.nQuartets(g) = numel(qs);
    summary.frontLateAccuracy(g) = mean(qDecoderAccuracy(qs,1));
    summary.backLateAccuracy(g) = mean(qDecoderAccuracy(qs,2));
    summary.frontPreAccuracy(g) = mean(qDecoderPreAccuracy(qs,1));
    summary.backPreAccuracy(g) = mean(qDecoderPreAccuracy(qs,2));
    selected = intersect(qs,matchedQ);
    summary.matchedCueLateAccuracy(g) = mean(qAccuracy(selected,1));
end
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'figaro_comp_half_IT_attended_parts_factorial';
if opt.BlockCorrected
    stem = [stem '_block_corrected'];
end
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
OUT = struct('summary',summary,'qDecoderEvidence',qDecoderEvidence, ...
    'qDecoderAccuracy',qDecoderAccuracy, ...
    'qDecoderPreAccuracy',qDecoderPreAccuracy, ...
    'qEvidence',qEvidence,'qAccuracy',qAccuracy, ...
    'qPreAccuracy',qPreAccuracy,'matchedQuartets',matchedQ, ...
    'eligibleQuartets',eligible,'cuePair',cuePair, ...
    'foldByQuartet',foldByQuartet,'timeMs',timeMs, ...
    'sites',sites,'trialIds',C.savedTrials,'models',{models}, ...
    'fullModels',{fullModels},'sourceAudit',A,'options',opt, ...
    'method',['Two late-window ridge decoders: attended front species ' ...
    'and attended back species. All 57 eligible quartets train/test ' ...
    'in quartet-held-out folds. Equal stimulus weight and equal ' ...
    'weight across four attended classes x cue-front/back strata; ' ...
    '25-ms quartet-centered trial bins. Cue/target timing only on ' ...
    '30 matched front/front and back/back quartets. ' ...
    'Block-specific spontaneous correction controlled by options.']);
save(fullfile(metadataDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
end

function name = decoderName(decoder)
if decoder==1; name = 'front'; else; name = 'back'; end
end

function model = fitDecoder(X,y,stimulus,quartet,stratum)
innerByQ = zeros(57,1);
for kind = 0:1
    qs = unique(quartet(floor((stratum-1)/4)==kind));
    qs = qs(randperm(numel(qs)));
    innerByQ(qs) = mod((0:numel(qs)-1).',3)+1;
end
inner = innerByQ(quartet);
assert(all(inner>0));
lambdaGrid = [0.01 0.1 1 10];
accuracy = nan(3,numel(lambdaGrid));
for f = 1:3
    train = inner~=f;
    test = inner==f;
    for k = 1:numel(lambdaGrid)
        m = trainRidge(X(train,:),y(train),stimulus(train), ...
            stratum(train),lambdaGrid(k),false);
        prediction = evaluate(m,X(test,:))>0;
        ids = unique(stimulus(test));
        byStimulus = nan(numel(ids),1);
        testStimulus = stimulus(test);
        testLabel = y(test);
        for j = 1:numel(ids)
            rows = testStimulus==ids(j);
            byStimulus(j) = mean(prediction(rows)==testLabel(rows));
        end
        accuracy(f,k) = mean(byStimulus);
    end
end
score = mean(accuracy,1);
chosen = find(score==max(score),1,'last');
model = trainRidge(X,y,stimulus,stratum,lambdaGrid(chosen),true);
model.validationAccuracy = score(chosen);
end

function model = trainRidge(X,y,stimulus,stratum,lambda,requireAllStrata)
counts = accumarray(stimulus,1,[228 1]);
w = 1./counts(stimulus);
present = unique(stratum);
assert(~requireAllStrata || numel(present)==8);
for k = present.'
    rows = stratum==k;
    w(rows) = w(rows)/(numel(present)*sum(w(rows)));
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

function T = stimulusTable(rows,coords)
assert(isequal(size(rows),[228 9]));
headCue = [2 1;1 2];
stimulus = (1:228).';
animalSet = rows(:,9);
primary = rows(:,5);
foregroundClass = primary;
foregroundClass(rows(:,4)==1) = 3-foregroundClass(rows(:,4)==1);
cuePart = zeros(228,2);
for s = 1:228
    assert(rows(s,1)==s && ismember(primary(s),[1 2]) && ...
        ismember(rows(s,7),[1 2]) && ismember(animalSet(s),[0 1]));
    cueIndex = ones(1,2);
    cueIndex(primary(s)) = rows(s,7);
    cuePart(s,:) = 1+(cueIndex~=headCue(animalSet(s)+1,:));
    if mod(s,4)==1
        assert(isfield(coords,sprintf('stim_%d',s)));
    end
end
cueDecoder = zeros(228,1);
cueDecoder(cuePart(:,1)==1 & cuePart(:,2)==1) = 1;
cueDecoder(cuePart(:,1)==2 & cuePart(:,2)==2) = 2;
cueDecoder(cuePart(:,1)==2 & cuePart(:,2)==1) = 3;
cueDecoder(cuePart(:,1)==1 & cuePart(:,2)==2) = 4;
assert(all(cueDecoder>0) && ...
    all(reshape(cueDecoder,4,[])==cueDecoder(1:4:end).','all'));
part = ["front" "back"];
crocodileAtCue = reshape(part(cuePart(:,1)),[],1);
monkeyAtCue = reshape(part(cuePart(:,2)),[],1);
T = table(stimulus,animalSet,foregroundClass,crocodileAtCue, ...
    monkeyAtCue,cueDecoder);
end
