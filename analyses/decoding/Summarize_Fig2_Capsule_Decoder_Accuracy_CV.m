function T = Summarize_Fig2_Capsule_Decoder_Accuracy_CV(monkey, outputDir, jobs, testFolds, baselineFile)
% Hold out trial repetitions, not stimuli, from the fixed Fig. 2 populations.
% Jobs 7 and 8 fit the pooled attention and color decoders, respectively.
% An optional cache enables baseline offsets estimated from correct training trials.
cfg = config();
if nargin < 2 || isempty(outputDir)
    outputDir = fullfile(cfg.repoRoot, 'tmp', 'fig2_capsule_decoder_accuracy_cv');
end
assert(any(monkey == 'NF'));
if nargin < 3; jobs = 1:6; end
isPooled = all(ismember(jobs,7:8));
assert(~isempty(jobs) && (isequal(jobs,0) || all(ismember(jobs,1:6)) || isPooled));
if nargin < 4; testFolds = 1:5; end
assert(all(ismember(testFolds,1:5)));
useBlockBaseline = nargin >= 5 && ~isempty(baselineFile);
assert(~useBlockBaseline || isPooled, ...
    'Baseline correction is enabled only for pooled models.');
if monkey == 'N'
    name = 'Nilson'; folder = 'Mr Nilson'; dayCol = 11;
    legacy = load(fullfile(cfg.resultsDir, ...
        'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat'), 'OUT');
else
    name = 'Figaro'; folder = name; dayCol = 10;
    legacy = struct();
end
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
excludeSites = analysis_excluded_sites(monkey);
stem = [lower(name) '_capsule_decoder_noise'];
S = load(fullfile(cfg.repoRoot, 'tmp', stem, [stem '.mat']), 'OUT');
noise = S.OUT;
files = cellfun(@(p) load(p, 'OUT'), noise.readoutFiles, 'UniformOutput', false);
assert(all(cellfun(@(p) isequal(p.OUT.responseWindow,[300 500]), files)));
assert(isequal(noise.sampledWindows(1,:),[300 499]));
trial = double(noise.trial(:));
[~,~,group] = unique([noise.day(:),noise.stimulus(:)], 'rows');
[~,~,quartet] = unique(noise.quartet(:));
nQuartets = max(quartet);
stream = RandStream('mt19937ar','Seed',281126);
draw = randi(stream,nQuartets,nQuartets,5000);
fold = assignFolds(group,true(size(group)),5,stream);
assert(all(fold > 0) && isequal(unique(fold),(1:5)'));

areas = {'V1','V4','IT'};
tasks = {'Attention','Color'};
models = cell(3,2);
for task = 1:2
    for a = 1:3
        src = task + (a==3)*2;
        source = files{src}.OUT;
        area = areas{a};
        D = source.(area);
        V = struct();
        V.color = task == 2;
        V.it = a == 3;
        V.fixed = isfield(D,'trialScore');
        V.trial = double(D.trialIndex(:));
        if V.fixed
            assert(monkey=='F' && task==1 && a<3);
            V.label = 2*double(D.trialLabel(:))-1;
            V.stim = double(D.trialStimulus(:));
            V.q = double(D.trialQuartet(:));
            V.sites = double(D.sites(:));
            V.alignment = D.signByQuartet(:,V.q)';
            V.alphaGrid = source.alpha;
            V.numLambda = source.numLambda;
            V.lambdaRatio = source.lambdaRatio;
        else
            V.label = double(D.classLabel(:));
            V.stim = double(D.stimulus(:));
            V.q = double(D.quartet(:));
            V.sites = double(D.siteIndexGlobal(:));
            V.alphaGrid = source.alphaGrid;
            V.numLambda = source.numLambda;
            V.lambdaRatio = source.lambdaRatio;
            if V.color
                V.targetColor = double(D.targetColor(:));
                if V.it
                    V.colorDirectionDegByQuartet = D.colorDirectionDegByQuartet;
                    V.localColorContrastZByQuartetSite = zscoreGeometry( ...
                        double(D.localColorContrastBySiteQuartet'));
                else
                    V.alignment = V.label .* double(D.colorRole) .* double(D.availability);
                end
            elseif V.it
                assert(strcmpi(source.alignmentMode,'rfRole'));
                V.alignment = double(D.fullDataAlignmentByQuartetSite(V.q,:));
            else
                G = legacy.OUT.(area);
                [hasSites,loc] = ismember(V.sites,double(G.siteIndexGlobal(:)));
                [hasTrials,rows] = ismember(V.trial,double(G.trialIndex(:)));
                assert(all(hasSites) && all(hasTrials));
                V.alignment = double(G.canonicalSign(rows,loc)) .* double(G.availability(rows,loc));
            end
        end
        keep = ~ismember(V.sites, excludeSites);
        V.sites = V.sites(keep);
        if isfield(V,'localColorContrastZByQuartetSite')
            V.localColorContrastZByQuartetSite = V.localColorContrastZByQuartetSite(:,keep);
        end
        if isfield(V,'alignment')
            V.alignment = V.alignment(:,keep);
            [~,first,q] = unique(V.q);
            assert(isequal(V.alignment,V.alignment(first(q),:)), ...
                'Expected a geometry-only alignment constant within the quartet.');
        end
        assert(numel(unique(V.trial)) == numel(V.trial));
        [found,V.testRows] = ismember(trial,V.trial);
        assert(all(found) && isequal(V.stim(V.testRows),double(noise.stimulus(:))) ...
            && isequal(V.q(V.testRows),double(noise.quartet(:))));
        V.fold = zeros(size(V.trial));
        V.fold(V.testRows) = fold;
        V.file = noise.readoutFiles{src};
        models{a,task} = V;
    end
end

allSites = unique(cell2mat(cellfun(@(v) v.sites,models(:),'UniformOutput',false)));
allTrials = unique(cell2mat(cellfun(@(v) v.trial,models(:),'UniformOutput',false)));
dataDir = fullfile(cfg.dataRoot,folder);
info = load(fullfile(dataDir,'ObjAtt_lines_MUA_trials.mat'),'ALLMAT','tb');
samples = find(info.tb >= 300 & info.tb <= 500);
assert(isequal(reshape(info.tb(samples([1 end])),1,[]),[300 499]));
assert(all(info.ALLMAT(allTrials,9)==1));
fprintf('%s: reading late responses for %d sites, %d trials.\n',name,numel(allSites),numel(allTrials));
if ~isfolder(outputDir); mkdir(outputDir); end
preparedFile = fullfile(outputDir,['late_means_' monkey '.mat']);
if isPooled || (~isfile(preparedFile) && ~isempty(excludeSites))
    preparedFile = fullfile(cfg.repoRoot,'tmp','fig2_capsule_decoder_accuracy_cv', ...
        ['late_means_' monkey '.mat']);
end
if isfile(preparedFile)
    P = load(preparedFile,'response','allSites','allTrials','samples');
    [found,columns] = ismember(allSites,P.allSites);
    assert(all(found) && isequal(P.allTrials,allTrials) && isequal(P.samples,samples));
    response = P.response(:,columns);
else
    response = read_capsule_trial_means(fullfile(dataDir,'ObjAtt_lines_normMUA.mat'), ...
        allSites, allTrials, samples);
end
assert(all(isfinite(response(:))));
if isequal(jobs,0)
    save(preparedFile,'response','allSites','allTrials','samples');
    T = table();
    return
end
C = load(fullfile(cfg.resultsDir,'Capsule_abspeak_normalization', ...
    ['ObjAtt_lines_abspeak_factors_' name '.mat']),'C');
bad = site_session_exclusions(monkey);
T = table();
if isPooled
    if useBlockBaseline
        B = load(baselineFile,'trial','sites','baseline');
        [found,columns] = ismember(allSites,double(B.sites));
        assert(isequal(double(B.trial),allTrials) && all(found));
        B.baseline = B.baseline(:,columns);
        assert(isequal(size(B.baseline),size(response)) && all(isfinite(B.baseline(:))));
    end
    for job = jobs
        task = job-6;
        blocks = models(:,task);
        for a = 1:numel(blocks)
            blocks{a} = addResponse(blocks{a},response,allTrials,allSites, ...
                info.ALLMAT,dayCol,C.C,bad,noise.day(:));
            if useBlockBaseline
                V = blocks{a};
                [~,r] = ismember(V.trial,allTrials);
                [~,c] = ismember(V.sites,allSites);
                V.prestimulusResponse = double(B.baseline(r,c));
                day = double(info.ALLMAT(V.trial,dayCol));
                % Figaro's correct trial export has session IDs but no block IDs.
                acquisitionGroup = day;
                if monkey=='N'
                    acquisitionGroup = double(info.ALLMAT(V.trial,10));
                end
                [V.blockKeys,~,V.block] = unique([day,acquisitionGroup],'rows');
                if V.it
                    [found,k] = ismember(day,C.C.dayIds);
                    assert(all(found));
                    V.prestimulusResponse = V.prestimulusResponse .* double(C.C.factor(V.sites,k))';
                end
                blocks{a} = V;
            end
        end
        fitPooled(blocks,trial,fold,quartet,group,samples,C.C,bad, ...
            testFolds,monkey,tasks{task},areas,job,outputDir);
    end
    return
end
prediction = struct();
for task = 1:2
    for a = 1:3
        job = a+3*(task-1);
        if ~ismember(job,jobs); continue; end
        V = addResponse(models{a,task},response,allTrials,allSites, ...
            info.ALLMAT,dayCol,C.C,bad,noise.day(:));
        fitStream = RandStream('mt19937ar','Seed',281126+job);
        [score,fit] = heldOutScores(V,fitStream,testFolds);
        score = score(V.testRows);
        label = V.label(V.testRows);
        area = areas{a}; decoder = tasks{task};
        prediction.(decoder).(area) = struct('score',score,'label',label,'fit',fit);
        if ~isequal(testFolds,1:5); continue; end
        [accuracy,sem] = bootstrapAccuracy(quartet,draw,label,score);
        fprintf('%s %s %s: %.2f +/- %.2f%% (N=%d).\n', ...
            name,area,decoder,100*accuracy,100*sem,numel(score));
        row = table(string(monkey),string(area),string(decoder), ...
            100*accuracy,100*sem,numel(score),nQuartets,numel(V.sites),string(V.file), ...
            'VariableNames',{'Monkey','Area','Decoder','BalancedAccuracyPct', ...
            'QuartetBootstrapSEMPP','Trials','Quartets','Sites','DecoderFile'});
        T = [T;row]; %#ok<AGROW>
    end
end
result = fullfile(outputDir,['Fig2_capsule_decoder_accuracy_CV_' monkey]);
if ~isequal(jobs,1:6); result = [result sprintf('_part%d',jobs)]; end
if isequal(testFolds,1:5)
    assert(height(T)==numel(jobs));
    writetable(T,[result '.csv']);
else
    result = [result sprintf('_fold%d',testFolds)];
end
save([result '.mat'],'T','prediction','fold','trial','quartet','group','draw');
end

function V = addResponse(V,response,allTrials,allSites,ALLMAT,dayCol,C,bad,testDay)
[~,r] = ismember(V.trial,allTrials);
[~,c] = ismember(V.sites,allSites);
day = double(ALLMAT(V.trial,dayCol));
assert(isequal(V.stim,double(ALLMAT(V.trial,1))));
assert(isequal(day(V.testRows),double(testDay)));
V.normalizedResponse = response(r,c);
if V.it
    [found,idx] = ismember(day,C.dayIds);
    assert(all(found));
    factor = double(C.factor(V.sites,idx))';
    assert(all(isfinite(factor(:)) & factor(:)~=0));
    V.normalizedResponse = V.normalizedResponse .* factor;
end
% Site-constant offsets cancel in centering and scales in standardization.
V.classLabel = V.label;
V.quartet = V.q;
V.scoreMask = true(size(V.normalizedResponse));
for b = 1:height(bad)
    V.scoreMask(day==bad.day(b),V.sites==bad.siteGlobal(b)) = false;
end
end

function fitPooled(blocks,trial,fold,quartet,group,samples,C,bad, ...
                   testFolds,monkey,decoder,areas,job,outputDir)
P.trial = blocks{1}.trial;
for a = 2:numel(blocks)
    P.trial = intersect(P.trial,blocks{a}.trial);
end
for a = 1:numel(blocks)
    V = blocks{a};
    [found,V.pooledRows] = ismember(P.trial,V.trial);
    assert(all(found));
    [~,V.pooledIndex] = ismember(V.trial,P.trial);
    blocks{a} = V;
    if a==1
        P.stim = V.stim(V.pooledRows);
        P.label = V.label(V.pooledRows);
        P.q = V.q(V.pooledRows);
        P.scoreMask = V.scoreMask(V.pooledRows,:);
    else
        assert(isequal(V.stim(V.pooledRows),P.stim) && ...
            isequal(V.label(V.pooledRows),P.label) && isequal(V.q(V.pooledRows),P.q));
        P.scoreMask = [P.scoreMask V.scoreMask(V.pooledRows,:)];
    end
end
P.alphaGrid = blocks{end}.alphaGrid;
P.lambdaRatio = blocks{end}.lambdaRatio;
P.numLambda = blocks{end}.numLambda;
P.sites = vertcat(blocks{1}.sites,blocks{2}.sites,blocks{3}.sites);
assert(numel(unique(P.sites))==numel(P.sites));
[found,testRows] = ismember(trial,P.trial);
assert(all(found));
P.fold = zeros(size(P.trial));
P.fold(testRows) = fold;
stream = RandStream('mt19937ar','Seed',281126+job);
features = @(fitRows) pooledFeatures(blocks,fitRows);
fprintf('%s %s: %d eligible correct trials shared by all areas; %d candidates.\n', ...
    monkey,decoder,numel(P.trial),numel(P.sites));
for f = 1:max(testFolds)
    isTest = P.fold==f;
    train = ~isTest;
    inner = assignFolds(P.stim,train,3,stream);
    if ~ismember(f,testFolds); continue; end
    [X,prep] = pooledFeatures(blocks,train);
    [w,b,lambda,alpha] = selectAndFit(P,train,inner,X,features);
    rows = testRows(fold==f);
    score = (X(rows,:).*P.scoreMask(rows,:))*w+b;
    assert(all(isfinite(score)) && ~any(ismember(P.trial(rows),P.trial(train))));
    OUT = struct('monkey',monkey,'decoder',decoder,'areas',{areas}, ...
        'trial',trial,'fold',fold,'quartet',quartet,'group',group,'testFold',f, ...
        'testTrial',P.trial(rows),'label',P.label(rows),'score',score, ...
        'trainingTrial',P.trial(train),'nEligible',numel(P.trial), ...
        'siteGlobal',P.sites,'weights',w,'intercept',b, ...
        'alpha',alpha,'lambda',lambda,'responseWindowMs',[300 500], ...
        'sampleIndex',samples,'preprocessing',{prep}, ...
        'siteDayExclusions',bad,'correctionDayIDs',C.dayIds, ...
        'itCorrectionFactors',C.factor(blocks{3}.sites,:));
    file = fullfile(outputDir,sprintf('Capsule_pooled_%s_%s_fold%d.mat',monkey,lower(decoder),f));
    save(file,'OUT','-v7');
    fprintf('  Fold %d: %d train, %d test, %d nonzero, %.2f%% balanced accuracy.\n', ...
        f,nnz(train),numel(rows),nnz(w),100*balancedAccuracy(P.label(rows),score));
end
end

function [X,prep] = pooledFeatures(blocks,train)
responses = cell(1,numel(blocks));
prep = cell(size(responses));
for a = 1:numel(blocks)
    V = blocks{a};
    % Other eligible correct trials can inform area preprocessing, but no
    % pooled validation or test trial enters any of the area transforms.
    blocked = V.pooledIndex > 0;
    blocked(blocked) = ~train(V.pooledIndex(blocked));
    if nargout > 1
        [block,prep{a}] = foldFeatures(V,~blocked);
        prep{a}.siteGlobal = V.sites;
        prep{a}.trainingTrial = V.trial(~blocked);
        [stim,first] = unique(V.stim);
        prep{a}.stimulus = stim;
        prep{a}.stimulusQuartet = V.q(first);
        prep{a}.stimulusClass = V.label(first);
        prep{a}.sourceFile = V.file;
    else
        block = foldFeatures(V,~blocked);
    end
    responses{a} = block(V.pooledRows,:);
end
X = [responses{:}];
end

function [scores,fit] = heldOutScores(V,stream,testFolds)
scores = nan(size(V.trial));
fit = nan(5,4);
for f = 1:max(testFolds)
    test = V.fold==f;
    train = ~test;
    if ~V.fixed; inner = assignFolds(V.stim,train,3,stream); end
    if ~ismember(f,testFolds); continue; end
    assert(any(test) && ~any(isfinite(scores(test))));
    X = foldFeatures(V,train);
    if V.fixed
        alpha = V.alphaGrid;
        [w,b,lambda] = ordinaryPath(X(train,:),V.label(train),alpha, ...
            V.numLambda,V.lambdaRatio,false);
        j = 1;
    else
        [w,b,lambda,alpha] = selectAndFit(V,train,inner,X,@(r) foldFeatures(V,r));
        j = 1;
    end
    scores(test) = (X(test,:).*V.scoreMask(test,:))*w(:,j) + b(j);
    fit(f,:) = [nnz(test),alpha,lambda(j),nnz(w(:,j))];
    fprintf('  Fold %d: %d tested, alpha %.2g, %d nonzero.\n',f,nnz(test),alpha,nnz(w(:,j)));
end
assert(isequal(isfinite(scores),ismember(V.fold,testFolds)));
end

function [w,b,lambda,alpha] = selectAndFit(V,train,inner,X,features)
frac = logspace(log10(V.lambdaRatio),0,V.numLambda);
acc = nan(numel(V.alphaGrid),numel(frac),3);
nonzero = acc;
hits = zeros(numel(V.alphaGrid),numel(frac));
for i = 1:3
    validation = inner==i;
    fitRows = train & ~validation;
    Xi = features(fitRows);
    for h = 1:numel(V.alphaGrid)
        [wi,bi] = fractionalPath(Xi(fitRows,:),V.label(fitRows),V.alphaGrid(h),frac);
        si = (Xi(validation,:).*V.scoreMask(validation,:))*wi + bi;
        hit = (si>=0)==(V.label(validation)==1);
        acc(h,:,i) = mean(hit,1);
        hits(h,:) = hits(h,:) + sum(hit,1);
        nonzero(h,:,i) = sum(abs(wi)>1e-8.*max(1,max(abs(wi),[],1)),1);
    end
end
meanAcc = hits/nnz(inner>0);
[peak,k] = max(meanAcc(:));
se = std(acc,0,3)/sqrt(3);
meanNonzero = mean(nonzero,3);
eligible = meanAcc>=peak-se(k) & meanNonzero>0;
if ~any(eligible(:)); eligible = meanNonzero>0; end
sparsest = min(meanNonzero(eligible));
options = find(eligible & abs(meanNonzero-sparsest)<1e-12);
[~,best] = max(meanAcc(options));
[h,jSelected] = ind2sub(size(meanAcc),options(best));
alpha = V.alphaGrid(h);
[w,b,lambda] = fractionalPath(X(train,:),V.label(train),alpha,frac(jSelected));
end

function [X,prep] = foldFeatures(V,train)
useBlockBaseline = isfield(V,'prestimulusResponse');
if useBlockBaseline
    offset = zeros(size(V.blockKeys,1),numel(V.sites));
    for k = 1:size(V.blockKeys,1)
        use = train & V.block==k;
        assert(any(use),'No correct calibration trials for acquisition block %d.',k);
        offset(k,:) = mean(V.prestimulusResponse(use,:),1);
    end
    V.normalizedResponse = V.normalizedResponse-offset(V.block,:);
end
if V.color && V.it
    opt = struct('VarianceFloorFraction',1e-3,'AllowNoWithinCellVariance',true);
    [X,tune] = capsule_it_color_fold_features(V,train,opt);
    if nargout > 1
        prep = struct('quartetMean',tune.quartetMeanResponse, ...
            'quartetAlignment',tune.alignmentByQuartetSite);
        if useBlockBaseline
            prep.blockKeys = V.blockKeys;
            prep.blockBaseline = offset;
        end
    end
    return
end
mu = nan(max(V.q),size(V.normalizedResponse,2));
for q = unique(V.q)'
    use = train & V.q==q;
    assert(any(use));
    if V.color
        cells = zeros(4,size(mu,2));
        for k = 1:4
            rows = use & V.label==(2*mod(k-1,2)-1) & V.targetColor==(2*(k>2)-1);
            assert(any(rows),'Missing training cell in quartet %d.',q);
            cells(k,:) = mean(V.normalizedResponse(rows,:),1);
        end
        mu(q,:) = mean(cells,1);
    else
        mu(q,:) = mean(V.normalizedResponse(use,:),1);
    end
end
X = (V.normalizedResponse-mu(V.q,:)).*V.alignment;
assert(all(isfinite(X(:))));
if nargout > 1
    [q,first] = unique(V.q);
    A = nan(size(mu));
    A(q,:) = V.alignment(first,:);
    prep = struct('quartetMean',mu,'quartetAlignment',A);
    if useBlockBaseline
        prep.blockKeys = V.blockKeys;
        prep.blockBaseline = offset;
    end
end
end

function [W,b,lambda] = ordinaryPath(X,y,alpha,n,ratio,balance)
active = std(X,0,1)>1e-8;
assert(nnz(active)>=2);
obs = ones(size(y));
if balance; obs = classWeights(y); end
[w,s] = lassoglm(X(:,active),y==1,'binomial','Alpha',alpha, ...
    'NumLambda',n,'LambdaRatio',ratio,'Weights',obs,'Standardize',true);
W = zeros(size(X,2),size(w,2));
W(active,:) = w;
b = s.Intercept;
lambda = s.Lambda;
end

function [W,b,lambda] = fractionalPath(X,y,alpha,fraction)
active = std(X,0,1)>1e-8;
assert(nnz(active)>=2);
obs = classWeights(y);
[~,s] = lassoglm(X(:,active),y==1,'binomial','Alpha',alpha, ...
    'NumLambda',2,'LambdaRatio',0.95,'Weights',obs,'Standardize',true);
lambda = max(s.Lambda)*fraction;
[w,s] = lassoglm(X(:,active),y==1,'binomial','Alpha',alpha, ...
    'Lambda',lambda,'Weights',obs,'Standardize',true);
assert(numel(s.Lambda)==numel(lambda) && max(abs(s.Lambda(:)-lambda(:))) < 1e-10);
W = zeros(size(X,2),size(w,2));
W(active,:) = w;
b = s.Intercept;
end

function w = classWeights(y)
assert(all(ismember([-1 1],y)));
w = ones(size(y));
for k = [-1 1]; w(y==k) = numel(y)/(2*nnz(y==k)); end
end

function z = zscoreGeometry(x)
z = nan(size(x));
for k = 1:size(x,2)
    good = isfinite(x(:,k));
    if nnz(good)<2; continue; end
    v = x(good,k);
    if std(v)>0; z(good,k) = (v-mean(v))/std(v); end
end
end

function fold = assignFolds(group,use,k,stream)
fold = zeros(size(group));
for g = unique(group(use))'
    idx = find(use & group==g);
    if numel(idx)<2; continue; end
    order = randperm(stream,numel(idx));
    labels = randperm(stream,k);
    fold(idx(order)) = labels(1+mod(0:numel(idx)-1,k));
end
end

function acc = balancedAccuracy(label,score)
assert(all(ismember([-1 1],label)));
acc = 0.5*(mean(score(label==1,:)>=0,1)+mean(score(label==-1,:)<0,1));
end

function [acc,sem] = bootstrapAccuracy(q,draw,label,score)
acc = balancedAccuracy(label,score);
correct = (2*double(score>=0)-1)==label;
recall = nan(2,size(draw,2));
for k = 1:2
    use = label==2*k-3;
    n = accumarray(q,double(use),[size(draw,1) 1]);
    hit = accumarray(q,double(use & correct),[size(draw,1) 1]);
    recall(k,:) = sum(hit(draw),1)./sum(n(draw),1);
end
assert(all(isfinite(recall(:))));
sem = std(mean(recall,1));
end
