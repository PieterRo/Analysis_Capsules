function OUT = Transfer_Nilson_CompHalf_IT_Half_Pairs_To_CompBack100(varargin)
% Apply the four frozen CompHalf IT half-pair decoders to CompBack100.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompBack100ITParts'));
parse(p,varargin{:});
opt = p.Results;

sourceFile = fullfile(repoRoot,'results','NilsonCompHalfITParts', ...
    'metadata','nilson_comp_half_IT_visible_half_pairs.mat');
selectionFile = fullfile(cfg.resultsRoot,'CompHalf','metadata', ...
    'comp_half_visual_responsiveness_object_windows_N.mat');
rfFile = fullfile(cfg.resultsRoot,'CompBack100','metadata', ...
    'comp_back100_rf_visible_object_N.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
assert(all(cellfun(@isfile,{sourceFile,selectionFile,rfFile, ...
    sessionFile,trialFile})),'A transfer input is missing.');
S = load(sourceFile,'OUT'); D = S.OUT;
S = load(selectionFile,'OUT'); selection = S.OUT.siteTable;
S = load(rfFile,'OUT'); RF = S.OUT;
S = load(sessionFile,'ALLMAT'); conditions = double(S.ALLMAT);
sites = double(D.sites(:));
assert(numel(sites)==95 && isequal(double(selection.site(sites)),sites) && ...
    all(selection.area(sites)=="IT") && ...
    isequal(size(RF.cueIndex),[80 2]) && ...
    isequal(size(conditions),[320 8]));
mu = double(selection.muSpont(sites));
sd = double(selection.sdSpont(sites));
assert(all(isfinite(mu)) && all(isfinite(sd) & sd>0));

% The same anatomical channel IDs are assumed to identify the same sites
% across sessions; their order and CompHalf feature scaling are preserved.
qCuePair = pairType(1+(RF.cueIndex~=[2 1]));
qTargetPair = pairType(3-(1+(RF.cueIndex~=[2 1])));
oppositePair = [2;1;4;3];
assert(isequal(qTargetPair,oppositePair(qCuePair)) && ...
    isequal(accumarray(qCuePair,1,[4 1]),[24;24;32;0]));
for q = 1:80
    rows = conditions(4*(q-1)+(1:4),:);
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        RF.cueIndex(q,rows(1,5))==rows(1,7));
end

M = matfile(trialFile);
trialInfo = double(M.ALLMAT);
timeMs = double(M.tb(1,:));
[nSites,nAllTrials,nTimes] = size(M,'ALLMUA');
assert(nSites==1024 && nTimes==700 && ...
    isequal(timeMs,-200:499) && ...
    size(trialInfo,1)==nAllTrials && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9));
stimulusAll = trialInfo(:,1);
correct = trialInfo(:,9)==1;
counts = accumarray(stimulusAll(correct),1,[320 1]);
eligible = find(all(reshape(counts,4,[]).'>=2,2));
assert(numel(eligible)==80,'CompBack100 quartet inclusion changed.');
use = correct & ismember(ceil(stimulusAll/4),eligible);
trialIds = find(use);
stimulus = stimulusAll(use);
quartet = ceil(stimulus/4);
foreground = conditions(stimulus,5);
foreground(conditions(stimulus,4)==1) = ...
    3-foreground(conditions(stimulus,4)==1);
label = foreground==2;
binTime = mean(reshape(timeMs,25,[]),1);
assert(isequal(binTime,double(D.timeMs)) && numel(binTime)==28);

binned = zeros(numel(trialIds),numel(sites),numel(binTime),'single');
for s = 1:numel(sites)
    raw = double(squeeze(M.ALLMUA(sites(s),:,:)));
    assert(isequal(size(raw),[nAllTrials nTimes]));
    raw = (raw(trialIds,:)-mu(s))/sd(s);
    average = mean(reshape(raw,numel(trialIds),25,[]),2,'omitnan');
    binned(:,s,:) = single(reshape(average,numel(trialIds),1,[]));
    if mod(s,20)==0 || s==numel(sites)
        fprintf('CompBack100 transfer: read %d/%d IT sites.\n',s,numel(sites));
    end
end
assert(all(isfinite(binned(:))));
for q = eligible.'
    rows = quartet==q;
    base = zeros(1,numel(sites),numel(binTime),'single');
    for j = 1:4
        base = base+mean(binned(rows & ...
            stimulus==4*(q-1)+j,:,:),1)/4;
    end
    binned(rows,:,:) = binned(rows,:,:) - base;
end

late = binTime>=300 & binTime<500;
X = double(mean(binned(:,:,late),3));
scoreTime = zeros(numel(trialIds),numel(binTime),4,'single');
scoreLate = zeros(numel(trialIds),4);
for decoder = 1:4
    for f = 1:5
        model = D.models{decoder,f};
        assert(numel(model.beta)==numel(sites));
        scoreLate(:,decoder) = scoreLate(:,decoder)+ ...
            evaluate(model,X)/5;
        for b = 1:numel(binTime)
            scoreTime(:,b,decoder) = ...
                scoreTime(:,b,decoder)+single(evaluate(model, ...
                double(binned(:,:,b)))/5);
        end
    end
end
qEvidence = nan(80,numel(binTime),2);
qAccuracy = nan(80,2);
qPreAccuracy = nan(80,2);
for q = eligible.'
    for side = 1:2
        if side==1; decoder = qCuePair(q);
        else; decoder = qTargetPair(q); end
        byStimulus = nan(4,numel(binTime));
        lateAcc = nan(4,1);
        preAcc = nan(4,1);
        for j = 1:4
            rows = stimulus==4*(q-1)+j;
            assert(nnz(rows)>=2 && numel(unique(label(rows)))==1);
            signLabel = 2*double(label(rows))-1;
            byStimulus(j,:) = mean(double(scoreTime(rows,:,decoder)).* ...
                signLabel,1);
            lateAcc(j) = mean((scoreLate(rows,decoder)>0)==label(rows));
            pre = mean(double(scoreTime(rows,binTime<0,decoder)),2);
            preAcc(j) = mean((pre>0)==label(rows));
        end
        qEvidence(q,:,side) = mean(byStimulus,1);
        qAccuracy(q,side) = mean(lateAcc);
        qPreAccuracy(q,side) = mean(preAcc);
    end
end
assert(all(isfinite(qEvidence(:))));
groups = {eligible,eligible(ismember(qCuePair(eligible),[1 2])), ...
    eligible(ismember(qCuePair(eligible),[3 4]))};
groupNames = ["all";"matched";"crossed"];
summary = table(groupNames,cellfun(@numel,groups).', ...
    zeros(3,1),zeros(3,1),zeros(3,1),zeros(3,1), ...
    'VariableNames',{'quartetSet','nQuartets','cueLateAccuracy', ...
    'targetLateAccuracy','cuePreAccuracy','targetPreAccuracy'});
for g = 1:3
    qs = groups{g};
    summary.cueLateAccuracy(g) = mean(qAccuracy(qs,1));
    summary.targetLateAccuracy(g) = mean(qAccuracy(qs,2));
    summary.cuePreAccuracy(g) = mean(qPreAccuracy(qs,1));
    summary.targetPreAccuracy(g) = mean(qPreAccuracy(qs,2));
end
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'nilson_comp_back100_IT_comp_half_half_pair_transfer';
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
OUT = struct('summary',summary,'qEvidence',qEvidence, ...
    'qAccuracy',qAccuracy,'qPreAccuracy',qPreAccuracy, ...
    'qCuePair',qCuePair,'qTargetPair',qTargetPair, ...
    'eligibleQuartets',eligible,'timeMs',binTime,'sites',sites, ...
    'trialIds',trialIds,'sourceDecoder',sourceFile, ...
    'sourceSession',sessionFile,'sourceTrials',trialFile, ...
    'method',['Frozen five-fold CompHalf decoder ensemble on the same ' ...
    'IT channel IDs; CompHalf spontaneous normalization followed by ' ...
    'within-quartet centering. Equal stimulus weighting and correct ' ...
    'trials only. No CompBack100 decoder fitting.']);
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
