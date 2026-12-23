function OUT = Audit_Figaro_CompHalf_IT_Block_Baseline(varargin)
% Audit whether blockwise spontaneous shifts can contribute to IT decoding.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(repoRoot,'results','FigaroCompHalfITParts'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','FigaroCompHalfITParts'));
parse(p,varargin{:});
opt = p.Results;

root = char(opt.InputRoot);
cacheFile = fullfile(root,'metadata', ...
    'figaro_comp_half_IT_trial_response_25ms.mat');
decoderFile = fullfile(root,'metadata', ...
    'figaro_comp_half_IT_attended_parts_factorial.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
logsDir = fullfile(cfg.dataRoot,'Figaro','logs','comp_half');
assert(all(cellfun(@isfile,{cacheFile,decoderFile,trialFile})));
C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
S = load(decoderFile,'OUT'); D = S.OUT;
M = matfile(trialFile);
info = double(M.ALLMAT);
assert(isequal(C.savedSites,D.sites) && ...
    isequal(C.savedTrials,D.trialIds) && ...
    isequal(C.savedTime,D.timeMs));

block = nan(size(info,1),1);
blockNames = strings(7,1);
blockCounts = zeros(7,1);
dates = {'20240507','20240508'};
dayCodes = [9 10];
nextBlock = 0;
for day = 1:2
    files = dir(fullfile(logsDir,sprintf( ...
        'ObjAtt_Shapes_comp_half_monkeyF_%s_B*.mat',dates{day})));
    assert(numel(files)==day+2);
    [~,order] = sort({files.name});
    files = files(order);
    logged = zeros(0,10);
    loggedBlock = zeros(0,1);
    for k = 1:numel(files)
        nextBlock = nextBlock+1;
        L = load(fullfile(logsDir,files(k).name),'MAT');
        correct = double(L.MAT(L.MAT(:,10)==1,:));
        logged = [logged;correct]; %#ok<AGROW>
        loggedBlock = [loggedBlock;repmat(nextBlock,size(correct,1),1)]; %#ok<AGROW>
        blockNames(nextBlock) = string(files(k).name);
        blockCounts(nextBlock) = size(correct,1);
    end
    exported = find(info(:,11)==dayCodes(day));
    assert(isequal(logged,info(exported,1:10)), ...
        'Trial order does not match the recording logs.');
    block(exported) = loggedBlock;
end
assert(nextBlock==7 && all(isfinite(block)) && ...
    all(info(C.savedTrials,10)==1));

trialBlock = block(C.savedTrials);
stimulus = info(C.savedTrials,1);
quartet = ceil(stimulus/4);
T = D.sourceAudit.stimuli;
frontLabel = T.foregroundClass(stimulus)==2;
backLabel = xor(frontLabel,T.animalSet(stimulus)==1);
labels = [frontLabel backLabel];
pre = double(mean(C.binned(:,:,C.savedTime<0),3));
blockMean = nan(7,numel(C.savedSites));
blockSem = nan(7,numel(C.savedSites));
for b = 1:7
    rows = trialBlock==b;
    blockMean(b,:) = mean(pre(rows,:),1);
    blockSem(b,:) = std(pre(rows,:),0,1)/sqrt(nnz(rows));
end
siteRange = max(blockMean,[],1)-min(blockMean,[],1);
siteTable = table(C.savedSites(:),siteRange(:), ...
    blockMean.',blockSem.', ...
    'VariableNames',{'site','blockMeanRangeSD','blockMeanSD','blockSemSD'});

labelCounts = zeros(7,4);
for b = 1:7
    for decoder = 1:2
        labelCounts(b,2*decoder-1) = ...
            nnz(trialBlock==b & ~labels(:,decoder));
        labelCounts(b,2*decoder) = ...
            nnz(trialBlock==b & labels(:,decoder));
    end
end
blockTable = table((1:7).',blockNames,blockCounts, ...
    labelCounts(:,1),labelCounts(:,2), ...
    labelCounts(:,3),labelCounts(:,4), ...
    'VariableNames',{'block','file','nTrials', ...
    'frontCrocodile','frontMonkey','backCrocodile','backMonkey'});

% Substitute each trial's block mean for its response, then apply the
% decoder's original quartet centering and held-out fold weights.
pseudo = blockMean(trialBlock,:);
for q = D.eligibleQuartets(:).'
    rows = quartet==q;
    base = zeros(1,size(pseudo,2));
    for j = 1:4
        base = base+mean(pseudo(rows & stimulus==4*(q-1)+j,:),1)/4;
    end
    pseudo(rows,:) = pseudo(rows,:)-base;
end
pseudoScore = nan(numel(stimulus),2);
for decoder = 1:2
    for f = 1:5
        rows = D.foldByQuartet(quartet)==f;
        model = D.models{decoder,f};
        pseudoScore(rows,decoder) = ...
            ((pseudo(rows,:)-model.center)./model.scale)* ...
            model.beta+model.intercept;
    end
end
qPseudo = nan(57,2);
for q = D.eligibleQuartets(:).'
    for decoder = 1:2
        byStimulus = nan(4,1);
        for j = 1:4
            rows = stimulus==4*(q-1)+j;
            byStimulus(j) = mean(pseudoScore(rows,decoder).* ...
                (2*double(labels(rows,decoder))-1));
        end
        qPseudo(q,decoder) = mean(byStimulus);
    end
end
late = D.timeMs>=300 & D.timeMs<500;
qActual = squeeze(mean(D.qDecoderEvidence(:,late,:),2));
q = D.eligibleQuartets(:);
evidenceTable = table(q,qActual(q,1),qActual(q,2), ...
    qPseudo(q,1),qPseudo(q,2), ...
    'VariableNames',{'quartet','actualFront','actualBack', ...
    'blockOnlyFront','blockOnlyBack'});

outDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(outDir); mkdir(outDir); end
writetable(siteTable,fullfile(outDir, ...
    'figaro_comp_half_IT_block_baseline_sites.csv'));
writetable(blockTable,fullfile(outDir, ...
    'figaro_comp_half_IT_block_baseline_blocks.csv'));
writetable(evidenceTable,fullfile(outDir, ...
    'figaro_comp_half_IT_block_baseline_evidence.csv'));
OUT = struct('siteTable',siteTable,'blockTable',blockTable, ...
    'evidenceTable',evidenceTable,'trialBlock',block, ...
    'siteRangeSD',siteRange,'sourceDecoder',decoderFile);
save(fullfile(outDir,'figaro_comp_half_IT_block_baseline_audit.mat'), ...
    'OUT','-v7.3');
fprintf('IT block mean range (spontaneous SD): median %.3f, 90th %.3f, max %.3f.\n', ...
    median(siteRange),prctile(siteRange,90),max(siteRange));
fprintf('Mean signed evidence: actual front %.4f, back %.4f; block-only front %.4f, back %.4f.\n', ...
    mean(qActual(q,1)),mean(qActual(q,2)), ...
    mean(qPseudo(q,1)),mean(qPseudo(q,2)));
disp(blockTable(:,[1 3:7]));
end
