function OUT = Fit_Nilson_CompHalf_IT_Cue_Target_Latency(varargin)
% Compare cue- and target-half IT decoder timing on matched quartets.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'BootstrapSamples',500);
addParameter(p,'RandomSeed',261006);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

stem = 'nilson_comp_half_IT_cue_target_combined_paired_split_50';
inputFile = fullfile(char(opt.InputRoot),'metadata',[stem '.mat']);
assert(isfile(inputFile),'Run the paired cue/target IT decoder first.');
S = load(inputFile,'OUT');
D = S.OUT;
assert(isequal(D.informativeQuartets(:),find(D.foldByQuartet>0)));
cacheFile = fullfile(repoRoot,'results','NilsonCompHalfITDecode', ...
    'metadata','nilson_comp_half_IT_95sites_trial_response_25ms.mat');
C = load(cacheFile,'savedTrials','savedTime');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
m = matfile(trialFile);
info = double(m.ALLMAT);
info = info(C.savedTrials,:);
allQuartet = ceil(info(:,1)/4);
info = info(ismember(allQuartet,D.informativeQuartets),:);
quartet = ceil(info(:,1)/4);
stimulus = info(:,1);
timeMs = double(C.savedTime(:).');
assert(size(info,1)==size(D.timeScores,1) && ...
    numel(timeMs)==size(D.timeScores,2) && ...
    isequal(timeMs,-188:25:487));

% Equal stimulus weighting prevents unequal trial counts driving a quartet.
qEvidence = nan(149,numel(timeMs),2,2);
decoderModes = [3 1]; % Combined, then shape-only control.
for q = D.informativeQuartets(:).'
    for side = 1:2
        signLabel = 2*double(D.labels(:,side))-1;
        for mode = 1:2
            signedScore = double(D.timeScores(:,:,side,decoderModes(mode))) .* ...
                signLabel;
            byStimulus = nan(4,numel(timeMs));
            for j = 1:4
                rows = stimulus==4*(q-1)+j;
                assert(any(rows));
                byStimulus(j,:) = mean(signedScore(rows,:),1);
            end
            qEvidence(q,:,side,mode) = mean(byStimulus,1);
        end
    end
end
kindByQuartet = nan(149,1);
for q = D.informativeQuartets(:).'
    kindByQuartet(q) = unique(info(quartet==q,9));
end
qIntact = D.informativeQuartets(kindByQuartet(D.informativeQuartets)==0);
qChimera = D.informativeQuartets(kindByQuartet(D.informativeQuartets)==1);
assert(numel(qIntact)==78 && numel(qChimera)==30);

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
groupNames = {'pooled','chimera','intact'};
modeNames = {'combined','shape only'};
rows = cell(6,1);
traces = cell(6,1);
fitCurves = cell(6,1);
bootResults = cell(6,1);
entry = 0;
for group = 1:3
    for mode = 1:2
        entry = entry+1;
        Q = qEvidence(:,:,:,mode);
        curve = meanForGroup(Q,qIntact,qChimera,group);
        [normalized,~,~] = normalizeCurve(curve,timeMs);
        fit = fitPair(normalized,timeMs);
        assert(fit.exitflag>0 && all(isfinite(fit.summary.t50)));
        t50 = fit.summary.t50;
        bootstrap = nan(opt.BootstrapSamples,3);
        for b = 1:opt.BootstrapSamples
            a = qIntact(randi(numel(qIntact),numel(qIntact),1));
            c = qChimera(randi(numel(qChimera),numel(qChimera),1));
            sample = meanForGroup(Q,a,c,group);
            try
                [sample,~,~] = normalizeCurve(sample,timeMs);
                bootFit = fitPair(sample,timeMs);
                if bootFit.exitflag>0 && all(isfinite(bootFit.summary.t50))
                    pair = bootFit.summary.t50;
                    bootstrap(b,:) = [pair(1) pair(2) pair(2)-pair(1)];
                end
            catch
                % Record fit failure; the valid-fraction check below guards CI.
            end
        end
        valid = all(isfinite(bootstrap),2);
        assert(nnz(valid)>=0.8*opt.BootstrapSamples, ...
            'Too many bootstrap sigmoid fits failed.');
        ci = prctile(bootstrap(valid,:),[2.5 97.5],1);
        delta = t50(2)-t50(1);
        pTwoSided = min(1,2*min( ...
            (nnz(bootstrap(valid,3)>=0)+1)/(nnz(valid)+1), ...
            (nnz(bootstrap(valid,3)<=0)+1)/(nnz(valid)+1)));
        rows{entry} = table(string(groupNames{group}), ...
            string(modeNames{mode}),groupCount(group,qIntact,qChimera), ...
            t50(1),ci(1,1),ci(2,1),t50(2),ci(1,2),ci(2,2), ...
            delta,ci(1,3),ci(2,3),pTwoSided,fit.summary.tauShared(1), ...
            nnz(valid),'VariableNames',{'testSet','decoder', ...
            'nQuartets','cueT50Ms','cueCiLow','cueCiHigh', ...
            'targetT50Ms','targetCiLow','targetCiHigh', ...
            'targetMinusCueMs','differenceCiLow','differenceCiHigh', ...
            'bootstrapP','sharedTauMs','validBootstraps'});
        traces{entry} = normalized;
        fitCurves{entry} = fit.yFit;
        bootResults{entry} = bootstrap;
    end
end
summary = vertcat(rows{:});
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
outputStem = 'nilson_comp_half_IT_cue_target_latency_paired';
writetable(summary,fullfile(metadataDir,[outputStem '_summary.csv']));
plotResults(timeMs,traces,fitCurves,summary, ...
    fullfile(figureDir,[outputStem '.png']),[1 2]);
plotResults(timeMs,traces,fitCurves,summary, ...
    fullfile(figureDir,[outputStem '_intact.png']),3);
OUT = struct('summary',summary,'timeMs',timeMs,'qEvidence',qEvidence, ...
    'normalizedTraces',{traces},'fitCurves',{fitCurves}, ...
    'bootstrap',{bootResults},'qIntact',qIntact,'qChimera',qChimera, ...
    'sourceFile',inputFile,'options',opt, ...
    'method',['Signed held-out half-identity margins, four stimuli ' ...
    'equally weighted within each informative quartet. Pooled values ' ...
    'weight intact and chimera equally. Subtract pre-stimulus mean ' ...
    'and divide by 350-450 ms mean separately for cue and target. ' ...
    'Fit 80-450 ms sigmoids with shared tau and side-specific t50. ' ...
    'Paired quartet bootstrap is stratified by intact/chimera.']);
save(fullfile(metadataDir,[outputStem '.mat']),'OUT','-v7.3');
disp(summary);
end

function count = groupCount(group,qIntact,qChimera)
if group==1
    count = numel(qIntact)+numel(qChimera);
elseif group==2
    count = numel(qChimera);
else
    count = numel(qIntact);
end
end

function curve = meanForGroup(Q,qIntact,qChimera,group)
if group==1
    curve = (squeeze(mean(Q(qIntact,:,:),1)) + ...
        squeeze(mean(Q(qChimera,:,:),1)))/2;
elseif group==2
    curve = squeeze(mean(Q(qChimera,:,:),1));
else
    curve = squeeze(mean(Q(qIntact,:,:),1));
end
assert(isequal(size(curve),[size(Q,2) 2]));
end

function [curve,baseline,plateau] = normalizeCurve(curve,timeMs)
baseline = mean(curve(timeMs<0,:),1);
curve = curve-baseline;
plateau = mean(curve(timeMs>=350 & timeMs<450,:),1);
assert(all(plateau>0.01),'Decoder evidence did not rise reliably.');
curve = curve./plateau;
end

function fit = fitPair(curve,timeMs)
G = struct('groupMeanSigned',curve.', ...
    'timeWindows',[timeMs(:)-12.5 timeMs(:)+12.5]);
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',80,'fitEndMs',450,'smoothW',3, ...
    'plotMode','none','verbose',false);
end

function plotResults(timeMs,traces,fitCurves,summary,path,groupRows)
fig = figure('Color','w','Visible','off', ...
    'Position',[100 100 1100 380*numel(groupRows)]);
for i = 1:numel(groupRows)
    for mode = 1:2
        row = 2*(groupRows(i)-1)+mode;
        subplot(numel(groupRows),2,2*(i-1)+mode); hold on;
        colors = [0.22 0.43 0.78;0.85 0.34 0.22];
        for side = 1:2
            plot(timeMs,traces{row}(:,side),'-', ...
                'Color',colors(side,:),'LineWidth',1.5);
            plot(timeMs,fitCurves{row}(side,:),'--', ...
                'Color',colors(side,:),'LineWidth',2);
        end
        plot([0 0],[-0.2 1.4],'k:');
        xlim([-200 500]); ylim([-0.2 1.4]);
        xlabel('Time from stimulus onset (ms)');
        ylabel('Normalized signed decoder evidence');
        title(sprintf('%s | %s | target - cue %.0f ms', ...
            char(summary.testSet(row)),char(summary.decoder(row)), ...
            summary.targetMinusCueMs(row)));
        if i==1 && mode==2
            legend({'cue data','cue fit','target data','target fit'}, ...
                'Location','northwest');
        end
    end
end
saveas(fig,path); close(fig);
end
