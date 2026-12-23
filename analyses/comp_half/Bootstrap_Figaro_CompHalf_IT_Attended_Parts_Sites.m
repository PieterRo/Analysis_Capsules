function OUT = Bootstrap_Figaro_CompHalf_IT_Attended_Parts_Sites(varargin)
% Resample IT sites, refit on all trials, and score those same trials.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
p = inputParser;
addParameter(p,'InputRoot',fullfile(repoRoot,'results','FigaroCompHalfITParts'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','FigaroCompHalfITParts'));
addParameter(p,'BootstrapSamples',500);
addParameter(p,'RandomSeed',261014);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

root = char(opt.InputRoot);
cacheFile = fullfile(root,'metadata', ...
    'figaro_comp_half_IT_trial_response_25ms.mat');
auditFile = fullfile(root,'metadata', ...
    'figaro_comp_half_IT_block_baseline_audit.mat');
decoderFile = fullfile(root,'metadata', ...
    'figaro_comp_half_IT_attended_parts_factorial_block_corrected.mat');
assert(all(cellfun(@isfile,{cacheFile,auditFile,decoderFile})));
C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
A = load(auditFile,'OUT'); A = A.OUT;
S = load(decoderFile,'OUT'); D = S.OUT;
assert(isequal(C.savedSites,D.sites) && ...
    isequal(C.savedTrials,D.trialIds) && ...
    isequal(C.savedTime,D.timeMs) && ...
    isequal(A.siteTable.site,D.sites));

cfg = config();
M = matfile(fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat'));
info = double(M.ALLMAT);
stimulus = info(C.savedTrials,1);
quartet = ceil(stimulus/4);
T = D.sourceAudit.stimuli;
animalSet = T.animalSet(stimulus);
foreground = T.foregroundClass(stimulus);
frontLabel = foreground==2;
backLabel = xor(frontLabel,animalSet==1);
labels = [frontLabel backLabel];
frontAtCue = false(numel(stimulus),1);
frontAtCue(foreground==1) = ...
    T.crocodileAtCue(stimulus(foreground==1))=="front";
frontAtCue(foreground==2) = ...
    T.monkeyAtCue(stimulus(foreground==2))=="front";
stratum = 2*(2*animalSet+foreground-1)+1+double(frontAtCue);
assert(isequal(size(C.binned), ...
    [numel(stimulus) numel(D.sites) numel(D.timeMs)]) && ...
    numel(unique(stratum))==8);

trialBlock = A.trialBlock(C.savedTrials);
blockMean = single(A.siteTable.blockMeanSD.');
bins = C.binned-blockMean(trialBlock,:);
for q = D.eligibleQuartets(:).'
    rows = quartet==q;
    base = zeros(1,numel(D.sites),numel(D.timeMs),'single');
    for j = 1:4
        base = base+mean(bins(rows & ...
            stimulus==4*(q-1)+j,:,:),1)/4;
    end
    bins(rows,:,:) = bins(rows,:,:)-base;
end
late = D.timeMs>=300 & D.timeMs<500;
X = double(mean(bins(:,:,late),3));
flat = reshape(permute(bins,[1 3 2]),[],numel(D.sites));
clear bins;
weights = trialWeights(stimulus,stratum);
lambda = [D.fullModels{1}.lambda D.fullModels{2}.lambda];
matched = D.matchedQuartets(:);
cuePair = T.cueDecoder(1:4:end);
kind = T.animalSet(4*(matched-1)+1);
intact = matched(kind==0);
chimera = matched(kind==1);
assert(numel(matched)==30 && numel(intact)==18 && ...
    numel(chimera)==12);

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
nBoot = opt.BootstrapSamples;
accuracy = nan(nBoot+1,2);
matchedAccuracy = nan(nBoot+1,2);
t50 = nan(nBoot+1,3,2);
lag = nan(nBoot+1,3);
rawCurve = nan(nBoot+1,numel(D.timeMs),2,3);
normalizedCurve = nan(nBoot+1,numel(D.timeMs),2,3);
fitCurve = nan(nBoot+1,numel(D.timeMs),2,3);
for b = 0:nBoot
    if b==0
        draw = 1:numel(D.sites);
    else
        draw = randi(numel(D.sites),numel(D.sites),1);
    end
    coef = zeros(numel(draw),2);
    bias = zeros(1,2);
    for decoder = 1:2
        model = fitRidge(X(:,draw),labels(:,decoder), ...
            weights,lambda(decoder));
        if b==0
            reference = D.fullModels{decoder};
            assert(max(abs(model.beta-reference.beta))<1e-8 && ...
                max(abs(model.center-reference.center))<1e-8 && ...
                max(abs(model.scale-reference.scale))<1e-8 && ...
                abs(model.intercept-reference.intercept)<1e-8, ...
                'All-site refit differs from the saved full-data model.');
        end
        coef(:,decoder) = model.beta./model.scale.';
        bias(decoder) = model.intercept-model.center*coef(:,decoder);
    end
    lateScore = X(:,draw)*coef+bias;
    timeScore = reshape(double(flat(:,draw))*coef+bias, ...
        numel(stimulus),numel(D.timeMs),2);
    [qAccuracy,qCueAccuracy,qEvidence] = quartetSummaries( ...
        lateScore,timeScore,labels,stimulus,matched, ...
        D.eligibleQuartets,cuePair);
    accuracy(b+1,:) = mean(qAccuracy(D.eligibleQuartets,:),1);
    matchedAccuracy(b+1,:) = mean(qCueAccuracy(matched,:),1);
    for g = 1:3
        curve = meanForGroup(qEvidence,intact,chimera,g);
        rawCurve(b+1,:,:,g) = curve;
        try
            normalized = normalizeCurve(curve,D.timeMs);
            fit = fitPair(normalized,D.timeMs);
            if fit.exitflag>0 && all(isfinite(fit.summary.t50))
                normalizedCurve(b+1,:,:,g) = normalized;
                fitCurve(b+1,:,:,g) = fit.yFit.';
                t50(b+1,g,:) = fit.summary.t50;
                lag(b+1,g) = diff(fit.summary.t50);
            end
        catch
            % Weak site samples do not provide an interpretable latency.
        end
    end
    if mod(b,25)==0 || b==nBoot
        fprintf('Figaro corrected full-data site bootstrap %d/%d.\n',b,nBoot);
    end
end

ciAccuracy = prctile(accuracy(2:end,:),[2.5 97.5],1);
ciMatched = prctile(matchedAccuracy(2:end,:),[2.5 97.5],1);
valid = isfinite(lag(2:end,:));
ciLag = nan(2,3);
pLag = nan(1,3);
for g = 1:3
    if nnz(valid(:,g))>=0.8*nBoot
        validRows = find(valid(:,g))+1;
        values = lag(validRows,g);
        ciLag(:,g) = prctile(values,[2.5 97.5]);
        pLag(g) = min(1,2*min( ...
            (nnz(values>=0)+1)/(numel(values)+1), ...
            (nnz(values<=0)+1)/(numel(values)+1)));
    end
end

summary = table(["front";"back"],accuracy(1,:).', ...
    ciAccuracy(1,:).',ciAccuracy(2,:).', ...
    'VariableNames',{'decoder','fullDataAccuracy', ...
    'siteBootstrapCiLow','siteBootstrapCiHigh'});
latency = table(["pooled";"intact";"chimera"], ...
    lag(1,:).',ciLag(1,:).',ciLag(2,:).',pLag(:), ...
    sum(valid,1).','VariableNames',{'animalSet', ...
    'fullDataTargetMinusCueMs','siteCiLow','siteCiHigh', ...
    'siteBootstrapP','validSiteBootstraps'});
outDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(outDir); mkdir(outDir); end
stem = 'figaro_comp_half_IT_attended_parts_site_bootstrap_block_corrected';
writetable(summary,fullfile(outDir,[stem '_accuracy.csv']));
writetable(latency,fullfile(outDir,[stem '_latency.csv']));
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(figureDir); mkdir(figureDir); end
figureFile = fullfile(figureDir,[stem '.png']);
plotResults(D.timeMs,rawCurve(:,:,:,1),latency,nBoot,figureFile);
fitFigureFile = fullfile(figureDir,[stem '_fits.png']);
plotThreeGroups(D.timeMs,rawCurve,normalizedCurve, ...
    fitCurve,latency,intact,chimera,nBoot,fitFigureFile);
OUT = struct('accuracy',summary,'latency',latency, ...
    'matchedFullDataAccuracy',matchedAccuracy(1,:), ...
    'matchedSiteCi',ciMatched,'siteAccuracySamples',accuracy, ...
    'siteMatchedAccuracySamples',matchedAccuracy, ...
    'siteT50Samples',t50,'siteLagSamples',lag, ...
    'rawCurves',rawCurve,'normalizedCurves',normalizedCurve, ...
    'fitCurves',fitCurve,'timeMs',D.timeMs, ...
    'fixedLambda',lambda,'sourceDecoder',decoderFile, ...
    'figureFile',figureFile,'fitFigureFile',fitFigureFile, ...
    'options',opt,'method',['Sites sampled with replacement as paired ' ...
    'front/back feature sets; fixed decoder penalties; all 57 quartets ' ...
    'used for both training and scoring. No quartet holdout or quartet ' ...
    'resampling. Baseline corrected per recording block. Timing uses ' ...
    'the same 30 matched quartets and shared-tau fit.']);
save(fullfile(outDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
disp(latency);
end

function w = trialWeights(stimulus,stratum)
counts = accumarray(stimulus,1,[228 1]);
w = 1./counts(stimulus);
for k = 1:8
    rows = stratum==k;
    assert(any(rows));
    w(rows) = w(rows)/(8*sum(w(rows)));
end
end

function model = fitRidge(X,y,w,lambda)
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
    'intercept',intercept,'beta',beta);
end

function [qAccuracy,qCueAccuracy,qEvidence] = quartetSummaries( ...
    lateScore,timeScore,labels,stimulus,matched,eligible,cuePair)
nTime = size(timeScore,2);
qAccuracy = nan(57,2);
qCueAccuracy = nan(57,2);
qEvidence = nan(57,nTime,2);
for q = eligible(:).'
    for decoder = 1:2
        stimulusAccuracy = nan(4,1);
        stimulusEvidence = nan(4,nTime);
        for j = 1:4
            rows = stimulus==4*(q-1)+j;
            stimulusAccuracy(j) = mean( ...
                (lateScore(rows,decoder)>0)==labels(rows,decoder));
            if ismember(q,matched)
                signed = 2*double(labels(rows,decoder))-1;
                stimulusEvidence(j,:) = mean( ...
                    timeScore(rows,:,decoder).*signed,1);
            end
        end
        qAccuracy(q,decoder) = mean(stimulusAccuracy);
        if ismember(q,matched)
            qEvidence(q,:,decoder) = mean(stimulusEvidence,1);
        end
    end
end
for q = matched(:).'
    cueDecoder = 1+(cuePair(q)==2);
    qCueAccuracy(q,:) = qAccuracy(q,[cueDecoder 3-cueDecoder]);
    qEvidence(q,:,1:2) = qEvidence(q,:,[cueDecoder 3-cueDecoder]);
end
end

function curve = meanForGroup(Q,intact,chimera,group)
if group==1
    curve = (squeeze(mean(Q(intact,:,:),1))+ ...
        squeeze(mean(Q(chimera,:,:),1)))/2;
elseif group==2
    curve = squeeze(mean(Q(intact,:,:),1));
else
    curve = squeeze(mean(Q(chimera,:,:),1));
end
end

function curve = normalizeCurve(curve,timeMs)
curve = curve-mean(curve(timeMs<0,:),1);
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

function plotResults(timeMs,rawCurve,latency,nBoot,path)
fig = figure('Color','w','Visible','off', ...
    'Position',[100 100 1100 450]);
colors = [0.18 0.42 0.78;0.83 0.29 0.18];
subplot(1,2,1); hold on;
for side = 1:2
    samples = rawCurve(2:end,:,side);
    ci = prctile(samples,[2.5 97.5],1);
    fill([timeMs fliplr(timeMs)], ...
        [ci(1,:) fliplr(ci(2,:))],colors(side,:), ...
        'FaceAlpha',0.18,'EdgeColor','none');
    plot(timeMs,rawCurve(1,:,side), ...
        'Color',colors(side,:),'LineWidth',2);
end
xline(0,':'); yline(0,':'); xlim([-200 500]);
xlabel('Time from stimulus onset (ms)');
ylabel('Signed decoder evidence');
title('Pooled | full-data fit | site resampling');
legend('cue 95% site interval','cue','target 95% site interval', ...
    'target','Location','northwest');
subplot(1,2,2); hold on;
for g = 1:3
    if isfinite(latency.siteCiLow(g))
        errorbar(g,latency.fullDataTargetMinusCueMs(g), ...
            latency.fullDataTargetMinusCueMs(g)-latency.siteCiLow(g), ...
            latency.siteCiHigh(g)-latency.fullDataTargetMinusCueMs(g), ...
            'o','Color',[0.18 0.18 0.18], ...
            'MarkerFaceColor',colors(1,:),'LineWidth',1.5);
    end
end
yline(0,':'); xlim([0.5 3.5]); xticks(1:3);
xticklabels({'pooled','intact','chimera'});
ylabel('Target - cue t50 (ms)');
title(sprintf('Site bootstrap | %d draws | in-sample',nBoot));
saveas(fig,path); close(fig);
end

function plotThreeGroups(timeMs,rawCurve,normalizedCurve, ...
    fitCurve,latency,intact,chimera,nBoot,path)
fig = figure('Color','w','Visible','off', ...
    'Position',[100 100 1500 820]);
colors = [0.18 0.42 0.78;0.83 0.29 0.18];
names = {'All matched','Intact','Chimera'};
counts = [numel(intact)+numel(chimera) numel(intact) numel(chimera)];
rawFull = rawCurve(1,:,:,:);
rawLimit = 1.15*max(abs(rawFull(:)));
for g = 1:3
    subplot(2,3,g); hold on;
    for side = 1:2
        samples = reshape(rawCurve(2:end,:,side,g),nBoot,[]);
        ci = prctile(samples,[2.5 97.5],1);
        fill([timeMs fliplr(timeMs)], ...
            [ci(1,:) fliplr(ci(2,:))],colors(side,:), ...
            'FaceAlpha',0.18,'EdgeColor','none');
        plot(timeMs,reshape(rawCurve(1,:,side,g),1,[]), ...
            'Color',colors(side,:),'LineWidth',1.8);
    end
    xline(0,':'); yline(0,':');
    xlim([-200 500]); ylim([-rawLimit rawLimit]);
    ylabel('Signed decoder evidence');
    title(sprintf('%s | %d quartets | raw',names{g},counts(g)));
    if g==1
        legend('cue site interval','cue','target site interval', ...
            'target','Location','northwest');
    end

    subplot(2,3,g+3); hold on;
    for side = 1:2
        samples = reshape(fitCurve(2:end,:,side,g),nBoot,[]);
        ci = prctile(samples,[2.5 97.5],1);
        fill([timeMs fliplr(timeMs)], ...
            [ci(1,:) fliplr(ci(2,:))],colors(side,:), ...
            'FaceAlpha',0.18,'EdgeColor','none');
        plot(timeMs,reshape(normalizedCurve(1,:,side,g),1,[]), ...
            '-','Color',colors(side,:),'LineWidth',1.2);
        plot(timeMs,reshape(fitCurve(1,:,side,g),1,[]), ...
            '--','Color',colors(side,:),'LineWidth',2);
    end
    xline(0,':'); yline(0,':');
    xlim([-200 500]); ylim([-0.35 1.65]);
    xlabel('Time from stimulus onset (ms)');
    ylabel('Normalized evidence');
    title(sprintf('%s | target - cue %.0f ms [%.0f, %.0f]', ...
        names{g},latency.fullDataTargetMinusCueMs(g), ...
        latency.siteCiLow(g),latency.siteCiHigh(g)));
    if g==1
        legend('cue fit interval','cue data','cue fit', ...
            'target fit interval','target data','target fit', ...
            'Location','northwest');
    end
end
annotation(fig,'textbox',[0.25 0.96 0.5 0.035], ...
    'String',sprintf(['Figaro CompHalf IT | block-corrected | ' ...
    'full-data decoders | %d site resamples'],nBoot), ...
    'HorizontalAlignment','center','EdgeColor','none', ...
    'FontWeight','bold');
saveas(fig,path); close(fig);
end
