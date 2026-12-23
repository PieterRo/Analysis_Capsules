function OUT = Fit_Figaro_CompHalf_IT_Attended_Parts_Factorial_Latency(varargin)
% Fit cue-versus-target timing of factorial attended-part IT decoders.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
p = inputParser;
addParameter(p,'InputRoot',fullfile(repoRoot,'results','FigaroCompHalfITParts'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','FigaroCompHalfITParts'));
addParameter(p,'BootstrapSamples',500);
addParameter(p,'RandomSeed',261013);
addParameter(p,'BlockCorrected',false);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

stem = 'figaro_comp_half_IT_attended_parts_factorial';
if opt.BlockCorrected
    stem = [stem '_block_corrected'];
end
source = fullfile(char(opt.InputRoot),'metadata',[stem '.mat']);
assert(isfile(source),'Run the factorial IT part decoder first.');
S = load(source,'OUT'); D = S.OUT;
Q = D.qEvidence;
timeMs = D.timeMs;
qs = D.matchedQuartets(:);
kind = D.sourceAudit.stimuli.animalSet(4*(qs-1)+1);
intact = qs(kind==0);
chimera = qs(kind==1);
assert(numel(qs)==30 && numel(intact)==18 && ...
    numel(chimera)==12 && all(isfinite(Q(qs,:,:)),'all'));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
names = ["pooled";"intact";"chimera"];
rows = cell(3,1);
raw = cell(3,1);
normalized = cell(3,1);
fits = cell(3,1);
boots = cell(3,1);
for g = 1:3
    curve = meanForGroup(Q,intact,chimera,g);
    raw{g} = curve;
    curve = normalizeCurve(curve,timeMs);
    normalized{g} = curve;
    fit = fitPair(curve,timeMs);
    assert(fit.exitflag>0 && all(isfinite(fit.summary.t50)));
    fits{g} = fit.yFit;
    t50 = fit.summary.t50;
    bootstrap = nan(opt.BootstrapSamples,3);
    for b = 1:opt.BootstrapSamples
        a = intact(randi(numel(intact),numel(intact),1));
        c = chimera(randi(numel(chimera),numel(chimera),1));
        try
            sample = normalizeCurve(meanForGroup(Q,a,c,g),timeMs);
            bootFit = fitPair(sample,timeMs);
            if bootFit.exitflag>0 && all(isfinite(bootFit.summary.t50))
                pair = bootFit.summary.t50;
                bootstrap(b,:) = [pair(1) pair(2) pair(2)-pair(1)];
            end
        catch
            % Failed fits remain NaN and count against the validity check.
        end
    end
    valid = all(isfinite(bootstrap),2);
    ci = nan(2,3);
    pTwoSided = NaN;
    if nnz(valid)>=0.8*opt.BootstrapSamples
        ci = prctile(bootstrap(valid,:),[2.5 97.5],1);
        pTwoSided = min(1,2*min( ...
            (nnz(bootstrap(valid,3)>=0)+1)/(nnz(valid)+1), ...
            (nnz(bootstrap(valid,3)<=0)+1)/(nnz(valid)+1)));
    else
        fprintf('%s: only %d/%d bootstrap fits valid; latency CI and p omitted.\n', ...
            char(names(g)),nnz(valid),opt.BootstrapSamples);
    end
    if g==1
        n = numel(qs);
    elseif g==2
        n = numel(intact);
    else
        n = numel(chimera);
    end
    rows{g} = table(names(g),n,t50(1),ci(1,1),ci(2,1), ...
        t50(2),ci(1,2),ci(2,2),t50(2)-t50(1), ...
        ci(1,3),ci(2,3),pTwoSided,fit.summary.tauShared(1), ...
        nnz(valid),'VariableNames',{'animalSet','nQuartets', ...
        'cueT50Ms','cueCiLow','cueCiHigh','targetT50Ms', ...
        'targetCiLow','targetCiHigh','targetMinusCueMs', ...
        'differenceCiLow','differenceCiHigh','bootstrapP', ...
        'sharedTauMs','validBootstraps'});
    boots{g} = bootstrap;
end
summary = vertcat(rows{:});
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = [stem '_latency'];
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
figureFile = fullfile(figureDir,[stem '.png']);
plotResults(timeMs,raw,normalized,fits,summary,opt.BootstrapSamples,figureFile);
OUT = struct('summary',summary,'timeMs',timeMs, ...
    'rawTraces',{raw},'normalizedTraces',{normalized}, ...
    'fitCurves',{fits},'bootstrap',{boots}, ...
    'sourceFile',source,'figureFile',figureFile,'options',opt, ...
    'method',['Two attended-half species decoders trained with four ' ...
    'balanced animal classes and cue-front/back strata; quartet-held-out ' ...
    'scores tested on 30 matched quartets. Equal stimulus weights. ' ...
    'Pooled curve weights intact and chimera equally. Separate pre-' ...
    'stimulus subtraction and 350-450 ms normalization for cue and ' ...
    'target; shared-tau sigmoid fit 80-450 ms. Paired quartet bootstrap ' ...
    'stratified by intact/chimera. CI and p omitted below 80 percent ' ...
    'valid bootstrap fits.']);
save(fullfile(metadataDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
end

function curve = meanForGroup(Q,intact,chimera,group)
if group==1
    curve = (squeeze(mean(Q(intact,:,:),1)) + ...
        squeeze(mean(Q(chimera,:,:),1)))/2;
elseif group==2
    curve = squeeze(mean(Q(intact,:,:),1));
else
    curve = squeeze(mean(Q(chimera,:,:),1));
end
assert(isequal(size(curve),[size(Q,2) 2]));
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

function plotResults(timeMs,raw,normalized,fits,summary,nBootstrap,path)
fig = figure('Color','w','Visible','off', ...
    'Position',[100 100 1400 900]);
colors = [0.18 0.42 0.78;0.83 0.29 0.18];
for g = 1:3
    subplot(2,3,g); hold on;
    for side = 1:2
        plot(timeMs,raw{g}(:,side),'-', ...
            'Color',colors(side,:),'LineWidth',1.5);
    end
    xline(0,':'); yline(0,':'); xlim([-200 500]);
    xlabel('Time from stimulus onset (ms)');
    ylabel('Signed decoder evidence');
    title(sprintf('%s | N=%d | raw', ...
        char(summary.animalSet(g)),summary.nQuartets(g)));
    if g==1; legend('cue','target','Location','northwest'); end
    subplot(2,3,g+3); hold on;
    for side = 1:2
        plot(timeMs,normalized{g}(:,side),'-', ...
            'Color',colors(side,:),'LineWidth',1.5);
        plot(timeMs,fits{g}(side,:),'--', ...
            'Color',colors(side,:),'LineWidth',2);
    end
    xline(0,':'); xlim([-200 500]); ylim([-0.2 1.4]);
    xlabel('Time from stimulus onset (ms)');
    ylabel('Normalized evidence');
    if isnan(summary.bootstrapP(g))
        title(sprintf('%s | fit unstable (%d/%d bootstraps)', ...
            char(summary.animalSet(g)),summary.validBootstraps(g), ...
            nBootstrap));
    else
        title(sprintf('%s | exploratory target - cue %.0f ms', ...
            char(summary.animalSet(g)),summary.targetMinusCueMs(g)));
    end
end
saveas(fig,path); close(fig);
end
