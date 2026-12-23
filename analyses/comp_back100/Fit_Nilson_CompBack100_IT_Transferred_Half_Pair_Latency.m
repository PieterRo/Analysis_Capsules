function OUT = Fit_Nilson_CompBack100_IT_Transferred_Half_Pair_Latency(varargin)
% Fit transfer timing only where both cue and target evidence rise.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
p = inputParser;
addParameter(p,'InputRoot',fullfile(repoRoot,'results','NilsonCompBack100ITParts'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompBack100ITParts'));
addParameter(p,'BootstrapSamples',500);
addParameter(p,'RandomSeed',261011);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

source = fullfile(char(opt.InputRoot),'metadata', ...
    'nilson_comp_back100_IT_comp_half_half_pair_transfer.mat');
assert(isfile(source),'Run the frozen CompHalf decoder transfer first.');
S = load(source,'OUT'); D = S.OUT;
timeMs = D.timeMs;
Q = D.qEvidence;
groups = {D.eligibleQuartets(:), ...
    D.eligibleQuartets(ismember(D.qCuePair(D.eligibleQuartets),[1 2])), ...
    D.eligibleQuartets(ismember(D.qCuePair(D.eligibleQuartets),[3 4]))};
names = ["all";"matched";"crossed"];
assert(isequal(cellfun(@numel,groups),[80 48 32]));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
n = numel(groups);
raw = cell(n,1);
normalized = cell(n,1);
fitCurves = cell(n,1);
bootstrap = cell(n,1);
status = strings(n,1);
cueT50 = nan(n,1); targetT50 = nan(n,1);
delta = nan(n,1); ciLow = nan(n,1); ciHigh = nan(n,1);
pTwoSided = nan(n,1); validBootstraps = zeros(n,1);
cuePlateau = nan(n,1); targetPlateau = nan(n,1);
for g = 1:n
    qs = groups{g};
    curve = squeeze(mean(Q(qs,:,:),1));
    assert(isequal(size(curve),[numel(timeMs) 2]));
    raw{g} = curve;
    baseline = mean(curve(timeMs<0,:),1);
    plateau = mean(curve(timeMs>=350 & timeMs<450,:),1)-baseline;
    cuePlateau(g) = plateau(1);
    targetPlateau(g) = plateau(2);
    if any(plateau<=0.01)
        status(g) = "not estimable: cue or target evidence does not rise";
        continue;
    end
    normalized{g} = (curve-baseline)./plateau;
    fit = fitPair(normalized{g},timeMs);
    if fit.exitflag<=0 || any(~isfinite(fit.summary.t50))
        status(g) = "not estimable: sigmoid fit failed";
        continue;
    end
    status(g) = "fit";
    fitCurves{g} = fit.yFit;
    cueT50(g) = fit.summary.t50(1);
    targetT50(g) = fit.summary.t50(2);
    delta(g) = targetT50(g)-cueT50(g);
    boot = nan(opt.BootstrapSamples,3);
    for b = 1:opt.BootstrapSamples
        sampleQ = qs(randi(numel(qs),numel(qs),1));
        sample = squeeze(mean(Q(sampleQ,:,:),1));
        sample = sample-mean(sample(timeMs<0,:),1);
        samplePlateau = mean(sample(timeMs>=350 & timeMs<450,:),1);
        if any(samplePlateau<=0.01)
            continue;
        end
        try
            sampleFit = fitPair(sample./samplePlateau,timeMs);
            if sampleFit.exitflag>0 && all(isfinite(sampleFit.summary.t50))
                pair = sampleFit.summary.t50;
                boot(b,:) = [pair(1) pair(2) pair(2)-pair(1)];
            end
        catch
            % Failed fits remain NaN and count against fit stability.
        end
    end
    bootstrap{g} = boot;
    valid = all(isfinite(boot),2);
    validBootstraps(g) = nnz(valid);
    if nnz(valid)<0.8*opt.BootstrapSamples
        status(g) = "unstable: fewer than 80% valid bootstrap fits";
        continue;
    end
    ci = prctile(boot(valid,3),[2.5 97.5]);
    ciLow(g) = ci(1); ciHigh(g) = ci(2);
    pTwoSided(g) = min(1,2*min( ...
        (nnz(boot(valid,3)>=0)+1)/(nnz(valid)+1), ...
        (nnz(boot(valid,3)<=0)+1)/(nnz(valid)+1)));
    if g==1
        status(g) = "descriptive: matched cue fails and crossed models overlap";
    elseif g==3
        status(g) = "descriptive: crossed models share training labels";
    end
end
summary = table(names,cellfun(@numel,groups).',status, ...
    cuePlateau,targetPlateau,cueT50,targetT50,delta,ciLow,ciHigh, ...
    pTwoSided,validBootstraps, ...
    'VariableNames',{'quartetSet','nQuartets','fitStatus', ...
    'cueLateEvidence','targetLateEvidence','cueT50Ms','targetT50Ms', ...
    'targetMinusCueMs','differenceCiLow','differenceCiHigh', ...
    'bootstrapP','validBootstraps'});
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'nilson_comp_back100_IT_comp_half_half_pair_transfer_latency';
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
figureFile = fullfile(figureDir,[stem '.png']);
plotResults(timeMs,raw,normalized,fitCurves,summary,figureFile);
OUT = struct('summary',summary,'timeMs',timeMs, ...
    'rawTraces',{raw},'normalizedTraces',{normalized}, ...
    'fitCurves',{fitCurves},'bootstrap',{bootstrap}, ...
    'sourceFile',source,'figureFile',figureFile,'options',opt, ...
    'method',['Frozen CompHalf IT decoder transfer to CompBack100. ' ...
    'Equal stimulus and quartet weights. Separate pre-stimulus ' ...
    'subtraction and 350-450 ms normalization for cue and target. ' ...
    'Shared-tau sigmoid fit 80-450 ms, only if both evidence plateaus ' ...
    'are positive; paired quartet bootstrap. Crossed pair decoders ' ...
    'share intact training quartets and animal labels, so their ' ...
    'nearly identical time courses are not an independent half test.']);
save(fullfile(metadataDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
end

function fit = fitPair(curve,timeMs)
G = struct('groupMeanSigned',curve.', ...
    'timeWindows',[timeMs(:)-12.5 timeMs(:)+12.5]);
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',80,'fitEndMs',450,'smoothW',3, ...
    'plotMode','none','verbose',false);
end

function plotResults(timeMs,raw,normalized,fits,summary,path)
fig = figure('Color','w','Visible','off', ...
    'Position',[100 100 1300 1050]);
colors = [0.18 0.42 0.78;0.83 0.29 0.18];
for g = 1:3
    subplot(3,2,2*g-1); hold on;
    for side = 1:2
        plot(timeMs,raw{g}(:,side),'Color',colors(side,:), ...
            'LineWidth',1.6);
    end
    xline(0,':'); yline(0,':'); xlim([-200 500]);
    xlabel('Time from stimulus onset (ms)');
    ylabel('Signed decoder evidence');
    title(sprintf('%s | N=%d | raw transfer', ...
        char(summary.quartetSet(g)),summary.nQuartets(g)));
    if g==1; legend('cue','target','Location','northwest'); end
    subplot(3,2,2*g); hold on;
    if ~isempty(normalized{g})
        for side = 1:2
            plot(timeMs,normalized{g}(:,side),'Color',colors(side,:), ...
                'LineWidth',1.6);
            if ~isempty(fits{g})
                plot(timeMs,fits{g}(side,:),'--', ...
                    'Color',colors(side,:),'LineWidth',2);
            end
        end
        ylim([-0.2 1.4]);
        title(sprintf('Descriptive target - cue: %.0f ms', ...
            summary.targetMinusCueMs(g)));
    else
        text(0.5,0.5,char(summary.fitStatus(g)), ...
            'Units','normalized','HorizontalAlignment','center');
        ylim([0 1]);
    end
    xlim([-200 500]); xlabel('Time from stimulus onset (ms)');
    ylabel('Normalized evidence');
end
saveas(fig,path); close(fig);
end
