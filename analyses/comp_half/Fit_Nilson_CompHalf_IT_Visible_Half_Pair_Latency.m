function OUT = Fit_Nilson_CompHalf_IT_Visible_Half_Pair_Latency(varargin)
% Compare cue and target timing using visible monkey-crocodile half decoders.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
p = inputParser;
addParameter(p,'InputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'BootstrapSamples',500);
addParameter(p,'RandomSeed',261010);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

source = fullfile(char(opt.InputRoot),'metadata', ...
    'nilson_comp_half_IT_visible_half_pairs.mat');
assert(isfile(source),'Run Decode_Nilson_CompHalf_IT_Visible_Half_Pairs first.');
S = load(source,'OUT');
D = S.OUT;
timeMs = D.timeMs;
Q = D.qEvidence;
qAll = D.useQuartets(:);
qMatched = D.matchedQuartets(:);
assert(numel(qAll)==108 && numel(qMatched)==77);
kind = D.sourceAudit.stimuli.animalSet(4*(qAll-1)+1);
assert(nnz(kind==0)==78 && nnz(kind==1)==30);
assert(all(isfinite(Q(qAll,:,:)),'all'));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
sets = {qMatched,qAll};
setNames = {'matched pairs','all between-species pairs'};
groups = {'pooled','intact','chimera'};
rows = cell(6,1);
traces = cell(6,1);
fits = cell(6,1);
boots = cell(6,1);
entry = 0;
for s = 1:2
    qs = sets{s};
    setKind = D.sourceAudit.stimuli.animalSet(4*(qs-1)+1);
    intact = qs(setKind==0);
    chimera = qs(setKind==1);
    assert(numel(intact)+numel(chimera)==numel(qs));
    for g = 1:3
        entry = entry+1;
        curve = meanForGroup(Q,intact,chimera,g);
        curve = normalizeCurve(curve,timeMs);
        fit = fitPair(curve,timeMs);
        assert(fit.exitflag>0 && all(isfinite(fit.summary.t50)));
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
        assert(nnz(valid)>=0.8*opt.BootstrapSamples, ...
            'Too many bootstrap sigmoid fits failed.');
        ci = prctile(bootstrap(valid,:),[2.5 97.5],1);
        pTwoSided = min(1,2*min( ...
            (nnz(bootstrap(valid,3)>=0)+1)/(nnz(valid)+1), ...
            (nnz(bootstrap(valid,3)<=0)+1)/(nnz(valid)+1)));
        if g==1
            n = numel(qs);
        elseif g==2
            n = numel(intact);
        else
            n = numel(chimera);
        end
        rows{entry} = table(string(setNames{s}),string(groups{g}),n, ...
            t50(1),ci(1,1),ci(2,1),t50(2),ci(1,2),ci(2,2), ...
            t50(2)-t50(1),ci(1,3),ci(2,3),pTwoSided, ...
            fit.summary.tauShared(1),nnz(valid), ...
            'VariableNames',{'quartetSet','animalSet','nQuartets', ...
            'cueT50Ms','cueCiLow','cueCiHigh','targetT50Ms', ...
            'targetCiLow','targetCiHigh','targetMinusCueMs', ...
            'differenceCiLow','differenceCiHigh','bootstrapP', ...
            'sharedTauMs','validBootstraps'});
        traces{entry} = curve;
        fits{entry} = fit.yFit;
        boots{entry} = bootstrap;
    end
end
summary = vertcat(rows{:});
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'nilson_comp_half_IT_visible_half_pair_latency';
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
plotResults(timeMs,traces,fits,summary, ...
    fullfile(figureDir,[stem '.png']));
OUT = struct('summary',summary,'timeMs',timeMs, ...
    'normalizedTraces',{traces},'fitCurves',{fits}, ...
    'bootstrap',{boots},'sourceFile',source,'options',opt, ...
    'method',['Held-out visible half-identity decoder margins; ' ...
    'quartets and their four stimuli weighted equally. ' ...
    'Pooled curve weights intact and chimera equally. ' ...
    'Pre-stimulus baseline subtraction and 350-450 ms normalization ' ...
    'are separate for cue and target. Shared-tau sigmoids fit 80-450 ms. ' ...
    'Quartets bootstrapped jointly across sides, stratified by animal set.']);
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

function plotResults(timeMs,traces,fits,summary,path)
fig = figure('Color','w','Visible','off', ...
    'Position',[100 100 1500 760]);
colors = [0.18 0.42 0.78;0.83 0.29 0.18];
for s = 1:2
    for g = 1:3
        row = 3*(s-1)+g;
        subplot(2,3,row); hold on;
        for side = 1:2
            plot(timeMs,traces{row}(:,side),'-', ...
                'Color',colors(side,:),'LineWidth',1.5);
            plot(timeMs,fits{row}(side,:),'--', ...
                'Color',colors(side,:),'LineWidth',2);
        end
        plot([0 0],[-0.2 1.4],'k:');
        xlim([-200 500]); ylim([-0.2 1.4]);
        xlabel('Time from stimulus onset (ms)');
        ylabel('Normalized signed decoder evidence');
        title(sprintf('%s | %s (N=%d) | target - cue %.0f ms', ...
            char(summary.quartetSet(row)),char(summary.animalSet(row)), ...
            summary.nQuartets(row),summary.targetMinusCueMs(row)));
        if row==1
            legend({'cue data','cue fit','target data','target fit'}, ...
                'Location','northwest');
        end
    end
end
saveas(fig,path); close(fig);
end
