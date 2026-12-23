function OUT = Fit_CompBack100_Full_Decoder_Shared_Rise(varargin)
% Fit three full-decoder curves with one temporal sigmoid rise parameter.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'BootstrapIterations',3000);
addParameter(p,'RandomSeed',260927);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapIterations>=100 && ...
    opt.BootstrapIterations==floor(opt.BootstrapIterations));

sourceFile = fullfile(char(opt.InputRoot),'metadata', ...
    'comp_back100_full_attention_decoder_timecourses.mat');
S = load(sourceFile,'OUT');
source = S.OUT;
t = double(source.timeMs(:));
areas = ["V1";"V4";"IT"];
nQuartets = numel(source.eligibleQuartets);
assert(nQuartets==80 && isequal(t,(-195.5:10:494.5).') && ...
    numel(source.area)==3);
quartetScore = cell(3,1);
for a = 1:3
    R = source.area{a};
    assert(R.area==areas(a) && ...
        isequal(size(R.quartetScore),[nQuartets numel(t)]) && ...
        R.reconstructionError<1e-4);
    quartetScore{a} = double(R.quartetScore);
end

pointCurve = normalizedMeans(quartetScore,t,[]);
pointFit = sharedFit(pointCurve,t);
assert(pointFit.exitflag>0 && ...
    all(isfinite(pointFit.summary.t50)));
pointLatency = double(pointFit.summary.t50(:));
freeTau = nan(3,1);
freeLatency = nan(3,1);
freeSSE = 0;
for a = 1:3
    fit = sharedFit(pointCurve(a,:),t);
    assert(fit.exitflag>0 && isfinite(fit.sharedTau));
    freeTau(a) = fit.sharedTau;
    freeLatency(a) = fit.summary.t50;
    freeSSE = freeSSE+fitSSE(fit);
end
sharedSSE = fitSSE(pointFit);
assert(freeSSE<=sharedSSE+1e-7, ...
    'The separate-rise fits should not be worse than the shared fit.');

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
draws = randi(nQuartets,nQuartets,opt.BootstrapIterations);
bootstrapLatency = nan(opt.BootstrapIterations,3);
bootstrapTau = nan(opt.BootstrapIterations,1);
for b = 1:opt.BootstrapIterations
    try
        curve = normalizedMeans(quartetScore,t,draws(:,b));
        fit = sharedFit(curve,t);
        if fit.exitflag<=0 || any(~isfinite(fit.summary.t50))
            continue
        end
        bootstrapLatency(b,:) = double(fit.summary.t50(:)).';
        bootstrapTau(b) = fit.sharedTau;
    catch
        % A resample with an invalid normalization or fit is omitted.
    end
end
valid = all(isfinite(bootstrapLatency),2) & ...
    isfinite(bootstrapTau);
assert(nnz(valid)>0.95*opt.BootstrapIterations, ...
    'Too few valid paired-quartet shared-rise bootstrap fits.');
bootstrapLatency = bootstrapLatency(valid,:);
bootstrapTau = bootstrapTau(valid);
latencyCI = prctile(bootstrapLatency,[2.5 97.5]);
tauCI = prctile(bootstrapTau,[2.5 97.5]);
areaSummary = table(areas,pointLatency,latencyCI(1,:).', ...
    latencyCI(2,:).',double(pointFit.summary.A), ...
    freeTau,freeLatency, ...
    'VariableNames',{'area','sharedRiseT50Ms','ciLowMs', ...
    'ciHighMs','amplitude','separateRiseTauMs', ...
    'separateRiseT50Ms'});

pairs = [1 2;1 3;2 3];
difference = nan(3,1);
differenceCI = nan(3,2);
pairP = nan(3,1);
for k = 1:3
    first = pairs(k,1);
    second = pairs(k,2);
    difference(k) = pointLatency(first)-pointLatency(second);
    bootDifference = bootstrapLatency(:,first)- ...
        bootstrapLatency(:,second);
    differenceCI(k,:) = prctile(bootDifference,[2.5 97.5]);
    pairP(k) = percentileBootstrapP(bootDifference);
end
[~,order] = sort(pairP);
holmP = nan(3,1);
holmP(order) = min(1,cummax((3:-1:1)'.*pairP(order)));
contrastSummary = table(areas(pairs(:,1)),areas(pairs(:,2)), ...
    difference,differenceCI(:,1),differenceCI(:,2), ...
    pairP,holmP, ...
    'VariableNames',{'firstArea','secondArea', ...
    'differenceMs','ciLowMs','ciHighMs', ...
    'bootstrapP','holmAdjustedP'});

areaContrast = [1 -1 0;1 0 -1];
observed = pointLatency(:).'*areaContrast.';
bootContrast = bootstrapLatency*areaContrast.';
covariance = cov(bootContrast);
assert(all(eig(covariance)>0));
nullContrast = bootContrast-observed;
omnibusStatistic = (observed/covariance)*observed.';
nullStatistic = sum((nullContrast/covariance).*nullContrast,2);
omnibusP = (1+nnz(nullStatistic>=omnibusStatistic))/ ...
    (size(bootstrapLatency,1)+1);

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'comp_back100_full_attention_decoder_shared_rise';
figureFile = fullfile(figureDir,[stem '.png']);
resultFile = fullfile(metadataDir,[stem '.mat']);
areaFile = fullfile(metadataDir,[stem '_areas.csv']);
contrastFile = fullfile(metadataDir,[stem '_contrasts.csv']);
drawFigure(pointFit,areas,contrastSummary,omnibusP,figureFile);
writetable(areaSummary,areaFile);
writetable(contrastSummary,contrastFile);
OUT = struct('areaSummary',areaSummary, ...
    'contrastSummary',contrastSummary,'sharedTauMs', ...
    pointFit.sharedTau,'sharedTauCI',tauCI, ...
    'sharedSSE',sharedSSE,'separateSSE',freeSSE, ...
    'omnibusP',omnibusP,'omnibusStatistic',omnibusStatistic, ...
    'bootstrapLatency',bootstrapLatency, ...
    'bootstrapTau',bootstrapTau, ...
    'nValidBootstrap',size(bootstrapLatency,1), ...
    'pointCurve',pointCurve,'pointFit',pointFit, ...
    'sourceFile',sourceFile,'options',opt, ...
    'figureFile',figureFile,'resultFile',resultFile, ...
    'areaFile',areaFile,'contrastFile',contrastFile, ...
    'description',['Three baseline-corrected full-decoder curves ' ...
    'are normalized by each area''s 300 to 500 ms mean, then fit ' ...
    'from 0 to 500 ms with A/(1+exp(-(t-t50)/tau)). ' ...
    'Amplitudes and t50 values vary by area; tau is shared. ' ...
    'The existing fitting helper applies a five-bin boxcar. ' ...
    'The same 80 quartets are resampled in all areas with fixed ' ...
    'in-sample decoder weights. Pairwise p-values are two-sided ' ...
    'percentile bootstrap tails; omnibus p uses the paired ' ...
    'two-contrast covariance. Inference is conditional on the ' ...
    'saved decoder weights and the sigmoid shape assumption.']);
save(resultFile,'OUT','-v7.3');
disp(areaSummary);
disp(contrastSummary);
fprintf('Shared tau %.2f [%.2f, %.2f] ms; overall area p %.5f; %d valid resamples\n', ...
    pointFit.sharedTau,tauCI(1),tauCI(2), ...
    omnibusP,size(bootstrapLatency,1));
fprintf('SSE shared %.4f, separate %.4f\n',sharedSSE,freeSSE);
end

function curve = normalizedMeans(quartetScore,t,draw)
baseline = t>=-150 & t<0;
late = t>=300 & t<500;
curve = nan(numel(quartetScore),numel(t));
for a = 1:numel(quartetScore)
    if isempty(draw)
        meanScore = mean(quartetScore{a},1);
    else
        meanScore = mean(quartetScore{a}(draw,:),1);
    end
    centered = meanScore-mean(meanScore(baseline));
    scale = mean(centered(late));
    assert(isfinite(scale) && scale>0);
    curve(a,:) = centered/scale;
end
end

function fit = sharedFit(curve,t)
G = struct('groupMeanSigned',curve, ...
    'timeWindows',[t-4.5 t+4.5]);
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',0,'fitEndMs',500,'smoothW',5, ...
    'plotMode','none','showT50Regression',false, ...
    'verbose',false);
end

function sse = fitSSE(fit)
residual = fit.y(:,fit.fitMask)-fit.yFit(:,fit.fitMask);
sse = sum(residual(:).^2);
end

function p = percentileBootstrapP(boot)
lower = (1+nnz(boot<=0))/(numel(boot)+1);
upper = (1+nnz(boot>=0))/(numel(boot)+1);
p = min(1,2*min(lower,upper));
end

function drawFigure(fit,areas,contrasts,omnibusP,file)
colors = [0.10 0.42 0.74;0.84 0.30 0.20;0.10 0.54 0.34];
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1470 630]);
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
ax = nexttile(layout,1);
hold(ax,'on');
for a = 1:3
    plot(ax,fit.t,fit.y(a,:),'--', ...
        'Color',colors(a,:),'LineWidth',1.3, ...
        'HandleVisibility','off');
    plot(ax,fit.t,fit.yFit(a,:),'-', ...
        'Color',colors(a,:),'LineWidth',2.5, ...
        'DisplayName',sprintf('%s: %.1f ms', ...
        areas(a),fit.summary.t50(a)));
    plot(ax,fit.summary.t50(a),fit.summary.A(a)/2,'o', ...
        'Color',colors(a,:),'MarkerFaceColor',colors(a,:), ...
        'MarkerSize',7,'HandleVisibility','off');
end
xline(ax,0,':','HandleVisibility','off');
xlim(ax,[-200 500]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Time from stimulus onset (ms)');
ylabel(ax,'Fraction of late decoder difference');
title(ax,sprintf('Common rise: %.1f ms | dashed data, solid fit', ...
    fit.sharedTau),'FontWeight','bold');
legend(ax,'Location','northwest');

ax = nexttile(layout,2);
hold(ax,'on');
xline(ax,0,':','HandleVisibility','off');
for k = 1:3
    y = 4-k;
    plot(ax,[contrasts.ciLowMs(k) contrasts.ciHighMs(k)], ...
        [y y],'-','Color',[0.25 0.28 0.31],'LineWidth',2);
    plot(ax,contrasts.differenceMs(k),y,'o', ...
        'Color',[0.16 0.26 0.35], ...
        'MarkerFaceColor',[0.16 0.26 0.35], ...
        'MarkerSize',8);
end
set(ax,'YTick',1:3,'YTickLabel', ...
    {'V4 - IT','V1 - IT','V1 - V4'});
ylim(ax,[0.5 3.5]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Fitted midpoint difference (ms)');
title(ax,sprintf('Paired 95%% intervals | overall p = %.3f', ...
    omnibusP),'FontWeight','bold');
title(layout,['CompBack100 | full attention decoders | ' ...
    'shared temporal sigmoid rise | 80 paired quartets'], ...
    'FontWeight','bold');
print(h,file,'-dpng','-r180');
close(h);
end
