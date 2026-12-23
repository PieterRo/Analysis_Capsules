function OUT = Compare_CompBack100_Full_Decoder_Latencies(varargin)
% Compare full-decoder attention latencies with a paired quartet bootstrap.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'BootstrapIterations',5000);
addParameter(p,'RandomSeed',260927);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapIterations>=1000 && ...
    opt.BootstrapIterations==floor(opt.BootstrapIterations));

sourceFile = fullfile(char(opt.InputRoot),'metadata', ...
    'comp_back100_full_attention_decoder_timecourses.mat');
S = load(sourceFile,'OUT');
source = S.OUT;
t = double(source.timeMs(:).');
areaNames = ["V1";"V4";"IT"];
nQuartets = numel(source.eligibleQuartets);
assert(nQuartets==80 && isequal(t,-195.5:10:494.5) && ...
    numel(source.area)==3);
quartetScore = cell(3,1);
latency = nan(3,1);
normalized = nan(3,numel(t));
for a = 1:3
    R = source.area{a};
    assert(R.area==areaNames(a) && ...
        isequal(size(R.quartetScore),[nQuartets numel(t)]) && ...
        R.reconstructionError<1e-4);
    quartetScore{a} = double(R.quartetScore);
    [latency(a),normalized(a,:)] = halfRise( ...
        mean(quartetScore{a},1),t);
end

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
draws = randi(nQuartets,nQuartets,opt.BootstrapIterations);
bootLatency = nan(opt.BootstrapIterations,3);
for b = 1:opt.BootstrapIterations
    for a = 1:3
        bootMean = mean(quartetScore{a}(draws(:,b),:),1);
        bootLatency(b,a) = halfRise(bootMean,t);
    end
end
valid = all(isfinite(bootLatency),2);
assert(nnz(valid)>0.95*opt.BootstrapIterations, ...
    'Too few bootstrap samples have valid 50%% crossings.');
bootLatency = bootLatency(valid,:);
latencyCI = prctile(bootLatency,[2.5 97.5]);
areaSummary = table(areaNames,latency,latencyCI(1,:).', ...
    latencyCI(2,:).','VariableNames', ...
    {'area','t50Ms','ciLowMs','ciHighMs'});

pairs = [1 2;1 3;2 3];
difference = nan(3,1);
differenceCI = nan(3,2);
pairP = nan(3,1);
for k = 1:3
    first = pairs(k,1);
    second = pairs(k,2);
    difference(k) = latency(first)-latency(second);
    bootDifference = bootLatency(:,first)-bootLatency(:,second);
    differenceCI(k,:) = prctile(bootDifference,[2.5 97.5]);
    pairP(k) = percentileBootstrapP(bootDifference);
end
[~,order] = sort(pairP);
holmP = nan(3,1);
holmP(order) = min(1,cummax((3:-1:1)'.*pairP(order)));
contrastSummary = table(areaNames(pairs(:,1)), ...
    areaNames(pairs(:,2)),difference,differenceCI(:,1), ...
    differenceCI(:,2),pairP,holmP, ...
    'VariableNames',{'firstArea','secondArea','differenceMs', ...
    'ciLowMs','ciHighMs','bootstrapP','holmAdjustedP'});

areaContrast = [1 -1 0;1 0 -1];
observed = latency(:).'*areaContrast.';
bootContrast = bootLatency*areaContrast.';
covariance = cov(bootContrast);
assert(all(eig(covariance)>0));
nullContrast = bootContrast-observed;
omnibusStatistic = (observed/covariance)*observed.';
nullStatistic = sum((nullContrast/covariance).*nullContrast,2);
omnibusP = (1+nnz(nullStatistic>=omnibusStatistic))/ ...
    (size(bootLatency,1)+1);
sensitivitySummary = table([0.25;0.5;0.75], ...
    [crossingTime(normalized(1,:),t,0.25);latency(1); ...
    crossingTime(normalized(1,:),t,0.75)], ...
    [crossingTime(normalized(2,:),t,0.25);latency(2); ...
    crossingTime(normalized(2,:),t,0.75)], ...
    [crossingTime(normalized(3,:),t,0.25);latency(3); ...
    crossingTime(normalized(3,:),t,0.75)], ...
    'VariableNames',{'fraction','v1Ms','v4Ms','itMs'});

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'comp_back100_full_attention_decoder_latency_comparison';
figureFile = fullfile(figureDir,[stem '.png']);
resultFile = fullfile(metadataDir,[stem '.mat']);
areaFile = fullfile(metadataDir,[stem '_areas.csv']);
contrastFile = fullfile(metadataDir,[stem '_contrasts.csv']);
sensitivityFile = fullfile(metadataDir,[stem '_fractions.csv']);
drawFigure(t,normalized,latency,contrastSummary,omnibusP,figureFile);
writetable(areaSummary,areaFile);
writetable(contrastSummary,contrastFile);
writetable(sensitivitySummary,sensitivityFile);
OUT = struct('areaSummary',areaSummary, ...
    'contrastSummary',contrastSummary, ...
    'sensitivitySummary',sensitivitySummary,'omnibusP',omnibusP, ...
    'omnibusStatistic',omnibusStatistic, ...
    'bootstrapLatency',bootLatency,'normalizedCurve',normalized, ...
    'timeMs',t,'sourceFile',sourceFile,'options',opt, ...
    'nValidBootstrap',size(bootLatency,1), ...
    'figureFile',figureFile,'resultFile',resultFile, ...
    'areaFile',areaFile,'contrastFile',contrastFile, ...
    'sensitivityFile',sensitivityFile, ...
    'description',['Latency is the first post-onset 50% crossing of ' ...
    'the equal-quartet mean full-decoder score after subtracting ' ...
    'its -150 to 0 ms baseline and dividing by its 300 to 500 ms ' ...
    'mean. A five-bin centered boxcar is applied before linear ' ...
    'crossing interpolation. The same 80 quartets are resampled ' ...
    'with replacement in all three areas; saved full-data decoder ' ...
    'weights remain fixed. Two-sided pairwise p-values are ' ...
    'percentile bootstrap tail probabilities, matching the ' ...
    'reported percentile intervals. The omnibus p-value ' ...
    'uses two area contrasts and their paired-bootstrap covariance. ' ...
    'The 25% and 75% crossing times are descriptive only. ' ...
    'All tests are conditional on the in-sample decoder weights.']);
save(resultFile,'OUT','-v7.3');
disp(areaSummary);
disp(contrastSummary);
disp(sensitivitySummary);
fprintf('Overall area timing p = %.6f (%d valid resamples)\n', ...
    omnibusP,size(bootLatency,1));
end

function [t50,normalized] = halfRise(score,t)
baseline = t>=-150 & t<0;
late = t>=300 & t<500;
centered = score-mean(score(baseline));
lateLevel = mean(centered(late));
t50 = NaN;
normalized = nan(size(t));
if ~isfinite(lateLevel) || lateLevel<=0; return; end
normalized = movmean(centered/lateLevel,5);
t50 = crossingTime(normalized,t,0.5);
end

function time = crossingTime(normalized,t,fraction)
time = NaN;
crossing = find(t>=0 & normalized>=fraction,1);
if isempty(crossing) || crossing==1; return; end
left = crossing-1;
right = crossing;
if normalized(right)==normalized(left); return; end
time = t(left)+(t(right)-t(left))* ...
    (fraction-normalized(left))/ ...
    (normalized(right)-normalized(left));
end

function p = percentileBootstrapP(boot)
lower = (1+nnz(boot<=0))/(numel(boot)+1);
upper = (1+nnz(boot>=0))/(numel(boot)+1);
p = min(1,2*min(lower,upper));
end

function drawFigure(t,normalized,latency,contrasts,omnibusP,file)
colors = [0.10 0.42 0.74;0.84 0.30 0.20;0.10 0.54 0.34];
names = ["V1";"V4";"IT"];
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1460 620]);
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
ax = nexttile(layout,1);
hold(ax,'on');
for a = 1:3
    plot(ax,t,normalized(a,:),'Color',colors(a,:), ...
        'LineWidth',2.5,'DisplayName',sprintf('%s: %.1f ms', ...
        names(a),latency(a)));
    plot(ax,latency(a),0.5,'o','Color',colors(a,:), ...
        'MarkerFaceColor',colors(a,:),'MarkerSize',8, ...
        'HandleVisibility','off');
end
yline(ax,0.5,':','HandleVisibility','off');
xline(ax,0,':','HandleVisibility','off');
xlim(ax,[-200 500]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Time from stimulus onset (ms)');
ylabel(ax,'Fraction of 300-500 ms decoder difference');
title(ax,'Full-decoder time courses and 50% crossings', ...
    'FontWeight','bold');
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
xlabel(ax,'50% latency difference (ms)');
title(ax,sprintf('Paired 95%% intervals | overall p = %.3f', ...
    omnibusP),'FontWeight','bold');
title(layout,['CompBack100 | full attention decoders | ' ...
    '80 paired quartets | fixed in-sample weights'], ...
    'FontWeight','bold');
print(h,file,'-dpng','-r180');
close(h);
end
