function OUT = Analyze_CompHalf_Growth_Cone_Attention_Timing_Pooled(varargin)
% Refit growth-cone timing after pooling cues and animal identities.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'Alpha',0.05);
addParameter(p,'NGroups',6);
addParameter(p,'SmoothWindowMs',15);
addParameter(p,'BaselineWindowMs',[-150 -1]);
addParameter(p,'FitStartMs',80);
addParameter(p,'FitEndMs',450);
addParameter(p,'FitSampleStepMs',5);
addParameter(p,'OnsetSearchStartMs',50);
addParameter(p,'SustainedOnsetMs',20);
addParameter(p,'BootstrapIterations',300);
addParameter(p,'RandomSeed',14320);
parse(p,varargin{:});
opt = p.Results;
assert(opt.FitStartMs<opt.FitEndMs && opt.NGroups>=3 && ...
    opt.BootstrapIterations>=20);
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
attentionFile = fullfile(metadataDir, ...
    'comp_half_attention_index_histograms_V1_V4_IT_300_500ms.mat');
predictorFile = fullfile(metadataDir, ...
    'comp_half_growth_cone_predictors_N.mat');
traceCacheFile = fullfile(metadataDir, ...
    'comp_half_growth_cone_attention_traces_cache.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
assert(isfile(attentionFile) && isfile(predictorFile) && ...
    isfile(traceCacheFile) && isfile(trialFile), ...
    'A required CompHalf pooled-timing input is missing.');
A = load(attentionFile,'OUT'); attention = A.OUT;
A = load(predictorFile,'OUT'); predictor = A.OUT;
A = load(traceCacheFile,'traceCache'); traceCache = A.traceCache;
m = matfile(trialFile);
timeMs = double(m.tb(1,:));
assert(isequal(timeMs,-200:499) && predictor.nQuartets==149 && ...
    iscell(traceCache) && numel(traceCache)==3, ...
    'Trace time base or cached analysis dimensions changed.');
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');

areas = ["V1";"V4";"IT"];
objects = ["crocodile";"monkey";"cronkey";"moncodile"];
poolNames = [objects;"intact pair";"all four"];
results = cell(3,6);
summaryRows = cell(18,1);
late = timeMs>=300 & timeMs<500;
for a = 1:3
    source = attention.area{a};
    assert(source.area==areas(a));
    chosen = source.siteTable.validSite & ...
        source.siteTable.pValue<opt.Alpha;
    sourceRows = find(chosen);
    sites = double(source.siteTable.site(chosen));
    assert(~isempty(sites) && ...
        isequal(traceCache{a}.sites,sites), ...
        'The %s trace cache does not match selected sites.',areas(a));
    combo = traceCache{a}.combo;
    validateTraceCache(combo,source,sourceRows,sites, ...
        attention.eligibleQuartets,predictor,objects,late,timeMs);
    for pool = 1:6
        if pool<=4
            use = combo.table.object==objects(pool);
        elseif pool==5
            use = combo.table.object=="crocodile" | ...
                combo.table.object=="monkey";
        else
            use = true(height(combo.table),1);
        end
        assert(any(use),'No observations in %s %s.', ...
            areas(a),poolNames(pool));
        subset = struct('table',combo.table(use,:), ...
            'trace',combo.trace(use,:));
        usedSites = unique(subset.table.site);
        result = fitSubset(areas(a),usedSites,subset,timeMs,opt);
        result.area = areas(a);
        result.pool = poolNames(pool);
        result.composition = groupComposition( ...
            result.comboTable,objects,opt.NGroups);
        results{a,pool} = result;
        summaryRows{(a-1)*6+pool} = table(areas(a), ...
            poolNames(pool),numel(usedSites),height(subset.table), ...
            nnz(result.groupTable.timingIdentifiable), ...
            result.slopeAll,result.slopeSelected, ...
            result.slopeCILow,result.slopeCIHigh, ...
            result.regressionR2,result.regressionPValue, ...
            result.nValidBootstrap, ...
            'VariableNames',{'area','pool','nSites', ...
            'nSiteQuartets','nIdentifiedGroups','slopeAll', ...
            'slopeSelected','slopeCILow','slopeCIHigh', ...
            'regressionR2','regressionPValue','nValidBootstrap'});
        fprintf('%s %s: %d site-quartets, slope %.3g ms/cone\n', ...
            areas(a),poolNames(pool),height(subset.table), ...
            result.slopeSelected);
    end
end
summary = vertcat(summaryRows{:});
compositionRows = cell(18,1);
for a = 1:3
    for pool = 1:6
        c = results{a,pool}.composition;
        n = height(c);
        compositionRows{(a-1)*6+pool} = table( ...
            repmat(areas(a),n,1),repmat(poolNames(pool),n,1), ...
            c.group,c.nSiteQuartets,c.fractionCue1, ...
            c.fractionByObject(:,1),c.fractionByObject(:,2), ...
            c.fractionByObject(:,3),c.fractionByObject(:,4), ...
            'VariableNames',{'area','pool','group', ...
            'nSiteQuartets','fractionCue1','fractionCrocodile', ...
            'fractionMonkey','fractionCronkey','fractionMoncodile'});
    end
end
compositionSummary = vertcat(compositionRows{:});
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'comp_half_growth_cone_attention_timing_pooled';
pngFiles = cell(2,1);
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 2350 1750]);
layout = tiledlayout(h,3,4,'Padding','compact', ...
    'TileSpacing','compact');
axesHandles = gobjects(12,1);
for a = 1:3
    for pool = 1:4
        ax = nexttile(layout,(a-1)*4+pool);
        axesHandles((a-1)*4+pool) = ax;
        plotFit(ax,results{a,pool});
        titleFit(ax,areas(a),poolNames(pool),results{a,pool});
    end
end
shareTimingAxis(axesHandles,results(:,1:4));
title(layout,'CompHalf growth-cone attention timing | both cues pooled by animal', ...
    'FontWeight','bold');
xlabel(layout,['Six equal-count growth-distance groups per panel; ' ...
    'V1 omits group 1 from regression; 95% site-bootstrap CI']);
pngFiles{1} = fullfile(figureDir,[stem '_both_cues_by_animal.png']);
print(h,pngFiles{1},'-dpng','-r180');
close(h);

h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1750 1150]);
layout = tiledlayout(h,2,3,'Padding','compact', ...
    'TileSpacing','compact');
axesHandles = gobjects(6,1);
for pool = 5:6
    for a = 1:3
        ax = nexttile(layout,(pool-5)*3+a);
        axesHandles((pool-5)*3+a) = ax;
        plotFit(ax,results{a,pool});
        titleFit(ax,areas(a),poolNames(pool),results{a,pool});
    end
end
shareTimingAxis(axesHandles,results(:,5:6));
title(layout,['CompHalf growth-cone attention timing | ' ...
    'both cues, intact pair versus all four animals'], ...
    'FontWeight','bold');
xlabel(layout,['Six equal-count growth-distance groups per panel; ' ...
    'V1 omits group 1 from regression; 95% site-bootstrap CI']);
pngFiles{2} = fullfile(figureDir,[stem '_intact_vs_all_four.png']);
print(h,pngFiles{2},'-dpng','-r180');
close(h);

OUT = struct();
OUT.result = results;
OUT.summary = summary;
OUT.compositionSummary = compositionSummary;
OUT.options = opt;
OUT.sourceAttentionFile = attentionFile;
OUT.sourcePredictorFile = predictorFile;
OUT.sourceTraceCacheFile = traceCacheFile;
OUT.sourceTrialFile = trialFile;
OUT.pngFiles = pngFiles;
OUT.description = ['The original site-quartet T-D traces are pooled ' ...
    'before distance grouping and timing fitting. Both cues are ' ...
    'combined within each animal; the intact pair and all four ' ...
    'animals are additionally combined. Each site contributes ' ...
    'equally within a distance group. Six equal-count groups, ' ...
    'shared-slope sigmoid t50 and site-bootstrap CI match the ' ...
    'separate-cue CompHalf analysis. V1 omits group 1 from its ' ...
    'selected regression. Pooled slopes are descriptive and can ' ...
    'be confounded by cue or animal composition across bins.'];
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
OUT.compositionFile = fullfile(metadataDir, ...
    [stem '_bin_composition.csv']);
writetable(summary,OUT.summaryFile);
writetable(compositionSummary,OUT.compositionFile);
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end

function validateTraceCache(combo,source,sourceRows,sites, ...
        eligibleQuartets,predictor,objects,late,timeMs)
t = combo.table;
assert(height(t)==size(combo.trace,1) && ...
    size(combo.trace,2)==numel(timeMs) && ...
    all(isfinite(t.growthCone)), ...
    'Trace cache has invalid dimensions or distances.');
[knownSite,siteIndex] = ismember(t.site,sites);
[knownQuartet,quartetIndex] = ismember(t.quartet,eligibleQuartets);
assert(all(knownSite & knownQuartet), ...
    'Trace cache includes an ineligible site or quartet.');
linear = sub2ind(size(predictor.objectCode), ...
    t.site,t.quartet);
code = double(predictor.objectCode(linear));
assert(all(code>=1 & code<=4) && ...
    all(t.object==objects(code)) && ...
    all(t.cueIndex==double(predictor.activeCue(linear))) && ...
    max(abs(t.growthCone- ...
    predictor.growthCone(linear)))<1e-9, ...
    'Trace cache object, cue, or path cost disagrees with predictor.');
sourceLinear = sub2ind(size(source.targetByQuartet), ...
    sourceRows(siteIndex),quartetIndex);
expected = source.targetByQuartet(sourceLinear)- ...
    source.distractorByQuartet(sourceLinear);
observed = mean(double(combo.trace(:,late)),2,'omitnan');
assert(all(isfinite(expected)) && ...
    max(abs(observed-expected))<1e-5, ...
    'Trace cache late T-D values disagree with attention analysis.');
end

function composition = groupComposition(t,objects,nGroups)
group = (1:nGroups).';
nSiteQuartets = zeros(nGroups,1);
fractionCue1 = nan(nGroups,1);
fractionByObject = nan(nGroups,numel(objects));
for g = 1:nGroups
    use = t.group==g;
    nSiteQuartets(g) = nnz(use);
    fractionCue1(g) = mean(t.cueIndex(use)==1);
    for obj = 1:numel(objects)
        fractionByObject(g,obj) = mean(t.object(use)==objects(obj));
    end
end
composition = table(group,nSiteQuartets,fractionCue1, ...
    fractionByObject,'VariableNames',{'group', ...
    'nSiteQuartets','fractionCue1','fractionByObject'});
end

function titleFit(ax,area,pool,result)
title(ax,{sprintf('%s | %s',area,pool), ...
    sprintf(['%d site-quartets, %d groups; slope ' ...
    '%.1f [%.1f, %.1f] ms/cone'], ...
    height(result.comboTable),nnz(result.selectedMask), ...
    result.slopeSelected,result.slopeCILow, ...
    result.slopeCIHigh)},'FontWeight','bold');
end

function shareTimingAxis(axesHandles,results)
finiteT50 = [];
for k = 1:numel(results)
    g = results{k}.groupTable;
    finiteT50 = [finiteT50;g.t50CILow;g.t50CIHigh]; %#ok<AGROW>
end
finiteT50 = finiteT50(isfinite(finiteT50));
if isempty(finiteT50); return; end
yLimits = [floor(min(finiteT50)/50)*50-50, ...
    ceil(max(finiteT50)/50)*50+50];
for k = 1:numel(axesHandles)
    ylim(axesHandles(k),yLimits);
end
end

function result = fitSubset(areaName,sites,combo,timeMs,opt)
nGroups = opt.NGroups;
[~,order] = sort(combo.table.growthCone,'ascend');
group = zeros(height(combo.table),1);
for rank = 1:numel(order)
    group(order(rank)) = floor((rank-1)*nGroups/numel(order))+1;
end
combo.table.group = group;
nTimes = numel(timeMs);
siteGroup = nan(numel(sites),nGroups,nTimes,'single');
for i = 1:numel(sites)
    for g = 1:nGroups
        rows = combo.table.site==sites(i) & group==g;
        if any(rows)
            siteGroup(i,g,:) = mean(combo.trace(rows,:),1,'omitnan');
        end
    end
end
baselineMask = timeMs>=opt.BaselineWindowMs(1) & ...
    timeMs<=opt.BaselineWindowMs(2);
baseline = mean(siteGroup(:,:,baselineMask),3,'omitnan');
siteGroup = siteGroup-baseline;
smoothSamples = max(1,round(opt.SmoothWindowMs/ ...
    median(diff(timeMs))));
if mod(smoothSamples,2)==0; smoothSamples = smoothSamples+1; end
siteGroup = movmean(siteGroup,smoothSamples,3,'omitnan');
groupMean = reshape(mean(siteGroup,1,'omitnan'),nGroups,nTimes);
growthMedian = nan(nGroups,1);
nCombinations = zeros(nGroups,1);
nGroupSites = zeros(nGroups,1);
for g = 1:nGroups
    rows = group==g;
    growthMedian(g) = median(combo.table.growthCone(rows));
    nCombinations(g) = nnz(rows);
    nGroupSites(g) = numel(unique(combo.table.site(rows)));
end
fitSample = mod(timeMs-timeMs(1),opt.FitSampleStepMs)==0;
G = makeFitInput(groupMean(:,fitSample),timeMs(fitSample), ...
    growthMedian);
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',opt.FitStartMs,'fitEndMs',opt.FitEndMs, ...
    'smoothW',1,'plotMode','none', ...
    'useT50SEWeightedRegression',false,'verbose',false);
t50 = fit.summary.t50;
bootT50 = nan(opt.BootstrapIterations,nGroups);
bootMean = nan(opt.BootstrapIterations,nGroups,nTimes,'single');
for b = 1:opt.BootstrapIterations
    draw = randi(numel(sites),numel(sites),1);
    meanTrace = reshape(mean(siteGroup(draw,:,:),1,'omitnan'), ...
        nGroups,nTimes);
    bootMean(b,:,:) = single(meanTrace);
    G = makeFitInput(meanTrace(:,fitSample),timeMs(fitSample), ...
        growthMedian);
    try
        bootFit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
            'fitStartMs',opt.FitStartMs,'fitEndMs',opt.FitEndMs, ...
            'smoothW',1,'plotMode','none', ...
            'useT50SEWeightedRegression',false,'verbose',false);
        bootT50(b,:) = bootFit.summary.t50.';
    catch
        % A failed resampled fit contributes no bootstrap estimate.
    end
end
onset = nan(nGroups,1);
minimumSamples = max(1,ceil(opt.SustainedOnsetMs/ ...
    median(diff(timeMs))));
for g = 1:nGroups
    values = double(squeeze(bootMean(:,g,:)));
    lower = prctile(values,2.5,1);
    candidate = timeMs>=opt.OnsetSearchStartMs & ...
        timeMs<=opt.FitEndMs & lower>0;
    runLength = conv(double(candidate), ...
        ones(1,minimumSamples),'valid');
    first = find(runLength>=minimumSamples,1,'first');
    if ~isempty(first); onset(g) = timeMs(first); end
end
identified = isfinite(onset) & isfinite(t50);
selected = identified;
if areaName=="V1"; selected(1) = false; end
allSlope = slopeFit(growthMedian,t50,identified);
selectedSlope = slopeFit(growthMedian,t50,selected);
bootSlope = nan(opt.BootstrapIterations,1);
for b = 1:opt.BootstrapIterations
    available = selected(:).' & isfinite(bootT50(b,:));
    if nnz(available)>=2
        drawFit = slopeFit(growthMedian,bootT50(b,:).', ...
            available(:));
        bootSlope(b) = drawFit.slope;
    end
end
finiteSlope = bootSlope(isfinite(bootSlope));
slopeCI = [NaN NaN];
if ~isempty(finiteSlope)
    slopeCI = prctile(finiteSlope,[2.5 97.5]);
end
result = struct();
result.groupTable = table((1:nGroups).',nCombinations, ...
    nGroupSites,growthMedian,t50, ...
    percentileColumns(bootT50,2.5), ...
    percentileColumns(bootT50,97.5),onset,identified, ...
    'VariableNames',{'group','nCombinations','nSites', ...
    'growthMedian','t50','t50CILow','t50CIHigh', ...
    'sustainedCIOnset','timingIdentifiable'});
result.comboTable = combo.table;
result.groupMean = groupMean;
result.slopeAll = allSlope.slope;
result.slopeSelected = selectedSlope.slope;
result.slopeCILow = slopeCI(1);
result.slopeCIHigh = slopeCI(2);
result.regressionR2 = selectedSlope.r2;
result.regressionPValue = selectedSlope.pValue;
result.selectedMask = selected;
result.bootstrapT50 = bootT50;
result.nValidBootstrap = nnz(isfinite(bootSlope));
end

function G = makeFitInput(groupMean,timeMs,growthMedian)
G = struct();
G.groupMeanSigned = double(groupMean);
G.timeWindows = [double(timeMs(:)),double(timeMs(:))];
n = numel(growthMedian);
G.groupSummary = table((1:n).',growthMedian(:), ...
    growthMedian(:), ...
    'VariableNames',{'groupIdx','alongMin','alongMax'});
G.meta = struct('groupingVar','growthCone');
end

function value = percentileColumns(matrix,percentile)
value = nan(size(matrix,2),1);
for g = 1:size(matrix,2)
    finite = matrix(isfinite(matrix(:,g)),g);
    if ~isempty(finite)
        value(g) = prctile(finite,percentile);
    end
end
end

function result = slopeFit(x,y,mask)
x = double(x(mask));
y = double(y(mask));
result = struct('slope',NaN,'intercept',NaN, ...
    'r2',NaN,'pValue',NaN);
if numel(x)<2; return; end
X = [ones(numel(x),1) x(:)];
beta = X\y(:);
residual = y(:)-X*beta;
result.intercept = beta(1);
result.slope = beta(2);
ssTotal = sum((y(:)-mean(y)).^2);
if ssTotal>0
    result.r2 = 1-sum(residual.^2)/ssTotal;
end
df = numel(x)-2;
if df>0
    covariance = (sum(residual.^2)/df)*inv(X.'*X); %#ok<MINV>
    se = sqrt(max(covariance(2,2),0));
    if se>0
        statistic = result.slope/se;
        result.pValue = betainc(df/(df+statistic.^2),df/2,0.5);
    elseif result.slope==0
        result.pValue = 1;
    end
end
end

function plotFit(ax,result)
g = result.groupTable;
hold(ax,'on');
valid = isfinite(g.t50) & isfinite(g.growthMedian);
for k = find(valid).'
    if isfinite(g.t50CILow(k)) && isfinite(g.t50CIHigh(k))
        errorbar(ax,g.growthMedian(k),g.t50(k), ...
            g.t50(k)-g.t50CILow(k), ...
            g.t50CIHigh(k)-g.t50(k),'o', ...
            'Color',[0.2 0.2 0.2], ...
            'MarkerFaceColor',[0.25 0.65 0.48], ...
            'MarkerSize',7,'CapSize',0);
    else
        plot(ax,g.growthMedian(k),g.t50(k),'o', ...
            'MarkerFaceColor',[0.25 0.65 0.48]);
    end
end
omitted = valid & ~result.selectedMask;
plot(ax,g.growthMedian(omitted),g.t50(omitted),'o', ...
    'MarkerFaceColor','w', ...
    'MarkerEdgeColor',[0.4 0.4 0.4],'MarkerSize',8);
if nnz(result.selectedMask)>=2 && ...
        isfinite(result.slopeSelected)
    x = g.growthMedian(result.selectedMask);
    fit = slopeFit(g.growthMedian,g.t50,result.selectedMask);
    xx = linspace(min(x),max(x),100);
    plot(ax,xx,fit.intercept+fit.slope*xx,'-', ...
        'Color',[0.8 0.16 0.12],'LineWidth',1.8);
end
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Predicted cue-to-RF distance (growth cones)');
ylabel(ax,'Attention timing t50 (ms)');
end
