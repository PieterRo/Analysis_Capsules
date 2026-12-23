function OUT = Analyze_CompNat_Growth_Cone_Attention_Timing(varargin)
% Fit attention timing versus cue-to-RF growth cost by animal and cue.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompNat'));
addParameter(p,'Alpha',0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x>0 && x<1);
addParameter(p,'NGroups',6, ...
    @(x) isnumeric(x) && isscalar(x) && x>=3 && x==floor(x));
addParameter(p,'SmoothWindowMs',15, ...
    @(x) isnumeric(x) && isscalar(x) && x>=0);
addParameter(p,'BaselineWindowMs',[-150 -1], ...
    @(x) isnumeric(x) && numel(x)==2 && x(1)<x(2));
addParameter(p,'FitStartMs',80, ...
    @(x) isnumeric(x) && isscalar(x) && x>=0);
addParameter(p,'FitEndMs',450, ...
    @(x) isnumeric(x) && isscalar(x) && x>=0);
addParameter(p,'FitSampleStepMs',5, ...
    @(x) isnumeric(x) && isscalar(x) && x>=1);
addParameter(p,'OnsetSearchStartMs',50, ...
    @(x) isnumeric(x) && isscalar(x) && x>=0);
addParameter(p,'SustainedOnsetMs',20, ...
    @(x) isnumeric(x) && isscalar(x) && x>=1);
addParameter(p,'BootstrapIterations',300, ...
    @(x) isnumeric(x) && isscalar(x) && x>=20 && x==floor(x));
addParameter(p,'RandomSeed',14320, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
parse(p,varargin{:});
opt = p.Results;
assert(opt.FitStartMs<opt.FitEndMs);
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figuresDir = fullfile(char(opt.OutputRoot),'figures');
attentionFile = fullfile(metadataDir, ...
    'comp_nat_attention_index_histograms_V1_V4_IT_300_500ms.mat');
predictorFile = fullfile(metadataDir, ...
    'comp_nat_growth_cone_predictors_N.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_nat', ...
    'ObjAtt_Shapes_comp_nat_MUA_trials.mat');
assert(isfile(attentionFile) && isfile(predictorFile) && ...
    isfile(trialFile),'A required CompNat input is missing.');
A = load(attentionFile,'OUT');
P = load(predictorFile,'OUT');
attention = A.OUT;
predictor = P.OUT;
S = load(attention.sourceSelectionFile,'OUT');
selection = S.OUT.siteTable;
session = load(predictor.sourceSessionFile,'ALLMAT');
assert(abs(predictor.minimumInscribedDiameterDeg-1)<1e-12, ...
    'The primary timing fit requires the Comp4 1-degree cone floor.');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && predictor.nSites==nAllSites && ...
    predictor.nQuartets==80 && ...
    isequal(timeMs,-200:499) && size(trialInfo,1)==nTrials, ...
    'Predictor and raw trial dimensions disagree.');
stimulus = trialInfo(:,1);
correct = trialInfo(:,9)==1;
assert(all(stimulus>=1 & stimulus<=160 & ...
    stimulus==floor(stimulus)), 'Invalid stimulus IDs.');
trialsByStimulus = cell(160,1);
for stim = 1:160
    trialsByStimulus{stim} = find(correct & stimulus==stim);
end
oldRng = rng;
cleanupRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');

areaNames = ["V1";"V4";"IT"];
objectNames = ["monkey";"crocodile"];
results = cell(3,2,2);
summaryRows = cell(12,1);
traceCacheFile = fullfile(metadataDir, ...
    'comp_nat_growth_cone_attention_traces_cache.mat');
if isfile(traceCacheFile)
    cached = load(traceCacheFile,'traceCache');
    traceCache = cached.traceCache;
    assert(iscell(traceCache) && numel(traceCache)==3, ...
        'Invalid CompNat growth-timing trace cache.');
else
    traceCache = cell(3,1);
end
for a = 1:3
    source = attention.area(a);
    assert(source.area==areaNames(a), ...
        'Saved attention area order changed.');
    selected = source.siteTable.validSite & ...
        source.siteTable.pValue<opt.Alpha;
    sourceRows = find(selected);
    sites = double(source.siteTable.site(selected));
    assert(~isempty(sites),'No attention-significant sites in %s.', ...
        areaNames(a));
    if ~isempty(traceCache{a}) && ...
            isequal(traceCache{a}.sites,sites)
        combo = traceCache{a}.combo;
        fprintf('%s growth timing: reused verified raw-trial traces\n', ...
            areaNames(a));
    else
        combo = buildTraces(m,nTrials,nTimes,trialsByStimulus, ...
            source,sourceRows,sites,predictor,selection, ...
            session.ALLMAT,timeMs);
        traceCache{a} = struct('sites',sites,'combo',combo);
        save(traceCacheFile,'traceCache','-v7.3');
    end
    for obj = 1:2
        for cue = 1:2
            rows = combo.table.object==objectNames(obj) & ...
                combo.table.cueIndex==cue;
            assert(any(rows),'No %s %s cue-%d observations.', ...
                areaNames(a),objectNames(obj),cue);
            subset = struct('table',combo.table(rows,:), ...
                'trace',combo.trace(rows,:));
            result = fitSubset(areaNames(a),sites,subset,timeMs,opt);
            result.area = areaNames(a);
            result.object = objectNames(obj);
            result.cueIndex = cue;
            results{a,obj,cue} = result;
            k = (a-1)*4+(obj-1)*2+cue;
            summaryRows{k} = table(areaNames(a),objectNames(obj), ...
                cue,numel(unique(subset.table.site)), ...
                height(subset.table), ...
                nnz(result.groupTable.timingIdentifiable), ...
                result.slopeAll,result.slopeSelected, ...
                result.slopeCILow,result.slopeCIHigh, ...
                result.regressionR2,result.regressionPValue, ...
                result.nValidBootstrap, ...
                'VariableNames',{'area','object','cueIndex', ...
                'nSites','nSitePairs','nIdentifiedGroups', ...
                'slopeAll','slopeSelected','slopeCILow', ...
                'slopeCIHigh','regressionR2', ...
                'regressionPValue','nValidBootstrap'});
            fprintf('%s %s cue %d: %d site-pairs, %d onset groups, slope %.3g ms/cone\n', ...
                areaNames(a),objectNames(obj),cue, ...
                height(subset.table), ...
                nnz(result.groupTable.timingIdentifiable), ...
                result.slopeSelected);
        end
    end
end
summary = vertcat(summaryRows{:});
stem = 'comp_nat_growth_cone_attention_timing_by_object_and_cue';
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
pngFiles = cell(2,1);
for cue = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[50 50 1700 1750]);
    layout = tiledlayout(h,3,2,'Padding','compact', ...
        'TileSpacing','compact');
    axesHandles = gobjects(6,1);
    for a = 1:3
        for obj = 1:2
            r = results{a,obj,cue};
            ax = nexttile(layout,(a-1)*2+obj);
            axesHandles((a-1)*2+obj) = ax;
            plotFit(ax,r);
            title(ax,{sprintf('%s | %s | cue %d', ...
                areaNames(a),objectNames(obj),cue), ...
                sprintf('%d site-pairs, %d groups; slope %.1f [%.1f, %.1f] ms/cone', ...
                height(r.comboTable), ...
                nnz(r.selectedMask),r.slopeSelected, ...
                r.slopeCILow,r.slopeCIHigh)}, ...
                'FontWeight','bold');
        end
    end
    finiteT50 = [];
    for a = 1:3
        for obj = 1:2
            g = results{a,obj,cue}.groupTable;
            finiteT50 = [finiteT50;g.t50CILow;g.t50CIHigh]; %#ok<AGROW>
        end
    end
    finiteT50 = finiteT50(isfinite(finiteT50));
    if ~isempty(finiteT50)
        yLimits = [floor(min(finiteT50)/50)*50-50, ...
            ceil(max(finiteT50)/50)*50+50];
        for k = 1:numel(axesHandles)
            ylim(axesHandles(k),yLimits);
        end
    end
    title(layout,sprintf('CompNat growth-cone attention timing | cue %d',cue), ...
        'FontWeight','bold');
    xlabel(layout,['Six equal-count growth-distance groups per panel; ' ...
        'V1 omits group 1 from regression; 95% site-bootstrap CI']);
    pngFiles{cue} = fullfile(figuresDir, ...
        sprintf('%s_cue%d.png',stem,cue));
    print(h,pngFiles{cue},'-dpng','-r180');
    close(h);
end

OUT = struct();
OUT.description = ['CompNat object-specific, cue-specific growth-cone ' ...
    'attention timing using the Comp4 path cost, six equal-count ' ...
    'distance groups, 15 ms smoothed site-mean T-D traces, shared-' ...
    'slope sigmoid t50, and site-bootstrap confidence intervals. ' ...
    'Sites are selected by the pooled 300-500 ms attention test. ' ...
    'The displayed V1 slope omits group 1 as in the final Comp4 ' ...
    'cue-specific sensitivity analysis; V4 and IT use all groups ' ...
    'with an identifiable sustained attention onset.'];
OUT.result = results;
OUT.summary = summary;
OUT.options = opt;
OUT.sourceAttentionFile = attentionFile;
OUT.sourcePredictorFile = predictorFile;
OUT.sourceTrialFile = trialFile;
OUT.pngFiles = pngFiles;
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
fprintf('Saved %s\nSaved %s\n',pngFiles{1},pngFiles{2});
end


function combo = buildTraces(m,nTrials,nTimes,trialsByStimulus, ...
        source,sourceRows,sites,predictor,selection,conditions,timeMs)
nMaximum = numel(sites)*numel(source.eligiblePairs);
trace = nan(nMaximum,nTimes,'single');
siteColumn = nan(nMaximum,1);
pairColumn = nan(nMaximum,1);
objectColumn = strings(nMaximum,1);
cueColumn = nan(nMaximum,1);
growthColumn = nan(nMaximum,1);
next = 0;
for i = 1:numel(sites)
    site = sites(i);
    raw = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(raw),[nTrials nTimes]) && ...
        selection.site(site)==site && ...
        isfinite(selection.sdSpont(site)) && ...
        selection.sdSpont(site)>0, ...
        'Raw response or normalization invalid at site %d.',site);
    stimulusMean = nan(160,nTimes,'single');
    for stim = 1:160
        rows = trialsByStimulus{stim};
        stimulusMean(stim,:) = single(( ...
            mean(raw(rows,:),1,'omitnan') - ...
            selection.muSpont(site)) ./selection.sdSpont(site));
    end
    first = next+1;
    for k = 1:numel(source.eligiblePairs)
        object = source.rfObjectByPair(sourceRows(i),k);
        if object==""
            continue;
        end
        pair = source.eligiblePairs(k);
        growth = predictor.growthCone(site,pair);
        cue = double(predictor.activeCue(site,pair));
        assert(isfinite(growth) && ismember(cue,[1 2]), ...
            'Missing growth prediction for site %d pair %d.', ...
            site,pair);
        odd = 2*pair-1;
        even = odd+1;
        if predictor.objectCode(site,pair)==1
            focalClass = 2;
        else
            focalClass = 1;
        end
        assert((object=="monkey" && focalClass==2) || ...
            (object=="crocodile" && focalClass==1), ...
            'RF object disagrees with growth prediction.');
        if conditions(odd,5)==focalClass
            targetStim = even;
            distractorStim = odd;
        else
            targetStim = odd;
            distractorStim = even;
        end
        late = timeMs>=300 & timeMs<500;
        assert(abs(mean(double(stimulusMean(targetStim,late)), ...
            'omitnan')-source.targetByPair(sourceRows(i),k))<1e-5 && ...
            abs(mean(double(stimulusMean(distractorStim,late)), ...
            'omitnan')-source.distractorByPair(sourceRows(i),k))<1e-5, ...
            'Raw pair means do not match source at site %d pair %d.', ...
            site,pair);
        next = next+1;
        trace(next,:) = stimulusMean(targetStim,:) - ...
            stimulusMean(distractorStim,:);
        siteColumn(next) = site;
        pairColumn(next) = pair;
        objectColumn(next) = object;
        cueColumn(next) = cue;
        growthColumn(next) = growth;
    end
    assert(next-first+1==source.siteTable.nPairs(sourceRows(i)), ...
        'Pair count differs at site %d.',site);
    siteRows = first:next;
    late = timeMs>=300 & timeMs<500;
    observed = mean(mean(double(trace(siteRows,late)),2, ...
        'omitnan'),'omitnan');
    expected = source.siteTable.muT(sourceRows(i)) - ...
        source.siteTable.muD(sourceRows(i));
    assert(abs(observed-expected)<1e-5, ...
        'Time-resolved T-D does not reproduce site %d.',site);
    if i==1 || mod(i,20)==0 || i==numel(sites)
        fprintf('%s growth timing: site %d/%d\n', ...
            source.area,i,numel(sites));
    end
end
trace = trace(1:next,:);
comboTable = table(siteColumn(1:next),pairColumn(1:next), ...
    objectColumn(1:next),cueColumn(1:next), ...
    growthColumn(1:next), ...
    'VariableNames',{'site','pair','object','cueIndex', ...
    'growthCone'});
combo = struct('table',comboTable,'trace',trace);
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
if mod(smoothSamples,2)==0
    smoothSamples = smoothSamples+1;
end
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
fitSample = false(size(timeMs));
fitSample(mod(timeMs-timeMs(1),opt.FitSampleStepMs)==0) = true;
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
            'fitStartMs',opt.FitStartMs, ...
            'fitEndMs',opt.FitEndMs,'smoothW',1, ...
            'plotMode','none', ...
            'useT50SEWeightedRegression',false, ...
            'verbose',false);
        bootT50(b,:) = bootFit.summary.t50.';
    catch
        % Retain failed bootstrap fits as NaN.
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
    if ~isempty(first)
        onset(g) = timeMs(first);
    end
end
identified = isfinite(onset) & isfinite(t50);
selected = identified;
if areaName=="V1"
    selected(1) = false;
end
allSlope = slopeFit(growthMedian,t50,identified);
selectedSlope = slopeFit(growthMedian,t50,selected);
bootSlope = nan(opt.BootstrapIterations,1);
for b = 1:opt.BootstrapIterations
    available = selected(:).' & isfinite(bootT50(b,:));
    if nnz(available)>=2
        fitDraw = slopeFit(growthMedian,bootT50(b,:).', ...
            available(:));
        bootSlope(b) = fitDraw.slope;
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
result.smoothSamples = smoothSamples;
end


function G = makeFitInput(groupMean,timeMs,growthMedian)
G = struct();
G.groupMeanSigned = double(groupMean);
G.timeWindows = [double(timeMs(:)),double(timeMs(:))];
nGroups = numel(growthMedian);
G.groupSummary = table((1:nGroups).',growthMedian(:), ...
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
if numel(x)<2
    return;
end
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
        result.pValue = betainc(df/(df+statistic.^2), ...
            df/2,0.5);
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
    'MarkerEdgeColor',[0.4 0.4 0.4], ...
    'MarkerSize',8);
if nnz(result.selectedMask)>=2 && ...
        isfinite(result.slopeSelected)
    x = g.growthMedian(result.selectedMask);
    fit = slopeFit(g.growthMedian,g.t50,result.selectedMask);
    xx = linspace(min(x),max(x),100);
    plot(ax,xx,fit.intercept+fit.slope*xx,'-', ...
        'Color',[0.8 0.16 0.12],'LineWidth',1.8);
end
grid(ax,'on');
box(ax,'off');
xlabel(ax,'Predicted cue-to-RF distance (growth cones)');
ylabel(ax,'Attention timing t50 (ms)');
end
