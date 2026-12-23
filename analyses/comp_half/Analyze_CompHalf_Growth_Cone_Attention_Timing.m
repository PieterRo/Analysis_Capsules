function OUT = Analyze_CompHalf_Growth_Cone_Attention_Timing(varargin)
% Fit attention timing versus growth-cone cost by animal and cue.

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
selectionFile = fullfile(metadataDir, ...
    'comp_half_visual_responsiveness_object_windows_N.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
assert(isfile(attentionFile) && isfile(predictorFile) && ...
    isfile(selectionFile) && isfile(trialFile), ...
    'A required CompHalf timing input is missing.');
A = load(attentionFile,'OUT'); attention = A.OUT;
A = load(predictorFile,'OUT'); predictor = A.OUT;
A = load(selectionFile,'OUT'); selection = A.OUT.siteTable;
session = load(predictor.sourceSessionFile,'ALLMAT');
assert(abs(predictor.minimumInscribedDiameterDeg-1)<1e-12, ...
    'The primary fit requires the 1-degree cone floor.');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nSitesAll,nTrials,nTimes] = size(m,'ALLMUA');
assert(nSitesAll==1024 && predictor.nSites==nSitesAll && ...
    predictor.nQuartets==149 && isequal(timeMs,-200:499) && ...
    size(trialInfo,1)==nTrials && ...
    all(max(abs(trialInfo(:,1:9)- ...
    session.ALLMAT(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Predictor and neural trial dimensions disagree.');
correct = trialInfo(:,10)==1;
trialsByStimulus = cell(596,1);
for stimulus = 1:596
    trialsByStimulus{stimulus} = find(correct & ...
        trialInfo(:,1)==stimulus);
end
correctCounts = reshape(cellfun(@numel,trialsByStimulus),4,149);
eligibleCounts = correctCounts(:,attention.eligibleQuartets);
assert(all(eligibleCounts(:)>= ...
    attention.options.MinimumTrialsPerStimulus), ...
    'An eligible stimulus has too few correct trials.');
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');

areas = ["V1";"V4";"IT"];
objects = ["crocodile";"monkey";"cronkey";"moncodile"];
results = cell(3,4,2);
summaryRows = cell(24,1);
cacheFile = fullfile(metadataDir, ...
    'comp_half_growth_cone_attention_traces_cache.mat');
if isfile(cacheFile)
    cached = load(cacheFile,'traceCache');
    traceCache = cached.traceCache;
    assert(iscell(traceCache) && numel(traceCache)==3, ...
        'Invalid trace cache.');
else
    traceCache = cell(3,1);
end
for a = 1:3
    source = attention.area{a};
    assert(source.area==areas(a));
    chosen = source.siteTable.validSite & ...
        source.siteTable.pValue<opt.Alpha;
    sourceRows = find(chosen);
    sites = double(source.siteTable.site(chosen));
    assert(~isempty(sites),'No significant sites in %s.',areas(a));
    if ~isempty(traceCache{a}) && ...
            isequal(traceCache{a}.sites,sites)
        combo = traceCache{a}.combo;
        fprintf('%s: reused verified raw-trial traces\n',areas(a));
    else
        combo = buildTraces(m,nTrials,nTimes,trialsByStimulus, ...
            source,sourceRows,sites,predictor,selection, ...
            session.ALLMAT,attention.eligibleQuartets,timeMs);
        traceCache{a} = struct('sites',sites,'combo',combo);
        save(cacheFile,'traceCache','-v7.3');
    end
    for object = 1:4
        for cue = 1:2
            use = combo.table.object==objects(object) & ...
                combo.table.cueIndex==cue;
            assert(any(use),'No %s %s cue-%d observations.', ...
                areas(a),objects(object),cue);
            subset = struct('table',combo.table(use,:), ...
                'trace',combo.trace(use,:));
            result = fitSubset(areas(a),sites,subset,timeMs,opt);
            result.area = areas(a);
            result.object = objects(object);
            result.cueIndex = cue;
            results{a,object,cue} = result;
            index = (a-1)*8+(object-1)*2+cue;
            summaryRows{index} = table(areas(a),objects(object),cue, ...
                numel(unique(subset.table.site)), ...
                height(subset.table), ...
                nnz(result.groupTable.timingIdentifiable), ...
                result.slopeAll,result.slopeSelected, ...
                result.slopeCILow,result.slopeCIHigh, ...
                result.regressionR2,result.regressionPValue, ...
                result.nValidBootstrap, ...
                'VariableNames',{'area','object','cueIndex', ...
                'nSites','nSiteQuartets','nIdentifiedGroups', ...
                'slopeAll','slopeSelected','slopeCILow', ...
                'slopeCIHigh','regressionR2','regressionPValue', ...
                'nValidBootstrap'});
            fprintf(['%s %s cue %d: %d site-quartets, %d onset ' ...
                'groups, slope %.3g ms/cone\n'],areas(a), ...
                objects(object),cue,height(subset.table), ...
                nnz(result.groupTable.timingIdentifiable), ...
                result.slopeSelected);
        end
    end
end
summary = vertcat(summaryRows{:});
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'comp_half_growth_cone_attention_timing_by_object_and_cue';
pngFiles = cell(2,1);
for cue = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[50 50 2350 1750]);
    layout = tiledlayout(h,3,4,'Padding','compact', ...
        'TileSpacing','compact');
    axesHandles = gobjects(12,1);
    finiteT50 = [];
    for a = 1:3
        for object = 1:4
            r = results{a,object,cue};
            ax = nexttile(layout,(a-1)*4+object);
            axesHandles((a-1)*4+object) = ax;
            plotFit(ax,r);
            title(ax,{sprintf('%s | %s | cue %d', ...
                areas(a),objects(object),cue), ...
                sprintf(['%d site-quartets, %d groups; slope ' ...
                '%.1f [%.1f, %.1f] ms/cone'], ...
                height(r.comboTable),nnz(r.selectedMask), ...
                r.slopeSelected,r.slopeCILow,r.slopeCIHigh)}, ...
                'FontWeight','bold');
            finiteT50 = [finiteT50; ...
                r.groupTable.t50CILow; ...
                r.groupTable.t50CIHigh]; %#ok<AGROW>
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
    title(layout,sprintf( ...
        'CompHalf growth-cone attention timing | cue %d',cue), ...
        'FontWeight','bold');
    xlabel(layout,['Six equal-count growth-distance groups per panel; ' ...
        'V1 omits group 1 from regression; 95% site-bootstrap CI']);
    pngFiles{cue} = fullfile(figureDir, ...
        sprintf('%s_cue%d.png',stem,cue));
    print(h,pngFiles{cue},'-dpng','-r180');
    close(h);
end
OUT = struct();
OUT.result = results;
OUT.summary = summary;
OUT.options = opt;
OUT.sourceAttentionFile = attentionFile;
OUT.sourcePredictorFile = predictorFile;
OUT.sourceTrialFile = trialFile;
OUT.pngFiles = pngFiles;
OUT.description = ['CompHalf cue- and animal-specific growth-cone ' ...
    'attention timing with the Comp4 path cost, six equal-count ' ...
    'groups, 15 ms smoothed site-mean T-D traces, shared-slope ' ...
    'sigmoid t50, and site-bootstrap CI. Forest and city are averaged ' ...
    'within each attention state and quartet. Sites are selected by ' ...
    'the 300-500 ms attention test. V1 omits group 1 from its ' ...
    'selected regression; V4 and IT use all identifiable groups.'];
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end

function combo = buildTraces(m,nTrials,nTimes,trialsByStimulus, ...
        source,sourceRows,sites,predictor,selection,conditions, ...
        eligibleQuartets,timeMs)
capacity = numel(sites)*numel(eligibleQuartets);
trace = nan(capacity,nTimes,'single');
siteColumn = nan(capacity,1);
quartetColumn = nan(capacity,1);
objectColumn = strings(capacity,1);
cueColumn = nan(capacity,1);
growthColumn = nan(capacity,1);
next = 0;
late = timeMs>=300 & timeMs<500;
for i = 1:numel(sites)
    site = sites(i);
    raw = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(raw),[nTrials nTimes]) && ...
        selection.site(site)==site && ...
        isfinite(selection.sdSpont(site)) && ...
        selection.sdSpont(site)>0, ...
        'Raw response or normalization invalid at site %d.',site);
    stimulusMean = nan(596,nTimes,'single');
    for k = 1:numel(eligibleQuartets)
        q = eligibleQuartets(k);
        stimuli = 4*(q-1)+(1:4);
        for j = 1:4
            stimulus = stimuli(j);
            rows = trialsByStimulus{stimulus};
            stimulusMean(stimulus,:) = single(( ...
                mean(raw(rows,:),1,'omitnan')- ...
                selection.muSpont(site))/selection.sdSpont(site));
        end
    end
    first = next+1;
    for k = 1:numel(eligibleQuartets)
        q = eligibleQuartets(k);
        code = predictor.objectCode(site,q);
        if code==0; continue; end
        growth = predictor.growthCone(site,q);
        cue = double(predictor.activeCue(site,q));
        assert(isfinite(growth) && ismember(cue,[1 2]), ...
            'Missing growth prediction at site %d quartet %d.',site,q);
        names = ["crocodile";"monkey";"cronkey";"moncodile"];
        object = names(code);
        stimuli = 4*(q-1)+(1:4);
        firstForeground = mean(stimulusMean(stimuli(1:2),:),1);
        secondForeground = mean(stimulusMean(stimuli(3:4),:),1);
        if predictor.cueByObject(q,code)~=cue
            error('Cue bookkeeping disagrees at quartet %d.',q);
        end
        % The first foreground is the secondary animal; the second is primary.
        primaryClass = 2*conditions(stimuli(1),9)+ ...
            conditions(stimuli(1),5);
        if primaryClass==code
            t = secondForeground;
            d = firstForeground;
        else
            t = firstForeground;
            d = secondForeground;
        end
        assert(abs(mean(double(t(late)))- ...
            source.targetByQuartet(sourceRows(i),k))<1e-5 && ...
            abs(mean(double(d(late)))- ...
            source.distractorByQuartet(sourceRows(i),k))<1e-5, ...
            'Raw quartet means do not match source at site %d.',site);
        next = next+1;
        trace(next,:) = t-d;
        siteColumn(next) = site;
        quartetColumn(next) = q;
        objectColumn(next) = object;
        cueColumn(next) = cue;
        growthColumn(next) = growth;
    end
    assert(next-first+1==source.siteTable.nQuartets(sourceRows(i)), ...
        'Quartet count differs at site %d.',site);
    observed = mean(mean(double(trace(first:next,late)),2, ...
        'omitnan'),'omitnan');
    expected = source.siteTable.meanT(sourceRows(i))- ...
        source.siteTable.meanD(sourceRows(i));
    assert(abs(observed-expected)<1e-5, ...
        'Time-resolved T-D does not reproduce site %d.',site);
    if i==1 || mod(i,25)==0 || i==numel(sites)
        fprintf('CompHalf %s growth timing: site %d/%d\n', ...
            source.area,i,numel(sites));
    end
end
trace = trace(1:next,:);
comboTable = table(siteColumn(1:next),quartetColumn(1:next), ...
    objectColumn(1:next),cueColumn(1:next), ...
    growthColumn(1:next), ...
    'VariableNames',{'site','quartet','object','cueIndex', ...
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
