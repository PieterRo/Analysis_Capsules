function OUT = Fit_CompHalf_Attention_Decoder_Timing(varargin)
% Fit timing of fixed full-data decoder scores in the pooled distance bins.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'FitStartMs',80);
addParameter(p,'FitEndMs',450);
addParameter(p,'BaselineWindowMs',[-150 -1]);
addParameter(p,'BootstrapIterations',300);
addParameter(p,'BootstrapUnit','quartet');
addParameter(p,'SiteCacheFile','');
addParameter(p,'RandomSeed',260927);
addParameter(p,'DisplayBoxcarPoints',1);
addParameter(p,'MinSitesPerSextile',5);
addParameter(p,'AggregationMode','quartet');
addParameter(p,'QuartetSubset','all');
addParameter(p,'EvaluationSubset','same');
addParameter(p,'Dataset','comp_half');
parse(p,varargin{:});
opt = p.Results;
aggregationMode = lower(string(opt.AggregationMode));
quartetSubset = lower(string(opt.QuartetSubset));
evaluationSubset = lower(string(opt.EvaluationSubset));
dataset = lower(string(opt.Dataset));
bootstrapUnit = lower(string(opt.BootstrapUnit));
if dataset=="comp_back100"
    datasetLabel = 'CompBack100';
else
    datasetLabel = 'CompHalf';
end
assert(opt.DisplayBoxcarPoints>=1 && ...
    opt.DisplayBoxcarPoints==floor(opt.DisplayBoxcarPoints) && ...
    opt.BootstrapIterations>=0 && ...
    opt.BootstrapIterations==floor(opt.BootstrapIterations) && ...
    opt.MinSitesPerSextile>=1 && ...
    ismember(aggregationMode,["quartet" "site_weighted"]) && ...
    ismember(bootstrapUnit,["quartet" "site"]) && ...
    ismember(quartetSubset,["all" "intact"]) && ...
    ismember(evaluationSubset,["same" "intact"]) && ...
    ismember(dataset,["comp_half" "comp_back100"]));
assert(evaluationSubset~="intact" || ...
    (dataset=="comp_half" && quartetSubset=="all" && ...
    aggregationMode=="quartet" && opt.MinSitesPerSextile==1), ...
    'Separate intact evaluation requires the full CompHalf min-1 decoder.');
assert(dataset~="comp_back100" || quartetSubset=="all", ...
    'CompBack100 contains only the intact animal pair.');
assert(bootstrapUnit~="site" || ...
    (aggregationMode=="quartet" && ...
    opt.MinSitesPerSextile==1), ...
    'Site bootstrap requires a min-1 quartet-mean decoder.');
inputDir = fullfile(char(opt.InputRoot),'metadata');
outputDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
sourceStem = sprintf(['%s_attention_decoder_growth_distance_' ...
    'global_bins_insample_min%d'],dataset,opt.MinSitesPerSextile);
if aggregationMode=="site_weighted"
    sourceStem = [sourceStem '_siteweighted'];
end
if quartetSubset=="intact"
    sourceStem = [sourceStem '_intact'];
end
decoderFile = fullfile(inputDir,[sourceStem '.mat']);
assert(isfile(decoderFile),'The corrected full-data decoder result is missing.');
S = load(decoderFile,'OUT'); source = S.OUT;
sourceAggregation = "quartet";
sourceDataset = "comp_half";
if isfield(source.options,'AggregationMode')
    sourceAggregation = lower(string(source.options.AggregationMode));
end
if isfield(source,'dataset')
    sourceDataset = lower(string(source.dataset));
end
assert(strcmp(source.evaluationNote,'insample') && ...
    strcmpi(source.options.GroupingMode,'pooled_reference') && ...
    source.options.MinSitesPerSextile==opt.MinSitesPerSextile && ...
    sourceAggregation==aggregationMode && ...
    sourceDataset==dataset && ...
    numel(source.eligibleQuartets)==expectedQuartets(dataset,quartetSubset), ...
    'The source does not match the requested full-data pooled-bin run.');
nQuartets = numel(source.eligibleQuartets);
siteCache = [];
if bootstrapUnit=="site"
    cacheFile = char(opt.SiteCacheFile);
    if isempty(cacheFile)
        cacheSuffix = '';
        if quartetSubset=="intact"; cacheSuffix = '_intact'; end
        cacheFile = fullfile(inputDir, ...
            ['comp_half_decoder_site_quartet_traces_dense_scale_invariant' ...
            cacheSuffix '.mat']);
    end
    assert(isfile(cacheFile),'The site-quartet contribution cache is missing.');
    C = load(cacheFile,'OUT');
    siteCache = C.OUT;
    assert(isequal(double(siteCache.eligibleQuartets(:)), ...
        double(source.eligibleQuartets(:))) && ...
        strcmp(siteCache.sourceDecoderFile,decoderFile), ...
        'The cached site contributions do not match the decoder.');
end
P = load(source.sourcePredictorFile,'OUT'); predictor = P.OUT;
if evaluationSubset=="intact"
    conditions = load(predictor.sourceSessionFile,'ALLMAT');
    eligible = double(source.eligibleQuartets(:));
    keepQuartet = conditions.ALLMAT(4*(eligible-1)+1,9)==0;
    assert(nnz(keepQuartet)==78, ...
        'The expected intact CompHalf quartets have changed.');
    source.eligibleQuartets = eligible(keepQuartet);
    for a = 1:3
        R = source.area{a};
        R.groupByQuartet = R.groupByQuartet(:,keepQuartet);
        R.signByQuartet = R.signByQuartet(:,keepQuartet);
        R.quartetDifference = R.quartetDifference(keepQuartet,:,:);
        R.curve = reshape(mean(R.quartetDifference,1,'omitnan'),6,70);
        R.nQuartetsPerGroup = reshape(sum(any( ...
            isfinite(R.quartetDifference),3),1),6,1);
        source.area{a} = R;
        if bootstrapUnit=="site"
            C = siteCache.area{a};
            selected = keepQuartet(C.quartetRow);
            C.site = C.site(selected);
            C.siteRow = C.siteRow(selected);
            C.quartet = C.quartet(selected);
            newIndex = cumsum(keepQuartet);
            C.quartetRow = newIndex(C.quartetRow(selected));
            C.trace = C.trace(selected,:);
            siteCache.area{a} = C;
        end
    end
    if bootstrapUnit=="site"
        siteCache.eligibleQuartets = source.eligibleQuartets;
    end
    nQuartets = numel(source.eligibleQuartets);
end
t = double(source.timeMs(:).');
assert(numel(t)==70 && all(diff(t)==10) && ...
    numel(source.area)==3);
if bootstrapUnit=="site"
    assert(isequal(double(siteCache.timeMs(:)),t(:)), ...
        'The site contribution cache uses a different time axis.');
end
baselineMask = t>=opt.BaselineWindowMs(1) & ...
    t<=opt.BaselineWindowMs(2);
assert(nnz(baselineMask)>=5 && opt.FitStartMs<opt.FitEndMs);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
areas = ["V1";"V4";"IT"];
results = cell(3,1);
summaryRows = cell(3,1);
slopeRows = cell(3,1);
for a = 1:3
    R = source.area{a};
    assert(R.area==areas(a) && ...
        isequal(size(R.quartetDifference),[nQuartets 6 70]) && ...
        all(R.nQuartetsPerGroup>0));
    if aggregationMode=="site_weighted"
        reconstructed = resampledMean(R,(1:nQuartets).',aggregationMode);
        assert(max(abs(reconstructed(:)-double(R.curve(:))))<1e-6, ...
            'Saved %s curve does not match the site-weighted mean.',R.area);
    end
    if bootstrapUnit=="site"
        C = siteCache.area{a};
        assert(C.area==R.area && ...
            isequal(double(C.site(:)),double(R.sites(C.siteRow))) && ...
            isequal(double(C.quartet(:)), ...
            double(source.eligibleQuartets(C.quartetRow))) && ...
            size(C.trace,2)==numel(t), ...
            'The %s site contribution cache does not match.',R.area);
        reconstructed = siteResampledMean(R,C,ones(numel(R.sites),1));
        assert(max(abs(reconstructed(:)-double(R.curve(:))))<1e-4, ...
            'Cached %s site contributions do not reproduce the curve.',R.area);
    end
    x = includedGrowthMedians(R,source.eligibleQuartets,predictor);
    Y = double(R.curve);
    Y = Y-mean(Y(:,baselineMask),2);
    fit = fitCurves(Y,t,x,opt);
    assert(all(isfinite(fit.summary.t50)) && ...
        all(fit.summary.A>0) && fit.exitflag>0, ...
        'The %s sigmoid timing fit did not converge.',R.area);
    scale = max(fit.yFit(:,t>=0 & t<=500),[],2);
    assert(all(isfinite(scale) & scale>0));
    normalizedFit = fit.yFit./scale;
    normalizedData = Y./scale;
    bootT50 = nan(opt.BootstrapIterations,6);
    for b = 1:opt.BootstrapIterations
        try
            if bootstrapUnit=="site"
                draw = randi(numel(R.sites),numel(R.sites),1);
                multiplicity = accumarray(draw,1,[numel(R.sites) 1]);
                bootMean = siteResampledMean(R,C,multiplicity);
            else
                draw = randi(nQuartets,nQuartets,1);
                bootMean = resampledMean(R,draw,aggregationMode);
            end
            bootMean = bootMean-mean(bootMean(:,baselineMask),2);
            bootFit = fitCurves(bootMean,t,x,opt);
            if bootFit.exitflag>0
                bootT50(b,:) = bootFit.summary.t50.';
            end
        catch
            % An occasional nonconvergent resample contributes no fit.
        end
    end
    t50CI = nan(6,2);
    for g = 1:6
        valid = bootT50(isfinite(bootT50(:,g)),g);
        if ~isempty(valid)
            t50CI(g,:) = prctile(valid,[2.5 97.5]);
        end
    end
    selected = true(6,1);
    if a==3; selected(1) = false; end
    allSlope = slopeFit(x,fit.summary.t50,true(6,1));
    chosenSlope = slopeFit(x,fit.summary.t50,selected);
    bootSlope = nan(opt.BootstrapIterations,1);
    for b = 1:opt.BootstrapIterations
        valid = selected & isfinite(bootT50(b,:).');
        if nnz(valid)>=2
            drawFit = slopeFit(x,bootT50(b,:).',valid);
            bootSlope(b) = drawFit.slope;
        end
    end
    validSlope = bootSlope(isfinite(bootSlope));
    slopeCI = [NaN NaN];
    if ~isempty(validSlope)
        slopeCI = prctile(validSlope,[2.5 97.5]);
    end
    results{a} = struct('area',R.area,'growthMedian',x, ...
        'fit',fit,'baselineCorrected',Y, ...
        'normalizationScale',scale, ...
        'normalizedFit',normalizedFit, ...
        'normalizedData',normalizedData, ...
        'bootstrapT50',bootT50,'t50CI',t50CI, ...
        'allSlope',allSlope,'selectedSlope',chosenSlope, ...
        'selectedMask',selected,'bootstrapSlope',bootSlope, ...
        'slopeCI',slopeCI);
    summaryRows{a} = table(repmat(R.area,6,1),(1:6).', ...
        R.nQuartetsPerGroup(:),x,fit.summary.A, ...
        fit.summary.t50,t50CI(:,1),t50CI(:,2), ...
        fit.summary.rmse, ...
        'VariableNames',{'area','group','nQuartets', ...
        'growthMedian','fitAmplitude','t50Ms', ...
        't50CILowMs','t50CIHighMs','fitRMSE'});
    slopeRows{a} = table(R.area,allSlope.slope, ...
        chosenSlope.slope,slopeCI(1),slopeCI(2), ...
        chosenSlope.pValue,nnz(isfinite(bootSlope)), ...
        'VariableNames',{'area','allSixSlopeMsPerCone', ...
        'selectedSlopeMsPerCone','slopeCILow', ...
        'slopeCIHigh','regressionPValue','nValidBootstrap'});
    fprintf('%s: t50 %s; selected slope %.2f [%.2f %.2f] ms/cone\n', ...
        R.area,mat2str(fit.summary.t50.',3), ...
        chosenSlope.slope,slopeCI(1),slopeCI(2));
end
summary = vertcat(summaryRows{:});
slopeSummary = vertcat(slopeRows{:});
if ~isfolder(outputDir); mkdir(outputDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = sprintf('%s_attention_decoder_global_bins_insample_min%d', ...
    dataset,opt.MinSitesPerSextile);
if aggregationMode=="site_weighted"
    stem = [stem '_siteweighted'];
end
if quartetSubset=="intact"
    stem = [stem '_intact'];
end
if evaluationSubset=="intact"
    stem = [stem '_weights_all_evaluated_intact'];
end
stem = [stem '_timing_fits'];
if opt.DisplayBoxcarPoints>1
    stem = sprintf('%s_boxcar%d',stem,opt.DisplayBoxcarPoints);
end
stem = [stem '_visible_v1all'];
if bootstrapUnit=="site"
    stem = [stem '_sitebootstrap'];
end
if opt.BootstrapIterations==0
    stem = [stem '_noboot'];
end
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 2050 1500]);
layout = tiledlayout(h,3,2,'Padding','compact', ...
    'TileSpacing','compact');
colors = lines(6);
for a = 1:3
    Z = results{a};
    ax = nexttile(layout,2*a-1);
    hold(ax,'on');
    for g = 1:6
        pale = 0.25*[1 1 1]+0.75*colors(g,:);
        observed = movmean(Z.normalizedData(g,:), ...
            opt.DisplayBoxcarPoints,2,'omitnan');
        plot(ax,t,observed, ...
            'Color',pale,'LineWidth',1.3,'HandleVisibility','off');
        plot(ax,t,Z.normalizedFit(g,:), ...
            'Color',colors(g,:),'LineWidth',2);
    end
    xline(ax,0,':','HandleVisibility','off');
    xlim(ax,[0 500]); ylim(ax,[-0.08 1.18]);
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,'Fit normalized to max = 1');
    title(ax,sprintf('%s | fitted curves; observations %d-point boxcar', ...
        Z.area,opt.DisplayBoxcarPoints), ...
        'FontWeight','bold');
    if a==1
        legend(ax,compose('Distance group %d',1:6), ...
            'Location','southeast');
    end
    ax = nexttile(layout,2*a);
    hold(ax,'on');
    x = Z.growthMedian;
    y = Z.fit.summary.t50;
    for g = 1:6
        face = colors(g,:);
        if ~Z.selectedMask(g); face = 'w'; end
        if opt.BootstrapIterations>0
            errorbar(ax,x(g),y(g), ...
                max(y(g)-Z.t50CI(g,1),0), ...
                max(Z.t50CI(g,2)-y(g),0), ...
                'o','Color',colors(g,:),'MarkerFaceColor',face, ...
                'MarkerSize',7,'CapSize',0);
        else
            plot(ax,x(g),y(g),'o','Color',colors(g,:), ...
                'MarkerFaceColor',face,'MarkerSize',7);
        end
    end
    xx = linspace(min(x(Z.selectedMask)), ...
        max(x(Z.selectedMask)),100);
    yy = Z.selectedSlope.intercept+Z.selectedSlope.slope*xx;
    plot(ax,xx,yy,'k--','LineWidth',1.5);
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,'Fitted t50 (ms)');
    if opt.BootstrapIterations>0
        title(ax,sprintf('%s | selected slope %.1f [%.1f, %.1f] ms/cone', ...
            Z.area,Z.selectedSlope.slope,Z.slopeCI(1),Z.slopeCI(2)), ...
            'FontWeight','bold');
    else
        title(ax,sprintf('%s | slope %.1f ms/cone (exploratory)', ...
            Z.area,Z.selectedSlope.slope),'FontWeight','bold');
    end
end
xlabel(layout,'Time (left) or growth-cone distance (right)');
title(layout,sprintf(['%s decoder timing | pooled absolute-distance bins | ' ...
    '%s quartets | full-data weights | min %d contributing sites | IT omits group 1 | %s bootstrap'], ...
    datasetLabel,evaluationLabel(quartetSubset,evaluationSubset), ...
    opt.MinSitesPerSextile,bootstrapUnit), ...
    'FontWeight','bold');
OUT = struct();
OUT.result = results;
OUT.summary = summary;
OUT.slopeSummary = slopeSummary;
OUT.options = opt;
OUT.sourceDecoderFile = decoderFile;
OUT.description = ['Shared-tau sigmoid t50 fits to baseline-corrected ' ...
    'full-data decoder-score differences, using the original ' ...
    'unscaled scores. Plotted fits and observed curves are each ' ...
    'divided by that group fit maximum from 0 to 500 ms. ' ...
    'Bootstrap keeps trained weights fixed; site bootstrap resamples ' ...
    'sites with all their quartets together, without resampling quartets. IT ' ...
    'excludes distance group 1 from the selected timing slope; ' ...
    'all-six slopes are also saved. These are descriptive ' ...
    'in-sample estimates, not independent decoder validation. ' ...
    'DisplayBoxcarPoints smooths observed traces only, after ' ...
    'fitting; it does not affect t50 or slope estimates.'];
if evaluationSubset=="intact"
    OUT.description = [OUT.description ...
        ' The full four-animal decoder and distance-bin edges are ' ...
        'unchanged; only intact quartets enter the evaluated curves.'];
end
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.resultFile = fullfile(outputDir,[stem '.mat']);
OUT.summaryFile = fullfile(outputDir,[stem '_groups.csv']);
OUT.slopeFile = fullfile(outputDir,[stem '_slopes.csv']);
print(h,OUT.pngFile,'-dpng','-r180');
writetable(summary,OUT.summaryFile);
writetable(slopeSummary,OUT.slopeFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
disp(slopeSummary);
end

function label = evaluationLabel(trainingSubset,evaluationSubset)
if evaluationSubset=="intact"
    label = 'weights all, evaluated intact';
else
    label = char(trainingSubset);
end
end

function n = expectedQuartets(dataset,quartetSubset)
if dataset=="comp_back100"
    n = 80;
elseif quartetSubset=="intact"
    n = 78;
else
    n = 145;
end
end

function meanTrace = resampledMean(R,draw,aggregationMode)
if aggregationMode=="quartet"
    meanTrace = reshape(mean( ...
        R.quartetDifference(draw,:,:),1,'omitnan'),6,70);
    meanTrace = double(meanTrace);
    return;
end
assert(size(R.nWeightedSites,3)==1, ...
    'Site-weighted bootstrap expects one full-data decoder fit.');
meanTrace = nan(6,70);
for g = 1:6
    values = reshape(double(R.quartetDifference(draw,g,:)), ...
        numel(draw),70);
    counts = double(R.nWeightedSites(draw,g,1));
    valid = isfinite(values);
    values(~valid) = 0;
    denominator = sum(counts.*valid,1);
    assert(all(denominator>0), ...
        'A bootstrap draw has no contributing sites in group %d.',g);
    meanTrace(g,:) = sum(counts.*values,1)./denominator;
end
end

function meanTrace = siteResampledMean(R,C,multiplicity)
nQuartets = size(R.quartetDifference,1);
nTimes = size(C.trace,2);
observationGroup = R.groupByQuartet(sub2ind( ...
    size(R.groupByQuartet),C.siteRow,C.quartetRow));
assert(all(observationGroup>=1 & observationGroup<=6) && ...
    numel(multiplicity)==numel(R.sites), ...
    'Site contributions do not match the six distance groups.');
meanTrace = nan(6,nTimes);
for g = 1:6
    rows = find(observationGroup==g);
    scores = zeros(nQuartets,nTimes);
    if ~isempty(rows)
        siteCounts = double(multiplicity(C.siteRow(rows)));
        incidence = sparse(double(C.quartetRow(rows)), ...
            (1:numel(rows)).',siteCounts,nQuartets,numel(rows));
        scores = incidence*double(C.trace(rows,:));
    end
    represented = double(R.groupByQuartet==g).'*multiplicity>0;
    represented = represented & any(isfinite(R.quartetDifference(:,g,:)),3);
    assert(any(represented), ...
        'No sampled sites contribute to distance group %d.',g);
    meanTrace(g,:) = mean(scores(represented,:),1);
end
end

function x = includedGrowthMedians(R,eligible,predictor)
growth = predictor.growthCone(R.sites,eligible);
x = nan(6,1);
for g = 1:6
    used = any(isfinite(R.quartetDifference(:,g,:)),3).';
    selected = R.groupByQuartet==g & ...
        repmat(used,numel(R.sites),1);
    values = growth(selected);
    assert(~isempty(values) && all(isfinite(values)), ...
        'No included distances in group %d.',g);
    x(g) = median(values);
end
assert(all(diff(x)>0),'Distance groups are not ordered.');
end

function fit = fitCurves(Y,t,x,opt)
G = struct();
G.groupMeanSigned = double(Y);
G.timeWindows = [t(:) t(:)];
G.groupSummary = table((1:6).',x(:),x(:), ...
    'VariableNames',{'groupIdx','alongMin','alongMax'});
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',opt.FitStartMs,'fitEndMs',opt.FitEndMs, ...
    'smoothW',1,'plotMode','none', ...
    'useT50SEWeightedRegression',false,'verbose',false);
end

function result = slopeFit(x,y,mask)
x = double(x(mask));
y = double(y(mask));
result = struct('slope',NaN,'intercept',NaN,'pValue',NaN);
if numel(x)<2; return; end
X = [ones(numel(x),1) x(:)];
beta = X\y(:);
result.intercept = beta(1);
result.slope = beta(2);
df = numel(x)-2;
if df>0
    residual = y(:)-X*beta;
    covariance = sum(residual.^2)/df*inv(X.'*X); %#ok<MINV>
    se = sqrt(max(covariance(2,2),0));
    if se>0
        statistic = result.slope/se;
        result.pValue = betainc(df/(df+statistic.^2),df/2,0.5);
    elseif result.slope==0
        result.pValue = 1;
    end
end
end
