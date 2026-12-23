function OUT = Fit_Figaro_CompHalf_Decoder_Hextile_Timing(varargin)
% Fit Figaro decoder timing by growth-cost hextile, with site bootstrap.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'BootstrapIterations',300);
addParameter(p,'RandomSeed',260927);
addParameter(p,'FitStartMs',80);
addParameter(p,'FitEndMs',450);
addParameter(p,'BaselineWindowMs',[-150 -1]);
addParameter(p,'DisplayBoxcarPoints',5);
addParameter(p,'QuartetSubset','all');
addParameter(p,'DecoderTrainingSubset','all');
addParameter(p,'AreaMode','three');
addParameter(p,'WeightMode','elastic_net');
addParameter(p,'DprimeFile','');
parse(p,varargin{:});
opt = p.Results;
quartetSubset = lower(string(opt.QuartetSubset));
trainingSubset = lower(string(opt.DecoderTrainingSubset));
areaMode = lower(string(opt.AreaMode));
weightMode = lower(string(opt.WeightMode));
if weightMode=="dprime" && ismember('OutputRoot',p.UsingDefaults)
    opt.OutputRoot = fullfile(cfg.resultsRoot,'FigaroDecoderCrossover');
end
assert(opt.BootstrapIterations>=0 && ...
    opt.BootstrapIterations==floor(opt.BootstrapIterations) && ...
    opt.DisplayBoxcarPoints>=1 && ...
    opt.DisplayBoxcarPoints==floor(opt.DisplayBoxcarPoints) && ...
    ismember(quartetSubset,["all" "intact"]) && ...
    ismember(trainingSubset,["all" "intact"]) && ...
    ismember(areaMode,["three" "v4_quartet_rf_only"]) && ...
    ismember(weightMode,["elastic_net" "dprime"]) && ...
    (weightMode~="dprime" || areaMode=="three") && ...
    (trainingSubset~="intact" || quartetSubset=="intact"));
inputDir = fullfile(char(opt.InputRoot),'metadata');
stem = ['figaro_comp_half_attention_decoder_growth_distance_' ...
    'within_quartet_insample_min1'];
trainingSuffix = '';
if trainingSubset=="intact"; trainingSuffix = '_trained_intact'; end
A = load(fullfile(inputDir,[stem trainingSuffix '.mat']),'OUT');
source = A.OUT;
if areaMode=="three"
    A = load(fullfile(inputDir,[stem '_IT_RF_only' trainingSuffix '.mat']),'OUT');
    variantSource = A.OUT;
    assert(numel(source.area)==3 && numel(variantSource.area)==1 && ...
        variantSource.area{1}.area=="IT" && ...
        variantSource.itRFOnly, ...
        'Figaro IT RF-only decoder is invalid.');
    areas = [source.area(1:2);variantSource.area(1)];
else
    A = load(fullfile(inputDir, ...
        [stem '_V4_quartet_RF_only_temp' trainingSuffix '.mat']),'OUT');
    variantSource = A.OUT;
    assert(numel(variantSource.area)==1 && ...
        variantSource.area{1}.area=="V4" && ...
        variantSource.v4QuartetRFOnly, ...
        'Figaro temporary V4 decoder is invalid.');
    areas = variantSource.area;
end
assert(isequal(source.eligibleQuartets, ...
    variantSource.eligibleQuartets) && ...
    isequal(source.timeMs,variantSource.timeMs) && ...
    strcmp(source.sourceTrialFile,variantSource.sourceTrialFile) && ...
    strcmp(source.sourcePredictorFile, ...
    variantSource.sourcePredictorFile), ...
    'Figaro decoder sources do not match.');
A = load(source.sourcePredictorFile,'OUT'); predictor = A.OUT;
if weightMode=="dprime"
    if strlength(string(opt.DprimeFile))>0
        dprimeFile = char(opt.DprimeFile);
    elseif trainingSubset=="intact"
        dprimeFile = fullfile(char(opt.OutputRoot), ...
            'figaro_comp_half_intact_attention_dprime_snr0p5.mat');
    else
        dprimeFile = fullfile(cfg.resultsRoot,'FigaroDecoderCrossover', ...
            'figaro_comp_half_four_animal_attention_dprime_snr0p5.mat');
    end
    A = load(dprimeFile,'OUT');
    dprimeDecoder = A.OUT;
end
A = load(source.sourceSelectionFile,'OUT');
selectionResult = A.OUT;
selection = selectionResult.siteTable;
assert(isequal(selection.area,figaro_comp_half_area_map()), ...
    'Rebuild Figaro CompHalf decoders with the native channel map.');
for a = 1:numel(areas)
    B = areas{a};
    assert(all(selection.area(B.sites)==B.area), ...
        'The %s decoder contains sites from another area.',B.area);
end
m = matfile(source.sourceTrialFile);
readRaw = make_figaro_comp_half_raw_reader(m);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
t = double(source.timeMs(:).');
eligibleAll = double(source.eligibleQuartets(:));
if quartetSubset=="intact"
    keepQuartet = selectionResult.quartetType(eligibleAll)==1;
    if trainingSubset=="intact"
        assert(numel(eligibleAll)==30 && all(keepQuartet), ...
            'The retrained decoder is not restricted to intact quartets.');
    else
        assert(nnz(keepQuartet)==30 && ...
            nnz(selectionResult.quartetType(eligibleAll)==2)==27, ...
            'The expected Figaro intact/chimera split has changed.');
    end
else
    keepQuartet = true(size(eligibleAll));
end
eligible = eligibleAll(keepQuartet);
assert(numel(eligibleAll)==expectedQuartets(trainingSubset) && ...
    numel(t)==70 && ...
    isequal(timeMs,-200:499) && ...
    isequal(size(predictor.growthCone),[1024 57]));
quartetAll = ceil(trialInfo(:,1)/4);
trials = find(ismember(quartetAll,eligible));
quartet = quartetAll(trials);
positive = trialInfo(trials,4)==2;
nTrials = numel(trials);
posRows = cell(numel(eligible),1);
negRows = cell(numel(eligible),1);
for k = 1:numel(eligible)
    posRows{k} = find(quartet==eligible(k) & positive);
    negRows{k} = find(quartet==eligible(k) & ~positive);
    assert(~isempty(posRows{k}) && ~isempty(negRows{k}));
end
baselineMask = t>=opt.BaselineWindowMs(1) & ...
    t<=opt.BaselineWindowMs(2);
assert(nnz(baselineMask)>=5 && opt.FitStartMs<opt.FitEndMs);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
result = cell(numel(areas),1);
groupRows = cell(numel(areas),1);
slopeRows = cell(numel(areas),1);
for a = 1:numel(areas)
    R = areas{a};
    if weightMode=="dprime"
        B = dprimeDecoder.(char(R.area));
        assert(isequal(double(R.sites(:)),double(B.sites(:))) && ...
            all(double(R.signByQuartet(R.groupByQuartet>0))== ...
            double(B.signByQuartet(R.groupByQuartet>0))), ...
            '%s d-prime sites or RF signs differ from the timing source.', ...
            R.area);
        R.signByQuartet = B.signByQuartet;
        R.weights = double(B.dprime(:));
        R.weights(~B.validSite(:)) = 0;
        R.nNonzero = nnz(abs(R.weights)>1e-8);
        assert(all(isfinite(R.weights)) && ...
            all(isfinite(B.responseScale) & B.responseScale>0));
    end
    R.signByQuartet = R.signByQuartet(:,keepQuartet);
    R.groupByQuartet = R.groupByQuartet(:,keepQuartet);
    if weightMode=="dprime"
        R.quartetDifference = nan(numel(eligible),6,70);
        R.nQuartetsPerGroup = zeros(6,1);
        for g = 1:6
            R.nQuartetsPerGroup(g) = sum(any( ...
                R.groupByQuartet==g,1));
        end
    else
        R.quartetDifference = R.quartetDifference(keepQuartet,:,:);
        R.curve = reshape(mean(R.quartetDifference,1,'omitnan'),6,70);
        R.nQuartetsPerGroup = reshape(sum(any( ...
            isfinite(R.quartetDifference),3),1),6,1);
    end
    nSites = numel(R.sites);
    nQuartets = numel(eligible);
    assert(isequal(size(R.quartetDifference),[nQuartets 6 70]) && ...
        isequal(size(R.groupByQuartet),[nSites nQuartets]));
    if weightMode=="dprime"
        denominator = sum(abs(R.weights).* ...
            double(R.signByQuartet~=0),1);
        assert(all(denominator>0), ...
            '%s has an eligible quartet without a d-prime weight.',R.area);
    else
        denominator = ones(1,nQuartets);
    end
    if R.area=="IT"
        assert(all(selection.hasInBoundsRF(R.sites)));
    end
    trace = zeros(nSites,nQuartets,70,'single');
    for i = 1:nSites
        if abs(R.weights(i))<=1e-8; continue; end
        site = R.sites(i);
        raw = readRaw(site);
        if weightMode=="dprime"
            response = (raw(trials,:)-B.baseline(i))/ ...
                B.responseScale(i);
        else
            response = (raw(trials,:)-selection.muSpont(site))/ ...
                selection.sdSpont(site);
        end
        binned = squeeze(mean(reshape( ...
            response,nTrials,10,70),2,'omitnan'));
        for k = 1:nQuartets
            g = R.groupByQuartet(i,k);
            if g==0; continue; end
            contrast = mean(binned(posRows{k},:),1)- ...
                mean(binned(negRows{k},:),1);
            trace(i,k,:) = single(contrast*R.weights(i)* ...
                R.signByQuartet(i,k)/denominator(k));
        end
    end
    groupMatrix = cell(6,1);
    groupPresent = R.groupByQuartet>0;
    observed = nan(6,70);
    reconstructed = zeros(nQuartets,70);
    for g = 1:6
        inGroup = R.groupByQuartet==g;
        groupMatrix{g} = reshape(double(trace).* ...
            reshape(double(inGroup),nSites,nQuartets,1), ...
            nSites,nQuartets*70);
        scores = reshape(sum(groupMatrix{g},1),nQuartets,70);
        if weightMode=="dprime"
            reconstructed = reconstructed+scores;
        else
            saved = reshape(double(R.quartetDifference(:,g,:)), ...
                nQuartets,70);
            assert(max(abs(scores(:)-saved(:)))<1e-4, ...
                '%s group %d site traces do not reconstruct scores.', ...
                R.area,g);
        end
        observed(g,:) = mean(scores(any(inGroup,1),:),1);
    end
    if weightMode=="dprime"
        lateMask = t>=300 & t<500;
        savedScores = double(B.trialScore(trials));
        scoreContrast = nan(nQuartets,1);
        traceContrast = mean(reconstructed(:,lateMask),2);
        for k = 1:nQuartets
            scoreContrast(k) = mean(savedScores(posRows{k}))- ...
                mean(savedScores(negRows{k}));
        end
        decoderCheck = max(abs(scoreContrast-traceContrast));
        assert(decoderCheck<1e-4, ...
            '%s grouped traces do not reconstruct the saved d-prime score.', ...
            R.area);
        fprintf('%s d-prime late decoder contrast check: %.3g\n', ...
            R.area,decoderCheck);
    else
        savedCurve = double(R.curve);
        assert(max(abs(observed(:)-savedCurve(:)))<1e-4, ...
            '%s site traces do not reconstruct saved curves.',R.area);
        decoderCheck = NaN;
    end
    x = nan(6,1);
    growth = predictor.growthCone(R.sites,eligible);
    for g = 1:6
        values = growth(R.groupByQuartet==g);
        assert(~isempty(values) && all(isfinite(values)));
        x(g) = median(values);
    end
    assert(all(diff(x)>0),'Growth-cost groups are not ordered.');
    Y = observed-mean(observed(:,baselineMask),2);
    fit = fitCurves(Y,t,x,opt);
    assert(fit.exitflag>0 && all(isfinite(fit.summary.t50)) && ...
        all(fit.summary.A>0),'%s timing fit failed.',R.area);
    scale = max(fit.yFit(:,t>=0 & t<=500),[],2);
    assert(all(isfinite(scale) & scale>0));
    bootT50 = nan(opt.BootstrapIterations,6);
    for b = 1:opt.BootstrapIterations
        draw = randi(nSites,nSites,1);
        multiplicity = accumarray(draw,1,[nSites 1]);
        bootMean = nan(6,70);
        for g = 1:6
            counts = double(multiplicity.')* ...
                double(R.groupByQuartet==g);
            if ~any(counts>0); continue; end
            scores = reshape(double(multiplicity.')* ...
                groupMatrix{g},nQuartets,70);
            bootMean(g,:) = mean(scores(counts>0,:),1);
        end
        if any(~isfinite(bootMean(:))); continue; end
        bootMean = bootMean-mean(bootMean(:,baselineMask),2);
        try
            bootFit = fitCurves(bootMean,t,x,opt);
            if bootFit.exitflag>0
                bootT50(b,:) = bootFit.summary.t50.';
            end
        catch
            % A failed resampled fit contributes no timing estimate.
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
    if R.area=="IT"; selected(1) = false; end
    allSlope = slopeFit(x,fit.summary.t50,true(6,1));
    selectedSlope = slopeFit(x,fit.summary.t50,selected);
    bootSlope = nan(opt.BootstrapIterations,1);
    for b = 1:opt.BootstrapIterations
        valid = selected & isfinite(bootT50(b,:).');
        if nnz(valid)>=2
            z = slopeFit(x,bootT50(b,:).',valid);
            bootSlope(b) = z.slope;
        end
    end
    slopeCI = [NaN NaN];
    valid = bootSlope(isfinite(bootSlope));
    if ~isempty(valid)
        slopeCI = prctile(valid,[2.5 97.5]);
    end
    result{a} = struct('area',R.area,'growthMedian',x, ...
        'fit',fit,'baselineCorrected',Y, ...
        'normalizationScale',scale, ...
        'normalizedFit',fit.yFit./scale, ...
        'normalizedData',Y./scale, ...
        'bootstrapT50',bootT50,'t50CI',t50CI, ...
        'allSlope',allSlope,'selectedSlope',selectedSlope, ...
        'selectedMask',selected,'bootstrapSlope',bootSlope, ...
        'slopeCI',slopeCI,'nSites',nSites, ...
        'nNonzeroWeights',R.nNonzero, ...
        'decoderReconstructionError',decoderCheck, ...
        'nSiteQuartets',nnz(groupPresent));
    groupRows{a} = table(repmat(R.area,6,1),(1:6).', ...
        R.nQuartetsPerGroup(:),x,fit.summary.A, ...
        fit.summary.t50,t50CI(:,1),t50CI(:,2), ...
        fit.summary.rmse, ...
        'VariableNames',{'area','group','nQuartets', ...
        'growthMedian','fitAmplitude','t50Ms', ...
        't50CILowMs','t50CIHighMs','fitRMSE'});
    slopeRows{a} = table(R.area,allSlope.slope, ...
        selectedSlope.slope,slopeCI(1),slopeCI(2), ...
        selectedSlope.pValue,nnz(isfinite(bootSlope)), ...
        'VariableNames',{'area','allSixSlopeMsPerCone', ...
        'selectedSlopeMsPerCone','slopeCILow', ...
        'slopeCIHigh','regressionPValue','nValidBootstrap'});
    fprintf('%s: t50 %s; slope %.2f [%.2f %.2f] ms/cone\n', ...
        R.area,mat2str(fit.summary.t50.',3), ...
        selectedSlope.slope,slopeCI(1),slopeCI(2));
end
summary = vertcat(groupRows{:});
slopeSummary = vertcat(slopeRows{:});
outputDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(outputDir); mkdir(outputDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
outputStem = ['figaro_comp_half_attention_decoder_hextile_timing_' ...
    'IT_RF_only_sitebootstrap'];
if areaMode=="v4_quartet_rf_only"
    outputStem = ['figaro_comp_half_attention_decoder_hextile_timing_' ...
        'V4_quartet_RF_only_temp_sitebootstrap'];
end
if weightMode=="dprime"
    outputStem = ['figaro_comp_half_attention_dprime_hextile_timing_' ...
        'IT_RF_only_sitebootstrap'];
end
if quartetSubset=="intact"
    outputStem = [outputStem '_intact'];
end
if trainingSubset=="intact"
    outputStem = [outputStem '_trained_intact'];
end
if opt.BootstrapIterations==0
    outputStem = [outputStem '_noboot'];
end
colors = [0.06 0.29 0.81;0.00 0.62 0.79; ...
    0.04 0.58 0.31;0.57 0.53 0.08; ...
    0.91 0.38 0.06;0.77 0.08 0.11];
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 2050 500*numel(areas)]);
layout = tiledlayout(h,numel(areas),2,'Padding','compact', ...
    'TileSpacing','compact');
for a = 1:numel(areas)
    Z = result{a};
    ax = nexttile(layout,2*a-1);
    hold(ax,'on');
    for g = 1:6
        pale = 0.25*[1 1 1]+0.75*colors(g,:);
        observed = movmean(Z.normalizedData(g,:), ...
            opt.DisplayBoxcarPoints,2,'omitnan');
        plot(ax,t,observed,'Color',pale, ...
            'LineWidth',1.3,'HandleVisibility','off');
        plot(ax,t,Z.normalizedFit(g,:), ...
            'Color',colors(g,:),'LineWidth',2);
    end
    xline(ax,0,':','HandleVisibility','off');
    xlim(ax,[0 500]); ylim(ax,[-0.08 1.18]);
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,'Fit normalized to max = 1');
    title(ax,sprintf('%s | fitted curves; %d-point display boxcar', ...
        Z.area,opt.DisplayBoxcarPoints),'FontWeight','bold');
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
        if opt.BootstrapIterations>0 && all(isfinite(Z.t50CI(g,:)))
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
    plot(ax,xx,Z.selectedSlope.intercept+ ...
        Z.selectedSlope.slope*xx,'k--','LineWidth',1.5);
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,'Fitted t50 (ms)');
    title(ax,sprintf('%s | slope %.1f [%.1f, %.1f] ms/cone', ...
        Z.area,Z.selectedSlope.slope, ...
        Z.slopeCI(1),Z.slopeCI(2)),'FontWeight','bold');
end
xlabel(layout,'Time (left) or growth-cone distance (right)');
if areaMode=="three"
    decoderLabel = ['V1/V4 full decoder; IT RF-only refit | ' ...
        'full-data weights | site bootstrap | IT slope omits group 1'];
else
    decoderLabel = ['V4 quartet-RF decoder | ' ...
        'full-data weights | site bootstrap'];
end
if trainingSubset=="intact"
    decoderLabel = ['V1/V4 and RF-only IT retrained on intact quartets | ' ...
        'site bootstrap | IT slope omits group 1'];
end
if weightMode=="dprime"
    decoderLabel = ['Fixed attention d-prime weights | RF-only IT | ' ...
        'site bootstrap | IT slope omits group 1'];
    if trainingSubset=="intact"
        decoderLabel = ['D-prime weights fitted on intact quartets | ' ...
            'RF-only IT | site bootstrap | IT slope omits group 1'];
    end
end
title(layout,{sprintf(['Figaro CompHalf decoder timing | %s quartets | ' ...
    'within-quartet growth-cost hextiles'],quartetSubset), ...
    decoderLabel, ...
    'Inferred Nilson outlines; Figaro bitmaps not yet verified'}, ...
    'FontWeight','bold');
OUT = struct('result',{result},'summary',summary, ...
    'slopeSummary',slopeSummary,'options',opt, ...
    'eligibleQuartets',eligible,'quartetSubset',quartetSubset, ...
    'decoderTrainingSubset',trainingSubset, ...
    'sourceFullDecoderFile',source.resultFile, ...
    'sourceVariantDecoderFile',variantSource.resultFile, ...
    'bitmapValidated',false, ...
    'description',['Fixed decoder-weighted site contributions are ' ...
    'assigned to six quartet-specific growth-cost groups and averaged ' ...
    'across selected quartets without site-count division. Shared-tau ' ...
    'sigmoids are fit to baseline-corrected group curves (80-450 ms); ' ...
    't50 is regressed on median growth cost. Fits, not data, set the ' ...
    'normalization maximum for display. The site bootstrap resamples ' ...
    'sites with all their quartets, keeping decoder weights fixed. ' ...
    'IT, when included, omits its nearest group from the selected ' ...
    'slope. In-sample and provisional inferred geometry.']);
if weightMode=="dprime"
    OUT.sourceDprimeDecoderFile = dprimeFile;
    OUT.description = ['Capsule-style fixed attention d-prime weights ' ...
        'applied to the original Figaro CompHalf quartet-specific ' ...
        'growth-cost hextiles. The RF-site group assignments, ' ...
        'baseline window, 80-450 ms shared-tau sigmoid fit, t50 ' ...
        'regression, IT group-1 omission, and site bootstrap match ' ...
        'the elastic-net timing analysis. Each quartet uses its ' ...
        'full RF decoder denominator; no hextile normalization. ' ...
        'The late grouped contrast reconstructs the saved d-prime ' ...
        'trial scores. In-sample weights and provisional inferred ' ...
        'Figaro geometry.'];
    if trainingSubset=="intact"
        OUT.description = [OUT.description ...
            ' D-prime trial moments and response scales were estimated ' ...
            'from only the 30 intact quartets, with the same site selection.'];
    end
end
if trainingSubset=="intact"
    OUT.description = [OUT.description ...
        ' In this separate exploratory variant, decoder weights were ' ...
        'refit on only the intact quartets before timing analysis; ' ...
        'site selection was not refit.'];
else
    OUT.description = [OUT.description ...
        ' The decoder is not refit for the evaluation quartet subset.'];
end
if areaMode=="three"
    OUT.sourceITDecoderFile = variantSource.resultFile;
else
    OUT.sourceV4DecoderFile = variantSource.resultFile;
end

OUT.pngFile = fullfile(figureDir,[outputStem '.png']);
OUT.resultFile = fullfile(outputDir,[outputStem '.mat']);
OUT.summaryFile = fullfile(outputDir,[outputStem '_groups.csv']);
OUT.slopeFile = fullfile(outputDir,[outputStem '_slopes.csv']);
if weightMode=="dprime"
    assert(~isfile(OUT.pngFile) && ~isfile(OUT.resultFile) && ...
        ~isfile(OUT.summaryFile) && ~isfile(OUT.slopeFile), ...
        'D-prime timing outputs already exist; refusing overwrite.');
end
print(h,OUT.pngFile,'-dpng','-r180');
writetable(summary,OUT.summaryFile);
writetable(slopeSummary,OUT.slopeFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
disp(slopeSummary);
end

function n = expectedQuartets(subset)
if subset=="intact"; n = 30; else; n = 57; end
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
    se = sqrt(sum(residual.^2)/df / ...
        sum((x(:)-mean(x)).^2));
    if se>0
        statistic = result.slope/se;
        result.pValue = betainc(df/(df+statistic.^2),df/2,0.5);
    elseif result.slope==0
        result.pValue = 1;
    end
end
end
