function OUT = Decode_Figaro_CompHalf_Attention_By_Growth_Distance(varargin)
% Fit full-object attention decoders and probe fixed weights by RF cost.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'InputRoot','');
addParameter(p,'QuartetSubset','all');
addParameter(p,'SNRThreshold',0.5);
addParameter(p,'BinWidthMs',10);
addParameter(p,'Alpha',0.25);
addParameter(p,'NumLambda',12);
addParameter(p,'FixedLambdaFraction',0.05);
addParameter(p,'MinSitesPerSextile',1);
addParameter(p,'DisplayBoxcarPoints',5);
addParameter(p,'ITRFOnly',false, ...
    @(x) islogical(x) && isscalar(x));
addParameter(p,'V4QuartetRFOnly',false, ...
    @(x) islogical(x) && isscalar(x));
parse(p,varargin{:});
opt = p.Results;
quartetSubset = lower(string(opt.QuartetSubset));
assert(ismember(quartetSubset,["all" "intact"]));
inputRoot = char(opt.InputRoot);
if isempty(inputRoot); inputRoot = char(opt.OutputRoot); end
assert(opt.BinWidthMs==10 && opt.NumLambda>=10 && ...
    opt.Alpha>0 && opt.Alpha<=1 && ...
    opt.FixedLambdaFraction>0 && opt.FixedLambdaFraction<1 && ...
    opt.MinSitesPerSextile>=1 && ...
    opt.MinSitesPerSextile==floor(opt.MinSitesPerSextile) && ...
    opt.DisplayBoxcarPoints>=1 && ...
    opt.DisplayBoxcarPoints==floor(opt.DisplayBoxcarPoints) && ...
    ~(opt.ITRFOnly && opt.V4QuartetRFOnly));
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
inputDir = fullfile(inputRoot,'metadata');
selectionFile = fullfile(inputDir, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
attentionFile = fullfile(inputDir, ...
    'figaro_comp_half_attention_index_histograms_V1_V4_IT_300_500ms.mat');
predictorFile = fullfile(inputDir, ...
    'figaro_comp_half_growth_cone_predictors_provisional.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
inputFiles = {selectionFile,attentionFile,predictorFile,trialFile};
assert(all(cellfun(@isfile,inputFiles)) && ...
    exist('lassoglm','file')==2, ...
    'Required Figaro decoder input or lassoglm is missing.');
A = load(selectionFile,'OUT'); selectionResult = A.OUT;
selection = selectionResult.siteTable;
assert(isequal(selection.area,figaro_comp_half_area_map()), ...
    'Rebuild Figaro CompHalf visual responsiveness with the native channel map.');
excludeSites = analysis_excluded_sites('F');
A = load(attentionFile,'OUT'); attention = A.OUT;
A = load(predictorFile,'OUT'); predictor = A.OUT;
v4QuartetMax = nan(height(selection),1);
responseFile = '';
if opt.V4QuartetRFOnly
    responseFile = fullfile(inputDir, ...
        'figaro_comp_half_responses_3window_raw.mat');
    assert(isfile(responseFile),'Figaro response cache is missing.');
    C = load(responseFile,'CACHE');
    ids = selection.site(selection.area=="V4");
    scores = nan(numel(ids),57,2);
    for q = 1:57
        stimuli = 4*(q-1)+(1:4);
        for w = 1:2
            values = double(C.CACHE.meanAct(ids,stimuli,w+1));
            weight = double(C.CACHE.nObservations( ...
                ids,stimuli,w+1));
            good = weight>0 & isfinite(values);
            weight(~good) = 0;
            values(~good) = 0;
            mu = sum(weight.*values,2)./sum(weight,2);
            scores(:,q,w) = (mu-selection.muSpont(ids))./ ...
                selection.sdSpont(ids);
        end
    end
    flat = reshape(scores,numel(ids),[]);
    v4QuartetMax(ids) = max(flat,[],2,'omitnan');
    v4QuartetMax(ids(all(~isfinite(flat),2))) = NaN;
end
S = load(predictor.sourceSessionFile,'ALLMAT');
conditions = double(S.ALLMAT);
m = matfile(trialFile);
readRaw = make_figaro_comp_half_raw_reader(m);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nAllTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && nTimes==700 && ...
    isequal(timeMs,-200:499) && ...
    size(trialInfo,1)==nAllTrials && ...
    isequal(double(selection.site),(1:1024).') && ...
    isequal(size(predictor.growthCone),[1024 57]) && ...
    isequal(size(conditions),[228 9]) && ...
    size(trialInfo,2)==11 && ...
    all(trialInfo(:,10)==1) && ...
    all(max(abs(trialInfo(:,1:9)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    selectionResult.threshold==opt.SNRThreshold && ...
    ~predictor.bitmapValidated, ...
    'Trial, selection, or geometry dimensions changed.');
eligible = double(attention.eligibleQuartets(:));
assert(numel(eligible)==57 && ...
    isequal(eligible,(1:57).'), ...
    'Unexpected eligible Figaro quartet set.');
if quartetSubset=="intact"
    eligible = eligible(selectionResult.quartetType(eligible)==1);
    assert(numel(eligible)==30, ...
        'The expected 30 intact Figaro quartets have changed.');
end
quartetAll = ceil(trialInfo(:,1)/4);
useTrial = ismember(quartetAll,eligible);
trials = find(useTrial);
stimulus = trialInfo(trials,1);
quartet = quartetAll(trials);
classLabel = 2*(trialInfo(trials,4)==2)-1;
assert(all(ismember(classLabel,[-1 1])) && ...
    all(ismember(quartet,eligible)));
for s = unique(stimulus(:)).'
    assert(nnz(stimulus==s)>=2, ...
        'An eligible stimulus has fewer than two correct trials.');
end
nBins = nTimes/opt.BinWidthMs;
binTimeMs = timeMs(1:opt.BinWidthMs:end)+ ...
    (opt.BinWidthMs-1)/2;
lateBins = binTimeMs>=300 & binTimeMs<500;
if opt.ITRFOnly
    areas = "IT";
elseif opt.V4QuartetRFOnly
    areas = "V4";
else
    areas = ["V1";"V4";"IT"];
end
areaResult = cell(numel(areas),1);
for a = 1:numel(areas)
    name = areas(a);
    if opt.V4QuartetRFOnly
        passesVisual = selection.maxEight>opt.SNRThreshold | ...
            v4QuartetMax>opt.SNRThreshold;
    elseif name=="IT"
        visualScore = selection.itQuartetMax;
        passesVisual = isfinite(visualScore) & ...
            visualScore>opt.SNRThreshold;
    else
        visualScore = selection.maxEight;
        passesVisual = isfinite(visualScore) & ...
            visualScore>opt.SNRThreshold;
    end
    eligibleSite = selection.area==name & ...
        passesVisual & ...
        isfinite(selection.muSpont) & ...
        isfinite(selection.sdSpont) & ...
        selection.sdSpont>0 & ~ismember(selection.site,excludeSites);
    if opt.ITRFOnly || opt.V4QuartetRFOnly
        eligibleSite = eligibleSite & ...
            selection.hasInBoundsRF & ...
            any(isfinite(predictor.growthCone),2);
    end
    sites = double(selection.site(eligibleSite));
    assert(~isempty(sites),'No eligible %s sites.',name);
    [signByQuartet,groupByQuartet] = siteAssignments( ...
        sites,name,predictor,eligible,conditions);
    nSites = numel(sites);
    nTrials = numel(trials);
    binned = zeros(nTrials,nSites,nBins,'single');
    for i = 1:nSites
        site = sites(i);
        raw = readRaw(site);
        assert(isequal(size(raw),[nAllTrials nTimes]), ...
            'Unexpected trial data at site %d.',site);
        raw = (raw(trials,:)-selection.muSpont(site))/ ...
            selection.sdSpont(site);
        block = reshape(raw,nTrials,opt.BinWidthMs,nBins);
        binned(:,i,:) = single(mean(block,2,'omitnan'));
        if i==1 || mod(i,40)==0 || i==nSites
            fprintf('Figaro %s decoder input: site %d/%d\n', ...
                name,i,nSites);
        end
    end
    assert(all(isfinite(binned(:))), ...
        '%s has nonfinite binned trial responses.',name);
    lateResponse = mean(binned(:,:,lateBins),3);
    X = makeFeatures(lateResponse,quartet,eligible, ...
        signByQuartet);
    variableSite = std(X,0,1)>1e-8;
    assert(nnz(variableSite)>=2, ...
        '%s has too few variable sites.',name);
    weights = zeros(nSites,1);
    [B,stats] = lassoglm(X(:,variableSite), ...
        classLabel==1,'binomial', ...
        'Alpha',opt.Alpha,'NumLambda',opt.NumLambda, ...
        'LambdaRatio',opt.FixedLambdaFraction, ...
        'CV','resubstitution');
    chosen = 1;
    weights(variableSite) = B(:,chosen);
    intercept = stats.Intercept(chosen);
    predicted = X*weights+intercept;
    accuracy = mean((predicted>0)==(classLabel==1));
    nNonzero = nnz(abs(weights)>1e-8);
    difference = nan(numel(eligible),6,nBins,'single');
    fullDifference = nan(numel(eligible),nBins,'single');
    nObjectSites = sum(groupByQuartet>0,1);
    nWeightedSites = zeros(numel(eligible),6);
    nSitesPresent = zeros(numel(eligible),6);
    for k = 1:numel(eligible)
        rows = find(quartet==eligible(k));
        positive = classLabel(rows)==1;
        assert(any(positive) && any(~positive), ...
            'Quartet %d lacks an attention class.',eligible(k));
        response = double(binned(rows,:,:));
        aligned = weights.*signByQuartet(:,k);
        fullScore = squeeze(sum(bsxfun(@times,response, ...
            reshape(aligned,1,nSites,1)),2));
        fullDifference(k,:) = single(mean(fullScore(positive,:),1)- ...
            mean(fullScore(~positive,:),1));
        for g = 1:6
            keep = groupByQuartet(:,k)==g;
            nSitesPresent(k,g) = nnz(keep);
            if nSitesPresent(k,g)<opt.MinSitesPerSextile
                continue;
            end
            localWeight = aligned.*keep;
            nWeightedSites(k,g) = nnz(abs(localWeight)>1e-8);
            score = squeeze(sum(bsxfun(@times,response, ...
                reshape(localWeight,1,nSites,1)),2));
            difference(k,g,:) = single(mean(score(positive,:),1)- ...
                mean(score(~positive,:),1));
        end
    end
    reconstructed = reshape(sum(difference,2,'omitnan'), ...
        numel(eligible),nBins);
    if name~="IT"
        assert(max(abs(reconstructed(:)- ...
            double(fullDifference(:))))<1e-4, ...
            '%s six groups do not reconstruct its full decoder score.',name);
    end
    curve = reshape(mean(difference,1,'omitnan'),6,nBins);
    sem = reshape(std(difference,0,1,'omitnan'),6,nBins) ./ ...
        sqrt(sum(any(isfinite(difference),3),1)).';
    areaResult{a} = struct('area',name,'sites',sites, ...
        'signByQuartet',signByQuartet, ...
        'groupByQuartet',groupByQuartet, ...
        'weights',weights,'intercept',intercept, ...
        'lambda',stats.Lambda(chosen), ...
        'accuracy',accuracy,'nNonzero',nNonzero, ...
        'nTrials',nTrials,'quartetDifference',difference, ...
        'fullQuartetDifference',fullDifference, ...
        'curve',curve,'sem',sem, ...
        'nObjectSites',nObjectSites, ...
        'nSitesPresent',nSitesPresent, ...
        'nWeightedSites',nWeightedSites, ...
        'nQuartetsPerGroup',reshape(sum(any( ...
        isfinite(difference),3),1),6,1));
    fprintf('Figaro %s: in-sample accuracy %.1f%%; %d/%d nonzero weights\n', ...
        name,100*accuracy,nNonzero,nSites);
    clear binned lateResponse difference
end

summaryRows = cell(6*numel(areas),1);
areaSummaryRows = cell(numel(areas),1);
for a = 1:numel(areas)
    R = areaResult{a};
    growth = predictor.growthCone(R.sites,eligible);
    areaSummaryRows{a} = table(R.area,numel(R.sites), ...
        R.nNonzero,R.nTrials,R.accuracy,R.lambda, ...
        'VariableNames',{'area','nSites','nNonzeroWeights', ...
        'nTrials','inSampleAccuracy','lambda'});
    for g = 1:6
        counts = R.nSitesPresent(:,g);
        counts = counts(counts>=opt.MinSitesPerSextile);
        weighted = R.nWeightedSites(:,g);
        weighted = weighted(weighted>0);
        summaryRows{(a-1)*6+g} = table(R.area,g, ...
            R.nQuartetsPerGroup(g), ...
            median(growth(R.groupByQuartet==g)), ...
            median(counts),median(weighted), ...
            mean(R.curve(g,lateBins)),R.accuracy, ...
            'VariableNames',{'area','group','nQuartets', ...
            'medianGrowthCost','medianSitesPresent', ...
            'medianWeightedSitesPresent', ...
            'lateScoreDifference','fullDecoderAccuracy'});
    end
end
summary = vertcat(summaryRows{:});
areaSummary = vertcat(areaSummaryRows{:});
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1950 1320]);
layout = tiledlayout(h,numel(areas),1,'Padding','compact', ...
    'TileSpacing','compact');
colors = [0.06 0.29 0.81;0.00 0.62 0.79; ...
    0.04 0.58 0.31;0.57 0.53 0.08; ...
    0.91 0.38 0.06;0.77 0.08 0.11];
for a = 1:numel(areas)
    ax = nexttile(layout,a);
    hold(ax,'on');
    R = areaResult{a};
    for g = 1:6
        displayCurve = movmean(R.curve(g,:), ...
            opt.DisplayBoxcarPoints,2);
        plot(ax,binTimeMs,displayCurve, ...
            'Color',colors(g,:),'LineWidth',2);
    end
    xline(ax,0,':','HandleVisibility','off');
    yline(ax,0,':','HandleVisibility','off');
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,'Unnormalized T-D decoder score');
    title(ax,sprintf(['%s | %d sites | in-sample accuracy %.1f%% ' ...
        '| nonzero weights %d | quartets per group %s'], ...
        R.area,numel(R.sites),100*R.accuracy,R.nNonzero, ...
        mat2str(R.nQuartetsPerGroup.')), ...
        'FontWeight','bold');
    if a==1
        legend(ax,compose('Distance group %d',1:6), ...
            'Location','best');
    end
end
xlabel(layout,'Time from stimulus onset (ms)');
if opt.ITRFOnly
    figureTitle = ['Figaro CompHalf IT RF-only attention-decoder weights ' ...
        'by growth-cone cost'];
elseif opt.V4QuartetRFOnly
    figureTitle = ['Figaro CompHalf V4 quartet-RF attention-decoder weights ' ...
        'by growth-cone cost'];
else
    figureTitle = ['Figaro CompHalf fixed attention-decoder weights ' ...
        'by growth-cone cost'];
end
if quartetSubset=="intact"
    figureTitle = [figureTitle ' | trained on intact quartets'];
end
title(layout,{figureTitle, ...
    sprintf(['Within-quartet six groups | full-data fit and test | ' ...
    '%d-point display boxcar | no group-size division'], ...
    opt.DisplayBoxcarPoints), ...
    'Inferred Nilson outlines; Figaro bitmaps not yet verified'}, ...
    'FontWeight','bold');
OUT = struct();
OUT.area = areaResult;
OUT.summary = summary;
OUT.areaSummary = areaSummary;
OUT.eligibleQuartets = eligible;
OUT.timeMs = binTimeMs;
OUT.options = opt;
OUT.groupingMode = 'within_quartet';
OUT.quartetSubset = char(quartetSubset);
OUT.evaluationNote = 'full-data fit and in-sample test';
OUT.itRFOnly = opt.ITRFOnly;
OUT.v4QuartetRFOnly = opt.V4QuartetRFOnly;
OUT.v4QuartetMax = v4QuartetMax;
OUT.sourceResponseCacheFile = responseFile;
OUT.bitmapValidated = false;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceAttentionFile = attentionFile;
OUT.sourcePredictorFile = predictorFile;
OUT.sourceTrialFile = trialFile;
OUT.description = ['One elastic-net attention decoder per area is ' ...
    'trained with quartet centering. V1/V4 off-object site ' ...
    'responses are zeroed. Foreground labels are aligned to the RF ' ...
    'object for localized sites. Six quartet-specific growth-cost ' ...
    'groups mask only score calculation; weights are not retrained. ' ...
    'Quartet scores are not divided by group size. In-sample ' ...
    'accuracy does not estimate held-out generalization. ' ...
    'Grouping uses inferred animal outlines.'];
if opt.ITRFOnly
    OUT.description = [OUT.description ...
        ' This separate IT refit includes only SNR-selected sites ' ...
        'with an in-display RF and at least one valid object-distance ' ...
        'assignment.'];
elseif opt.V4QuartetRFOnly
    OUT.description = [OUT.description ...
        ' This temporary V4 refit uses the union of best-eight and ' ...
        'best-quartet SNR above 0.5, restricted to sites with an ' ...
        'in-display RF and a valid object-distance assignment.'];
else
    OUT.description = [OUT.description ...
        ' IT includes all SNR-selected sites.'];
end
if quartetSubset=="intact"
    OUT.description = [OUT.description ...
        ' Decoder training and score evaluation use only the 30 ' ...
        'intact monkey-crocodile quartets; site inclusion is unchanged.'];
end
stem = ['figaro_comp_half_attention_decoder_growth_distance_' ...
    'within_quartet_insample_min1'];
if opt.ITRFOnly
    stem = [stem '_IT_RF_only'];
elseif opt.V4QuartetRFOnly
    stem = [stem '_V4_quartet_RF_only_temp'];
end
if quartetSubset=="intact"
    stem = [stem '_trained_intact'];
end
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
OUT.areaSummaryFile = fullfile(metadataDir,[stem '_area_summary.csv']);
print(h,OUT.pngFile,'-dpng','-r180');
writetable(summary,OUT.summaryFile);
writetable(areaSummary,OUT.areaSummaryFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
disp(areaSummary);
end

function [signByQuartet,groupByQuartet] = siteAssignments( ...
        sites,area,predictor,eligible,conditions)
nSites = numel(sites);
nQ = numel(eligible);
object = double(predictor.objectCode(sites,eligible));
signByQuartet = zeros(nSites,nQ);
for k = 1:nQ
    q = eligible(k);
    firstStimulus = 4*(q-1)+1;
    type = 1+conditions(firstStimulus,9);
    primary = 2*type-2+conditions(firstStimulus,5);
    assert(ismember(type,[1 2]) && ...
        ismember(conditions(firstStimulus,5),[1 2]));
    signByQuartet(object(:,k)==primary,k) = 1;
    signByQuartet(object(:,k)>0 & ...
        object(:,k)~=primary,k) = -1;
end
if area=="IT"
    signByQuartet(signByQuartet==0) = 1;
end
growth = predictor.growthCone(sites,eligible);
valid = isfinite(growth);
groupByQuartet = zeros(nSites,nQ,'uint8');
for k = 1:nQ
    siteRows = find(valid(:,k));
    [~,order] = sort(growth(siteRows,k),'ascend');
    for rank = 1:numel(siteRows)
        groupByQuartet(siteRows(order(rank)),k) = ...
            uint8(floor((rank-1)*6/numel(siteRows))+1);
    end
end
assert(isequal(signByQuartet~=0,valid) || area=="IT", ...
    'V1/V4 training mask differs from growth-cost eligibility.');
end

function X = makeFeatures(late,quartet,eligible,signs)
nTrials = numel(quartet);
nSites = size(late,2);
means = zeros(max(eligible),nSites);
for k = 1:numel(eligible)
    rows = quartet==eligible(k);
    assert(any(rows),'No trials for quartet %d.',eligible(k));
    means(eligible(k),:) = mean(late(rows,:),1);
end
[known,qIndex] = ismember(quartet,eligible);
assert(all(known));
X = (double(late)-means(quartet,:)) .* ...
    signs(:,qIndex).';
assert(isequal(size(X),[nTrials nSites]) && ...
    all(isfinite(X(:))));
end
