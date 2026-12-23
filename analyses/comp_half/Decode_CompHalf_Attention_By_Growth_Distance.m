function OUT = Decode_CompHalf_Attention_By_Growth_Distance(varargin)
% Train full-object attention decoders; probe fixed weights by RF distance.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'SNRThreshold',0.7);
addParameter(p,'BinWidthMs',10);
addParameter(p,'Alpha',0.25);
addParameter(p,'NumLambda',12);
addParameter(p,'FixedLambdaFraction',0.05);
addParameter(p,'EvaluationMode','heldout');
addParameter(p,'MinSitesPerSextile',1);
addParameter(p,'AggregationMode','quartet');
addParameter(p,'QuartetSubset','all');
addParameter(p,'Dataset','comp_half');
addParameter(p,'GroupingMode','pooled_reference');
addParameter(p,'RandomSeed',260926);
parse(p,varargin{:});
opt = p.Results;
mode = lower(string(opt.EvaluationMode));
groupingMode = lower(string(opt.GroupingMode));
aggregationMode = lower(string(opt.AggregationMode));
quartetSubset = lower(string(opt.QuartetSubset));
dataset = lower(string(opt.Dataset));
if dataset=="comp_back100"
    datasetLabel = 'CompBack100';
else
    datasetLabel = 'CompHalf';
end
assert(opt.BinWidthMs==10 && opt.NumLambda>=10 && ...
    opt.Alpha>0 && opt.Alpha<=1 && ...
    opt.FixedLambdaFraction>0 && opt.FixedLambdaFraction<1 && ...
    ismember(mode,["heldout" "insample"]) && ...
    ismember(groupingMode,["pooled_reference" "within_quartet"]) && ...
    ismember(aggregationMode,["quartet" "site_weighted"]) && ...
    ismember(quartetSubset,["all" "intact"]) && ...
    ismember(dataset,["comp_half" "comp_back100"]) && ...
    opt.MinSitesPerSextile>=1 && ...
    opt.MinSitesPerSextile==floor(opt.MinSitesPerSextile));
assert(aggregationMode~="site_weighted" || mode=="insample", ...
    'Site-weighted exploratory aggregation requires in-sample mode.');
assert(dataset~="comp_back100" || quartetSubset=="all", ...
    'CompBack100 contains only the intact animal pair.');
inputDir = fullfile(char(opt.InputRoot),'metadata');
outputDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
selectionFile = fullfile(inputDir,sprintf( ...
    '%s_visual_responsiveness_object_windows_N.mat',dataset));
attentionFile = fullfile(inputDir,sprintf( ...
    '%s_attention_index_histograms_V1_V4_IT_300_500ms.mat',dataset));
predictorFile = fullfile(inputDir,sprintf( ...
    '%s_growth_cone_predictors_N.mat',dataset));
trialFile = fullfile(cfg.dataRoot,'Mr Nilson',char(dataset), ...
    sprintf('ObjAtt_Shapes_%s_MUA_trials.mat',dataset));
if dataset=="comp_back100"
    referenceFile = fullfile(cfg.resultsRoot,'CompHalf','metadata', ...
        ['comp_half_attention_decoder_growth_distance_global_bins_' ...
        'insample_min1_siteweighted_intact.mat']);
    correctColumn = 9;
    nTotalQuartets = 80;
else
    referenceFile = fullfile(inputDir, ...
        'comp_half_growth_cone_attention_timing_pooled.mat');
    correctColumn = 10;
    nTotalQuartets = 149;
end
assert(isfile(selectionFile) && isfile(attentionFile) && ...
    isfile(predictorFile) && isfile(trialFile) && ...
    (groupingMode~="pooled_reference" || isfile(referenceFile)) && ...
    exist('lassoglm','file')==2,'Required CompHalf inputs are missing.');
A = load(selectionFile,'OUT'); selection = A.OUT.siteTable;
A = load(attentionFile,'OUT'); attention = A.OUT;
A = load(predictorFile,'OUT'); predictor = A.OUT;
if dataset=="comp_back100"
    assert(isequal(string(predictor.objectCodeLabels(2:3)), ...
        ["monkey";"crocodile"]), ...
        'CompBack100 predictor object-code order changed.');
end
if groupingMode=="pooled_reference"
    A = load(referenceFile,'OUT'); reference = A.OUT;
end
S = load(predictor.sourceSessionFile,'ALLMAT');
conditions = double(S.ALLMAT);
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nAllTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && nTimes==700 && ...
    isequal(timeMs,-200:499) && ...
    size(trialInfo,1)==nAllTrials && ...
    isequal(double(selection.site),(1:1024).') && ...
    isequal(size(predictor.growthCone),[1024 nTotalQuartets]) && ...
    size(conditions,1)==4*nTotalQuartets && ...
    size(conditions,2)==correctColumn-1 && ...
    size(trialInfo,2)>=correctColumn && ...
    all(max(abs(trialInfo(:,1:correctColumn-1)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Trial, selection, or geometry dimensions have changed.');
eligible = double(attention.eligibleQuartets(:));
if dataset=="comp_back100"
    assert(numel(eligible)==80, ...
        'Unexpected CompBack100 eligible quartet count.');
end
if quartetSubset=="intact"
    intact = conditions(4*(eligible-1)+1,9)==0;
    eligible = eligible(intact);
    assert(numel(eligible)==78, ...
        'Unexpected number of eligible intact-animal quartets.');
end
quartetAll = ceil(trialInfo(:,1)/4);
useTrial = trialInfo(:,correctColumn)==1 & ...
    ismember(quartetAll,eligible);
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
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
if mode=="heldout"
    foldIndex = balancedTwoFold(stimulus);
    nFits = 2;
else
    foldIndex = ones(numel(stimulus),1);
    nFits = 1;
end
nBins = nTimes/opt.BinWidthMs;
binTimeMs = timeMs(1:opt.BinWidthMs:end)+ ...
    (opt.BinWidthMs-1)/2;
lateBins = binTimeMs>=300 & binTimeMs<500;
areas = ["V1";"V4";"IT"];
areaResult = cell(3,1);
for a = 1:3
    name = areas(a);
    if name=="IT"
        visualScore = selection.itQuartetMax;
    else
        if dataset=="comp_back100"
            visualScore = selection.maxFour;
        else
            visualScore = selection.maxEight;
        end
    end
    sites = double(selection.site(selection.area==name & ...
        isfinite(visualScore) & visualScore>opt.SNRThreshold & ...
        isfinite(selection.muSpont) & ...
        isfinite(selection.sdSpont) & ...
        selection.sdSpont>0));
    assert(~isempty(sites),'No eligible %s sites.',name);
    edges = [];
    if groupingMode=="pooled_reference"
        if dataset=="comp_back100"
            prior = reference.area{a};
            assert(prior.area==name && ...
                reference.options.MinSitesPerSextile==1 && ...
                strcmp(reference.quartetSubset,'intact'), ...
                'CompHalf intact reference does not match.');
            edges = prior.distanceBinEdges;
        else
            prior = reference.result{a,6};
            assert(prior.area==name && prior.pool=="all four" && ...
                height(prior.groupTable)==6, ...
                'The pooled reference bins differ from the six-group analysis.');
            edges = [-inf;zeros(5,1);inf];
            for g = 1:5
                last = max(prior.comboTable.growthCone( ...
                    prior.comboTable.group==g));
                first = min(prior.comboTable.growthCone( ...
                    prior.comboTable.group==g+1));
                assert(last<first,'Reference bins overlap at %s group %d.', ...
                    name,g);
                edges(g+1) = (last+first)/2;
            end
            assert(all(discretize(prior.comboTable.growthCone,edges)== ...
                prior.comboTable.group), ...
                'The reconstructed bins do not match saved assignments.');
        end
    end
    [signByQuartet,groupByQuartet] = siteAssignments( ...
        sites,name,predictor,eligible,conditions,edges,dataset);
    nSites = numel(sites);
    nTrials = numel(trials);
    binned = zeros(nTrials,nSites,nBins,'single');
    for i = 1:nSites
        site = sites(i);
        raw = double(squeeze(m.ALLMUA(site,:,:)));
        assert(isequal(size(raw),[nAllTrials nTimes]), ...
            'Unexpected trial data at site %d.',site);
        raw = (raw(trials,:)-selection.muSpont(site))/ ...
            selection.sdSpont(site);
        block = reshape(raw,nTrials,opt.BinWidthMs,nBins);
        binned(:,i,:) = single(mean(block,2,'omitnan'));
    end
    assert(all(isfinite(binned(:))), ...
        '%s has nonfinite binned trial responses.',name);
    lateResponse = mean(binned(:,:,lateBins),3);
    fold = cell(nFits,1);
    difference = nan(numel(eligible),6,nBins,nFits,'single');
    nObjectSites = sum(groupByQuartet>0,1);
    nWeightedSites = zeros(numel(eligible),6,nFits);
    for f = 1:nFits
        if mode=="heldout"
            isTrain = foldIndex~=f;
            isTest = ~isTrain;
        else
            isTrain = true(nTrials,1);
            isTest = isTrain;
        end
        X = makeFoldFeatures(lateResponse,quartet,eligible, ...
            signByQuartet,isTrain);
        variableSite = std(X(isTrain,:),0,1)>1e-8;
        assert(nnz(variableSite)>=2, ...
            '%s has too few variable training sites.',name);
        weights = zeros(nSites,1);
        if mode=="heldout"
            [B,stats] = lassoglm(X(isTrain,variableSite), ...
                classLabel(isTrain)==1,'binomial', ...
                'Alpha',opt.Alpha,'NumLambda',opt.NumLambda, ...
                'CV',3);
            chosen = stats.Index1SE;
        else
            [B,stats] = lassoglm(X(isTrain,variableSite), ...
                classLabel(isTrain)==1,'binomial', ...
                'Alpha',opt.Alpha,'NumLambda',opt.NumLambda, ...
                'LambdaRatio',opt.FixedLambdaFraction, ...
                'CV','resubstitution');
            % MATLAB orders this path from weakest to strongest penalty.
            chosen = 1;
        end
        weights(variableSite) = B(:,chosen);
        intercept = stats.Intercept(chosen);
        predicted = X(isTest,:)*weights+intercept;
        fold{f} = struct('weights',weights, ...
            'intercept',intercept,'lambda',stats.Lambda(chosen), ...
            'accuracy',mean((predicted>0)== ...
            (classLabel(isTest)==1)), ...
            'nNonzero',nnz(abs(weights)>1e-8), ...
            'nTrainTrials',nnz(isTrain), ...
            'nTestTrials',nnz(isTest));
        for k = 1:numel(eligible)
            rows = find(isTest & quartet==eligible(k));
            positive = classLabel(rows)==1;
            assert(any(positive) && any(~positive), ...
                'Fold %d lacks an attention class in quartet %d.', ...
                f,eligible(k));
            response = double(binned(rows,:,:));
            for g = 1:6
                keep = groupByQuartet(:,k)==g;
                if nnz(keep)<opt.MinSitesPerSextile; continue; end
                localWeight = weights.*signByQuartet(:,k).*keep;
                nWeightedSites(k,g,f) = nnz(abs(localWeight)>1e-8);
                if aggregationMode=="site_weighted" && ...
                        nWeightedSites(k,g,f)==0
                    continue;
                end
                score = squeeze(sum(bsxfun(@times,response, ...
                    reshape(localWeight,1,nSites,1)),2));
                contrast = mean(score(positive,:),1)- ...
                    mean(score(~positive,:),1);
                if aggregationMode=="site_weighted"
                    contrast = contrast/nWeightedSites(k,g,f);
                end
                difference(k,g,:,f) = single(contrast);
            end
        end
        fprintf('%s fit %d: accuracy %.1f%%, %d nonzero weights\n', ...
            name,f,100*fold{f}.accuracy,fold{f}.nNonzero);
    end
    quartetDifference = mean(difference,4,'omitnan');
    if aggregationMode=="site_weighted"
        curve = nan(6,nBins);
        for g = 1:6
            counts = nWeightedSites(:,g,1);
            values = reshape(double(quartetDifference(:,g,:)), ...
                numel(eligible),nBins);
            valid = isfinite(values);
            values(~valid) = 0;
            denominator = sum(counts.*valid,1);
            assert(all(denominator>0), ...
                '%s group %d has no contributing sites.',name,g);
            curve(g,:) = sum(counts.*values,1)./denominator;
        end
        sem = nan(6,nBins);
    else
        curve = reshape(mean(quartetDifference,1,'omitnan'),6,nBins);
        sem = reshape(std(quartetDifference,0,1,'omitnan'),6,nBins) ./ ...
            sqrt(sum(any(isfinite(quartetDifference),3),1)).';
    end
    areaResult{a} = struct('area',name,'sites',sites, ...
        'distanceBinEdges',edges, ...
        'signByQuartet',signByQuartet, ...
        'groupByQuartet',groupByQuartet, ...
        'fold', {fold},'quartetDifference',quartetDifference, ...
        'curve',curve,'sem',sem, ...
        'nObjectSites',nObjectSites, ...
        'nWeightedSites',nWeightedSites, ...
        'nQuartetsPerGroup',reshape(sum(any( ...
        isfinite(quartetDifference),3),1),6,1));
    clear binned lateResponse difference
end
if ~isfolder(outputDir); mkdir(outputDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
summaryRows = cell(18,1);
for a = 1:3
    R = areaResult{a};
    growth = predictor.growthCone(R.sites,eligible);
    accuracy = mean(cellfun(@(x) x.accuracy,R.fold));
    for g = 1:6
        counts = sum(R.groupByQuartet==g,1);
        counts = counts(counts>=opt.MinSitesPerSextile);
        weighted = reshape(R.nWeightedSites(:,g,:),[],1);
        weighted = weighted(weighted>0);
        index = (a-1)*6+g;
        summaryRows{index} = table(R.area,g, ...
            R.nQuartetsPerGroup(g), ...
            median(growth(R.groupByQuartet==g)), ...
            median(counts), ...
            median(weighted), ...
            mean(R.curve(g,lateBins)), ...
            accuracy, ...
            'VariableNames',{'area','group','nQuartets', ...
            'medianGrowthCost','medianSitesPresent', ...
            'medianWeightedSitesPresent','lateScoreDifference', ...
            'fullDecoderAccuracy'});
    end
end
summary = vertcat(summaryRows{:});
if mode=="heldout"
    stem = sprintf('%s_attention_decoder_growth_distance_pilot',dataset);
    scoreLabel = 'Held-out score difference';
    trainingLabel = 'two-fold held-out trials';
else
    stem = sprintf('%s_attention_decoder_growth_distance_insample_min%d', ...
        dataset,opt.MinSitesPerSextile);
    scoreLabel = 'Full-data score difference';
    trainingLabel = 'full-data fit and test';
end
if groupingMode=="pooled_reference"
    stem = strrep(stem,'growth_distance', ...
        'growth_distance_global_bins');
    groupingLabel = 'pooled absolute-distance bins';
else
    groupingLabel = 'within-quartet sextiles';
end
if aggregationMode=="site_weighted"
    stem = [stem '_siteweighted'];
end
if quartetSubset=="intact"
    stem = [stem '_intact'];
end
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1900 1300]);
layout = tiledlayout(h,3,1,'Padding','compact', ...
    'TileSpacing','compact');
colors = lines(6);
for a = 1:3
    ax = nexttile(layout,a);
    hold(ax,'on');
    R = areaResult{a};
    for g = 1:6
        plot(ax,binTimeMs,R.curve(g,:), ...
            'Color',colors(g,:),'LineWidth',1.5);
    end
    xline(ax,0,':','HandleVisibility','off');
    yline(ax,0,':','HandleVisibility','off');
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,scoreLabel);
    title(ax,sprintf('%s | %d sites | accuracy %.1f%% | quartets per bin %s', ...
        R.area,numel(R.sites),100*mean(cellfun(@(x) x.accuracy,R.fold)), ...
        mat2str(R.nQuartetsPerGroup.')), ...
        'FontWeight','bold');
    if a==1
        legend(ax,compose('Distance group %d',1:6), ...
            'Location','best');
    end
end
xlabel(layout,'Time from stimulus onset (ms)');
title(layout,sprintf(['%s fixed attention-decoder weights by ' ...
    'growth-cone distance | %s quartets | %s | %s | minimum %d RF sites'], ...
    datasetLabel,quartetSubset,groupingLabel,trainingLabel, ...
    opt.MinSitesPerSextile), ...
    'FontWeight','bold');
OUT = struct();
OUT.area = areaResult;
OUT.summary = summary;
OUT.eligibleQuartets = eligible;
OUT.timeMs = binTimeMs;
OUT.foldIndex = foldIndex;
OUT.options = opt;
OUT.sourceSelectionFile = selectionFile;
OUT.sourcePredictorFile = predictorFile;
if groupingMode=="pooled_reference"
    OUT.sourceReferenceFile = referenceFile;
end
OUT.sourceTrialFile = trialFile;
OUT.description = ['One elastic-net attention decoder per area is trained ' ...
    'on visually selected sites with quartet centering. ' ...
    'V1/V4 off-object site responses are zeroed; IT includes all ' ...
    'visually selected sites. Foreground-object labels are aligned to ' ...
    'the RF object for localized sites. Six growth-cost ' ...
    'groups mask only score calculation; weights are not retrained. ' ...
    'Distance groups follow the grouping mode in options. ' ...
    'Quartet mode scores are not normalized by group size. ' ...
    'Exploratory site-weighted mode divides each quartet score by ' ...
    'its number of nonzero-weight sites, then pools quartets with ' ...
    'those site counts as weights; no uncertainty is estimated.'];
OUT.quartetSubset = char(quartetSubset);
OUT.dataset = char(dataset);
OUT.evaluationNote = char(mode);
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.resultFile = fullfile(outputDir,[stem '.mat']);
OUT.summaryFile = fullfile(outputDir,[stem '_summary.csv']);
print(h,OUT.pngFile,'-dpng','-r180');
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
end

function fold = balancedTwoFold(stimulus)
fold = zeros(numel(stimulus),1);
for s = unique(stimulus(:)).'
    rows = find(stimulus==s);
    rows = rows(randperm(numel(rows)));
    labels = repmat((1:2).',ceil(numel(rows)/2),1);
    fold(rows) = labels(1:numel(rows));
end
assert(all(ismember(fold,[1 2])));
end

function [signByQuartet,groupByQuartet] = siteAssignments( ...
        sites,area,predictor,eligible,conditions,edges,dataset)
nSites = numel(sites);
nQ = numel(eligible);
object = double(predictor.objectCode(sites,eligible));
signByQuartet = zeros(nSites,nQ);
for k = 1:nQ
    q = eligible(k);
    firstStimulus = 4*(q-1)+1;
    if dataset=="comp_back100"
        primary = 3-conditions(firstStimulus,5);
    else
        type = 1+conditions(firstStimulus,9);
        primary = 2*type-2+conditions(firstStimulus,5);
        assert(ismember(type,[1 2]));
    end
    assert(ismember(conditions(firstStimulus,5),[1 2]));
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
if isempty(edges)
    for k = 1:nQ
        siteRows = find(valid(:,k));
        [~,order] = sort(growth(siteRows,k),'ascend');
        for rank = 1:numel(siteRows)
            groupByQuartet(siteRows(order(rank)),k) = ...
                uint8(floor((rank-1)*6/numel(siteRows))+1);
        end
    end
else
    assigned = discretize(growth,edges);
    groupByQuartet(valid) = uint8(assigned(valid));
end
assert(isequal(signByQuartet~=0,valid) || area=="IT", ...
    'V1/V4 training mask differs from growth-distance eligibility.');
end

function X = makeFoldFeatures(late,quartet,eligible,signs,isTrain)
nTrials = numel(quartet);
nSites = size(late,2);
means = zeros(max(eligible),nSites);
for k = 1:numel(eligible)
    rows = isTrain & quartet==eligible(k);
    assert(any(rows),'Training fold lacks quartet %d.',eligible(k));
    means(eligible(k),:) = mean(late(rows,:),1);
end
[known,qIndex] = ismember(quartet,eligible);
assert(all(known));
X = (double(late)-means(quartet,:)) .* ...
    signs(:,qIndex).';
assert(isequal(size(X),[nTrials nSites]) && ...
    all(isfinite(X(:))));
end
