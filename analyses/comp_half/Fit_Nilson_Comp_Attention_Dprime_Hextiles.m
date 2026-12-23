function OUT = Fit_Nilson_Comp_Attention_Dprime_Hextiles(varargin)
% Fixed attention-d-prime weights in the saved Nilson growth-distance groups.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'Dataset','comp_half');
addParameter(p,'QuartetSubset','intact');
addParameter(p,'WeightTrainingSubset','same');
addParameter(p,'BootstrapIterations',300);
addParameter(p,'RandomSeed',260927);
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonDprimeHextiles'));
parse(p,varargin{:});
opt = p.Results;
dataset = lower(string(opt.Dataset));
subset = lower(string(opt.QuartetSubset));
weightTrainingSubset = lower(string(opt.WeightTrainingSubset));
assert(ismember(dataset,["comp_half" "comp_back100"]));
assert(ismember(subset,["intact" "all"]));
assert(ismember(weightTrainingSubset,["same" "all"]));
assert(weightTrainingSubset~="all" || ...
    (dataset=="comp_half" && subset=="intact"), ...
    'Four-animal weights can be evaluated only on intact CompHalf quartets.');
assert(dataset~="comp_back100" || subset=="all");
assert(opt.BootstrapIterations>=0 && ...
    opt.BootstrapIterations==floor(opt.BootstrapIterations));

if dataset=="comp_half"
    inputDir = fullfile(cfg.resultsRoot,'CompHalf','metadata');
    cacheFile = fullfile(inputDir,'comp_half_responses_3window_raw_N.mat');
    sourceStem = 'comp_half_attention_decoder_growth_distance_global_bins_insample_min1';
    if subset=="intact" && weightTrainingSubset=="same"
        sourceStem = [sourceStem '_intact'];
    end
    correctColumn = 10;
else
    inputDir = fullfile(cfg.resultsRoot,'CompBack100','metadata');
    cacheFile = fullfile(inputDir,'comp_back100_responses_3window_raw_N.mat');
    sourceStem = 'comp_back100_attention_decoder_growth_distance_global_bins_insample_min1';
    correctColumn = 9;
end
sourceFile = fullfile(inputDir,[sourceStem '.mat']);
A = load(sourceFile,'OUT');
source = A.OUT;
A = load(source.sourceSelectionFile,'OUT');
selection = A.OUT.siteTable;
A = load(source.sourcePredictorFile,'OUT');
predictor = A.OUT;
A = load(cacheFile);
if isfield(A,'CACHE'); cache = A.CACHE; else; cache = A.OUT; end
m = matfile(source.sourceTrialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nAllTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && nTimes==700 && ...
    isequal(timeMs,-200:499) && size(trialInfo,1)==nAllTrials);
assert(isequal(size(cache.meanAct,1),1024) && ...
    size(cache.meanAct,3)==3 && ...
    isequal(double(selection.site),(1:1024).'));
assert(isequal(size(predictor.growthCone,1),1024));
eligible = double(source.eligibleQuartets(:));
trainingWeights = [];
if weightTrainingSubset=="all"
    conditions = load(predictor.sourceSessionFile,'ALLMAT');
    keepQuartet = conditions.ALLMAT(4*(eligible-1)+1,9)==0;
    assert(nnz(keepQuartet)==78, ...
        'The expected intact CompHalf quartets have changed.');
    eligible = eligible(keepQuartet);
    weightFile = fullfile(repoRoot,'results','NilsonDprimeHextiles', ...
        'nilson_comp_half_all_attention_dprime_hextiles.mat');
    A = load(weightFile,'OUT');
    trainingWeights = A.OUT.result;
    assert(isequal(double(A.OUT.eligibleQuartets(:)), ...
        double(source.eligibleQuartets(:))), ...
        'The saved four-animal d-prime weights use different quartets.');
end
quartetAll = ceil(trialInfo(:,1)/4);
trials = find(trialInfo(:,correctColumn)==1 & ...
    ismember(quartetAll,eligible));
quartet = quartetAll(trials);
positive = trialInfo(trials,4)==2;
nTrials = numel(trials);
nQuartets = numel(eligible);
t = double(source.timeMs(:).');
assert(numel(t)==70 && nTrials>0);
lateSamples = timeMs>=300 & timeMs<500;
baselineMask = t>=-150 & t<=-1;
assert(nnz(lateSamples)==200 && nnz(baselineMask)>=5);
posRows = cell(nQuartets,1);
negRows = cell(nQuartets,1);
for k = 1:nQuartets
    posRows{k} = find(quartet==eligible(k) & positive);
    negRows{k} = find(quartet==eligible(k) & ~positive);
    assert(~isempty(posRows{k}) && ~isempty(negRows{k}));
end

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
areas = ["V1";"V4";"IT"];
result = cell(3,1);
slopeRows = cell(3,1);
for a = 1:3
    R = source.area{a};
    assert(R.area==areas(a));
    siteKeep = any(R.groupByQuartet>0,2);
    sites = double(R.sites(siteKeep));
    groups = double(R.groupByQuartet(siteKeep,:));
    signs = double(R.signByQuartet(siteKeep,:));
    if weightTrainingSubset=="all"
        groups = groups(:,keepQuartet);
        signs = signs(:,keepQuartet);
    end
    signs(groups==0) = 0;
    assert(all(signs(groups>0)~=0,'all'));
    nSites = numel(sites);
    responseScale = reshape(max(double(cache.meanAct(sites,:,2:3)), ...
        [],[2 3],'omitnan'),nSites,1)-selection.muSpont(sites);
    assert(all(isfinite(responseScale) & responseScale>0));
    dprime = nan(nSites,1);
    nValidQuartets = zeros(nSites,1);
    rawContrast = zeros(nSites,nQuartets,70,'single');
    lateBinMask = t>=300 & t<500;
    for i = 1:nSites
        raw = double(squeeze(m.ALLMUA(sites(i),:,:)));
        assert(isequal(size(raw),[nAllTrials nTimes]));
        y = mean(raw(trials,lateSamples),2,'omitnan');
        sumT=0; sumD=0; sumSqT=0; sumSqD=0; totalWeight=0;
        response = (raw(trials,:)-selection.muSpont(sites(i)))/ ...
            responseScale(i);
        binned = squeeze(mean(reshape(response,nTrials,10,70),2,'omitnan'));
        for k = 1:nQuartets
            if groups(i,k)==0; continue; end
            if signs(i,k)==1
                target = posRows{k}; distractor = negRows{k};
            else
                target = negRows{k}; distractor = posRows{k};
            end
            yt = y(target); yd = y(distractor);
            yt = yt(isfinite(yt)); yd = yd(isfinite(yd));
            if isempty(yt) || isempty(yd); continue; end
            w = min(numel(yt),numel(yd));
            sumT = sumT+w*mean(yt); sumD = sumD+w*mean(yd);
            sumSqT = sumSqT+w*mean(yt.^2);
            sumSqD = sumSqD+w*mean(yd.^2);
            totalWeight = totalWeight+w;
            nValidQuartets(i) = nValidQuartets(i)+1;
            contrast = mean(binned(posRows{k},:),1)- ...
                mean(binned(negRows{k},:),1);
            directLateContrast = (mean(y(posRows{k}))- ...
                mean(y(negRows{k})))/responseScale(i);
            assert(abs(mean(contrast(lateBinMask))- ...
                directLateContrast)<1e-5);
            rawContrast(i,k,:) = single(contrast);
        end
        if nValidQuartets(i)>=5 && totalWeight>0
            muT=sumT/totalWeight; muD=sumD/totalWeight;
            varT=max(0,sumSqT/totalWeight-muT^2);
            varD=max(0,sumSqD/totalWeight-muD^2);
            pooledSD=sqrt((varT+varD)/2);
            if pooledSD>0; dprime(i)=(muT-muD)/pooledSD; end
        end
        if mod(i,40)==0 || i==nSites
            fprintf('%s %s: %d/%d sites read\n',dataset,R.area,i,nSites);
        end
    end
    if weightTrainingSubset=="all"
        trained = trainingWeights{a};
        assert(isequal(double(trained.sites(:)),sites(:)), ...
            'Four-animal d-prime sites differ from the evaluation source.');
        dprime = double(trained.dprime(:));
        nValidQuartets = double(trained.nValidQuartets(:));
    end
    validSite = isfinite(dprime);
    weights = dprime;
    weights(~validSite) = 0;
    denominator = sum(abs(weights).*double(signs~=0),1);
    scorableQuartet = denominator>0;
    assert(any(scorableQuartet));
    fprintf('%s %s: %d/%d quartets scorable\n', ...
        dataset,R.area,nnz(scorableQuartet),nQuartets);
    denominator(~scorableQuartet) = 1;
    trace = double(rawContrast).*reshape(weights,[],1,1).* ...
        reshape(signs,[],nQuartets,1)./ ...
        reshape(denominator,1,nQuartets,1);
    fullScores = reshape(sum(trace,1),nQuartets,70);
    groupMatrix = cell(6,1);
    observed = nan(6,70);
    growth = double(predictor.growthCone(sites,eligible));
    x = nan(6,1);
    reconstructed = zeros(nQuartets,70);
    for g = 1:6
        inGroup = groups==g;
        assert(any(inGroup(:)));
        groupMatrix{g} = reshape(trace.* ...
            reshape(double(inGroup),nSites,nQuartets,1), ...
            nSites,nQuartets*70);
        score = reshape(sum(groupMatrix{g},1),nQuartets,70);
        reconstructed = reconstructed+score;
        observed(g,:) = mean(score(any(inGroup,1) & ...
            scorableQuartet,:),1);
        x(g) = median(growth(inGroup));
    end
    reconstructionError = max(abs(reconstructed(:)-fullScores(:)));
    assert(reconstructionError<1e-10 && all(diff(x)>0));
    Y = observed-mean(observed(:,baselineMask),2);
    fit = fitCurves(Y,t,x);
    assert(fit.exitflag>0 && all(isfinite(fit.summary.t50)));
    selected = true(6,1);
    if areas(a)=="IT"; selected(1)=false; end
    slope = slopeFit(x,fit.summary.t50,selected);
    bootSlope = nan(opt.BootstrapIterations,1);
    for b = 1:opt.BootstrapIterations
        draw = randi(nSites,nSites,1);
        multiplicity = accumarray(draw,1,[nSites 1]);
        bootMean = nan(6,70);
        for g = 1:6
            counts = double(multiplicity.')*double(groups==g);
            score = reshape(double(multiplicity.')*groupMatrix{g}, ...
                nQuartets,70);
            bootMean(g,:) = mean(score(counts>0 & ...
                scorableQuartet,:),1);
        end
        if any(~isfinite(bootMean(:))); continue; end
        bootMean = bootMean-mean(bootMean(:,baselineMask),2);
        try
            bootFit = fitCurves(bootMean,t,x);
            if bootFit.exitflag>0
                bootSlope(b) = slopeFit(x,bootFit.summary.t50,selected);
            end
        catch
            % A nonconvergent resample contributes no slope.
        end
    end
    valid = bootSlope(isfinite(bootSlope));
    ci = [NaN NaN];
    if ~isempty(valid); ci = prctile(valid,[2.5 97.5]); end
    result{a} = struct('area',areas(a),'sites',sites, ...
        'dprime',dprime,'nValidQuartets',nValidQuartets, ...
        'nValidSites',nnz(validSite),'groupByQuartet',groups, ...
        'signByQuartet',signs,'growthMedian',x, ...
        'curve',observed,'baselineCorrected',Y,'fit',fit, ...
        'selectedMask',selected,'selectedSlope',slope, ...
        'scorableQuartet',scorableQuartet, ...
        'bootstrapSlope',bootSlope,'slopeCI',ci, ...
        'reconstructionError',reconstructionError);
    slopeRows{a} = table(areas(a),nSites,nnz(validSite), ...
        nnz(scorableQuartet), ...
        slope,ci(1),ci(2),nnz(isfinite(bootSlope)), ...
        'VariableNames',{'area','nRFSites','nValidDprimeSites', ...
        'nScorableQuartets', ...
        'slopeMsPerCone','slopeCILow','slopeCIHigh', ...
        'nValidBootstrap'});
    fprintf('%s %s: %.2f [%.2f, %.2f] ms/cone\n', ...
        dataset,areas(a),slope,ci(1),ci(2));
end

summary = vertcat(slopeRows{:});
outputDir = char(opt.OutputRoot);
if ~isfolder(outputDir); mkdir(outputDir); end
stem = sprintf('nilson_%s_%s_attention_dprime_hextiles',dataset,subset);
if weightTrainingSubset=="all"
    stem = [stem '_weights_all'];
end
OUT = struct('dataset',dataset,'quartetSubset',subset, ...
    'weightTrainingSubset',weightTrainingSubset, ...
    'sourceDecoderFile',sourceFile, ...
    'sourceTrialFile',source.sourceTrialFile, ...
    'sourceResponseFile',cacheFile,'eligibleQuartets',eligible, ...
    'options',opt,'result',{result},'summary',summary, ...
    'resultFile',fullfile(outputDir,[stem '.mat']), ...
    'summaryFile',fullfile(outputDir,[stem '_slopes.csv']), ...
    'figureFile',fullfile(outputDir,[stem '.png']));
assert(~isfile(OUT.resultFile) && ~isfile(OUT.summaryFile) && ...
    ~isfile(OUT.figureFile),'D-prime outputs already exist.');
h = figure('Color','w','Visible','off','Position',[80 80 1400 1100]);
layout = tiledlayout(h,3,2,'Padding','compact');
for a = 1:3
    Z = result{a};
    ax = nexttile(layout,2*a-1);
    plot(ax,t,Z.baselineCorrected','LineWidth',1.1);
    xlim(ax,[0 500]); grid(ax,'on');
    title(ax,sprintf('%s | fixed d-prime weights',Z.area));
    xlabel(ax,'Time from stimulus onset (ms)');
    ylabel(ax,'Decoder contribution');
    ax = nexttile(layout,2*a);
    plot(ax,Z.growthMedian,Z.fit.summary.t50,'o','MarkerSize',7);
    hold(ax,'on');
    xx = linspace(min(Z.growthMedian),max(Z.growthMedian),100);
    yy = [ones(numel(xx),1) xx(:)]* ...
        ([ones(nnz(Z.selectedMask),1) ...
          Z.growthMedian(Z.selectedMask)]\ ...
         Z.fit.summary.t50(Z.selectedMask));
    plot(ax,xx,yy,'k--'); grid(ax,'on');
    xlabel(ax,'Median growth-cone distance');
    ylabel(ax,'Fitted t50 (ms)');
    title(ax,sprintf('Slope %.1f [%.1f, %.1f] ms/cone', ...
        Z.selectedSlope,Z.slopeCI(1),Z.slopeCI(2)));
end
title(layout,sprintf('Nilson %s %s | d-prime hextile timing',dataset,subset));
print(h,OUT.figureFile,'-dpng','-r160');
close(h);
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end

function fit = fitCurves(Y,t,x)
G = struct('groupMeanSigned',double(Y), ...
    'timeWindows',[t(:) t(:)], ...
    'groupSummary',table((1:6).',x(:),x(:), ...
    'VariableNames',{'groupIdx','alongMin','alongMax'}));
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',80,'fitEndMs',450,'smoothW',1, ...
    'plotMode','none','useT50SEWeightedRegression',false, ...
    'verbose',false);
end

function slope = slopeFit(x,y,mask)
X = [ones(nnz(mask),1) x(mask)];
b = X\y(mask);
slope = b(2);
end
