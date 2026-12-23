function OUT = Fit_Figaro_CompBack100_Dprime_Hextiles(varargin)
% Fixed attention-d-prime readout by quartet-specific growth-cost hextile.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'BootstrapIterations',300);
addParameter(p,'RandomSeed',260927);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapIterations>=0 && ...
    opt.BootstrapIterations==floor(opt.BootstrapIterations));

inputDir = fullfile(char(opt.InputRoot),'metadata');
selectionFile = fullfile(inputDir, ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
responseFile = fullfile(inputDir, ...
    'figaro_comp_back100_responses_3window_raw.mat');
predictorFile = fullfile(inputDir, ...
    'figaro_comp_back100_growth_cone_predictors.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
assert(all(cellfun(@isfile,{selectionFile,responseFile, ...
    predictorFile,trialFile})),'A Figaro analysis input is missing.');
A = load(selectionFile,'OUT'); selection = A.OUT;
A = load(responseFile,'CACHE'); cache = A.CACHE;
A = load(predictorFile,'OUT'); predictor = A.OUT;
S = load(predictor.sourceSessionFile,'ALLMAT');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && nTrials==2880 && nTimes==700 && ...
    isequal(timeMs,-200:499) && ...
    isequal(size(S.ALLMAT),[120 8]) && ...
    isequal(size(cache.meanAct),[1024 120 3]) && ...
    isequal(size(predictor.growthCone),[1024 30]) && ...
    isequal(double(selection.siteTable.site),(1:1024).') && ...
    all(trialInfo(:,9)==1) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    S.ALLMAT(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Figaro trial or analysis metadata changed.');
quartet = ceil(trialInfo(:,1)/4);
positive = trialInfo(:,4)==2;
posRows = cell(30,1);
negRows = cell(30,1);
for q = 1:30
    posRows{q} = find(quartet==q & positive);
    negRows{q} = find(quartet==q & ~positive);
    assert(~isempty(posRows{q}) && ~isempty(negRows{q}));
end
t = timeMs(1:10:end)+4.5;
baselineMask = t>=-150 & t<=-1;
lateSamples = timeMs>=300 & timeMs<500;
lateBins = t>=300 & t<500;
assert(numel(t)==70 && nnz(lateSamples)==200 && ...
    nnz(lateBins)==20 && nnz(baselineMask)>=5);

nSpont = double(cache.nObservations(:,:,1));
spontMean = double(cache.meanAct(:,:,1));
validSpont = nSpont>0 & isfinite(spontMean);
nSpont(~validSpont) = 0;
spontMean(~validSpont) = 0;
muSpont = sum(nSpont.*spontMean,2)./sum(nSpont,2);
assert(all(isfinite(muSpont)));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
areas = ["V1";"V4";"IT"];
result = cell(3,1);
slopeRows = cell(3,1);
for a = 1:3
    area = areas(a);
    if area=="IT"
        visualScore = selection.siteTable.itQuartetMax;
    else
        visualScore = selection.siteTable.maxFour;
    end
    keep = selection.siteTable.area==area & ...
        visualScore>0.5 & ...
        selection.siteTable.hasInBoundsRF & ...
        any(isfinite(predictor.growthCone),2);
    if area=="V1"; assert(nnz(keep)==168); end
    keep = keep & ~ismember(selection.siteTable.site,analysis_excluded_sites('F'));
    sites = double(selection.siteTable.site(keep));
    nSites = numel(sites);
    assert(nSites>0,'No eligible sites in %s.',area);
    if area=="V4"; assert(nSites==43); end
    if area=="IT"; assert(nSites==127); end
    growth = double(predictor.growthCone(sites,:));
    object = double(predictor.objectCode(sites,:));
    groups = zeros(nSites,30,'uint8');
    signs = zeros(nSites,30);
    for q = 1:30
        candidates = find(isfinite(growth(:,q)));
        [~,order] = sort(growth(candidates,q),'ascend');
        for rank = 1:numel(candidates)
            groups(candidates(order(rank)),q) = ...
                uint8(floor((rank-1)*6/numel(candidates))+1);
        end
        firstStimulus = 4*(q-1)+1;
        primaryClass = S.ALLMAT(firstStimulus,5);
        assert(ismember(primaryClass,[1 2]));
        signs(object(:,q)==3-primaryClass,q) = 1;
        signs(object(:,q)==primaryClass,q) = -1;
    end
    assert(isequal(groups>0,signs~=0));
    responseScale = reshape(max(double( ...
        cache.meanAct(sites,:,2:3)),[],[2 3],'omitnan'), ...
        nSites,1)-muSpont(sites);
    assert(all(isfinite(responseScale) & responseScale>0));
    dprime = nan(nSites,1);
    nValidQuartets = zeros(nSites,1);
    rawContrast = zeros(nSites,30,70,'single');
    for i = 1:nSites
        raw = double(squeeze(m.ALLMUA(sites(i),:,:)));
        assert(isequal(size(raw),[nTrials nTimes]));
        late = mean(raw(:,lateSamples),2,'omitnan');
        response = (raw-muSpont(sites(i)))/responseScale(i);
        binned = squeeze(mean(reshape(response,nTrials,10,70),2,'omitnan'));
        sumT=0; sumD=0; sumSqT=0; sumSqD=0; totalWeight=0;
        for q = 1:30
            if groups(i,q)==0; continue; end
            if signs(i,q)==1
                target = posRows{q}; distractor = negRows{q};
            else
                target = negRows{q}; distractor = posRows{q};
            end
            yt = late(target); yd = late(distractor);
            yt = yt(isfinite(yt)); yd = yd(isfinite(yd));
            if isempty(yt) || isempty(yd); continue; end
            w = min(numel(yt),numel(yd));
            sumT = sumT+w*mean(yt); sumD = sumD+w*mean(yd);
            sumSqT = sumSqT+w*mean(yt.^2);
            sumSqD = sumSqD+w*mean(yd.^2);
            totalWeight = totalWeight+w;
            nValidQuartets(i) = nValidQuartets(i)+1;
            contrast = mean(binned(posRows{q},:),1)- ...
                mean(binned(negRows{q},:),1);
            direct = (mean(late(posRows{q}))- ...
                mean(late(negRows{q})))/responseScale(i);
            assert(abs(mean(contrast(lateBins))-direct)<1e-5);
            rawContrast(i,q,:) = single(contrast);
        end
        if nValidQuartets(i)>=5 && totalWeight>0
            muT=sumT/totalWeight; muD=sumD/totalWeight;
            varT=max(0,sumSqT/totalWeight-muT^2);
            varD=max(0,sumSqD/totalWeight-muD^2);
            pooledSD=sqrt((varT+varD)/2);
            if pooledSD>0; dprime(i)=(muT-muD)/pooledSD; end
        end
        if mod(i,40)==0 || i==nSites
            fprintf('Figaro CompBack100 %s: %d/%d sites\n', ...
                area,i,nSites);
        end
    end
    validSite = isfinite(dprime);
    weights = dprime;
    weights(~validSite) = 0;
    denominator = sum(abs(weights).*double(signs~=0),1);
    scorable = denominator>0;
    assert(any(scorable));
    fprintf('%s: %d/30 quartets scorable\n',area,nnz(scorable));
    denominator(~scorable) = 1;
    trace = double(rawContrast).*reshape(weights,[],1,1).* ...
        reshape(signs,[],30,1)./reshape(denominator,1,30,1);
    fullScore = reshape(sum(trace,1),30,70);
    observed = nan(6,70);
    groupMatrix = cell(6,1);
    medianGrowth = nan(6,1);
    reconstructed = zeros(30,70);
    for g = 1:6
        inGroup = groups==g;
        assert(any(inGroup(:)));
        groupMatrix{g} = reshape(trace.* ...
            reshape(double(inGroup),nSites,30,1),nSites,30*70);
        score = reshape(sum(groupMatrix{g},1),30,70);
        reconstructed = reconstructed+score;
        observed(g,:) = mean(score(any(inGroup,1) & scorable,:),1);
        medianGrowth(g) = median(growth(inGroup));
    end
    reconstructionError = max(abs(reconstructed(:)-fullScore(:)));
    assert(reconstructionError<1e-10 && all(diff(medianGrowth)>0));
    Y = observed-mean(observed(:,baselineMask),2);
    fit = fitCurves(Y,t,medianGrowth);
    assert(fit.exitflag>0 && all(isfinite(fit.summary.t50)));
    selected = true(6,1);
    if area=="IT"; selected(1)=false; end
    slope = slopeFit(medianGrowth,fit.summary.t50,selected);
    bootSlope = nan(opt.BootstrapIterations,1);
    for b = 1:opt.BootstrapIterations
        draw = randi(nSites,nSites,1);
        multiplicity = accumarray(draw,1,[nSites 1]);
        bootMean = nan(6,70);
        for g = 1:6
            counts = double(multiplicity.')*double(groups==g);
            score = reshape(double(multiplicity.')* ...
                groupMatrix{g},30,70);
            bootMean(g,:) = mean(score(counts>0 & scorable,:),1);
        end
        if any(~isfinite(bootMean(:))); continue; end
        bootMean = bootMean-mean(bootMean(:,baselineMask),2);
        try
            bootFit = fitCurves(bootMean,t,medianGrowth);
            if bootFit.exitflag>0
                bootSlope(b) = slopeFit(medianGrowth, ...
                    bootFit.summary.t50,selected);
            end
        catch
            % A nonconvergent resample contributes no slope.
        end
    end
    validBoot = bootSlope(isfinite(bootSlope));
    ci = [NaN NaN];
    if ~isempty(validBoot); ci = prctile(validBoot,[2.5 97.5]); end
    result{a} = struct('area',area,'sites',sites, ...
        'dprime',dprime,'nValidQuartets',nValidQuartets, ...
        'groupByQuartet',groups,'signByQuartet',signs, ...
        'growthMedian',medianGrowth,'curve',observed, ...
        'baselineCorrected',Y,'fit',fit, ...
        'selectedMask',selected,'selectedSlope',slope, ...
        'scorableQuartet',scorable,'bootstrapSlope',bootSlope, ...
        'slopeCI',ci,'reconstructionError', ...
        reconstructionError);
    slopeRows{a} = table(area,nSites,nnz(validSite), ...
        nnz(scorable),slope,ci(1),ci(2), ...
        nnz(isfinite(bootSlope)), ...
        'VariableNames',{'area','nRFSites','nValidDprimeSites', ...
        'nScorableQuartets','slopeMsPerCone', ...
        'slopeCILow','slopeCIHigh','nValidBootstrap'});
    fprintf('%s: %.2f [%.2f, %.2f] ms/cone\n', ...
        area,slope,ci(1),ci(2));
end

summary = vertcat(slopeRows{:});
outputDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(outputDir); mkdir(outputDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'figaro_comp_back100_attention_dprime_hextiles';
OUT = struct('result',{result},'summary',summary, ...
    'options',opt,'sourceSelectionFile',selectionFile, ...
    'sourceResponseFile',responseFile, ...
    'sourcePredictorFile',predictorFile, ...
    'sourceTrialFile',trialFile, ...
    'resultFile',fullfile(outputDir,[stem '.mat']), ...
    'slopeFile',fullfile(outputDir,[stem '_slopes.csv']), ...
    'figureFile',fullfile(figureDir,[stem '.png']));
assert(~isfile(OUT.resultFile) && ~isfile(OUT.slopeFile) && ...
    ~isfile(OUT.figureFile),'D-prime output already exists.');
h = figure('Color','w','Visible','off','Position',[80 80 1400 1100]);
layout = tiledlayout(h,3,2,'Padding','compact');
colors = [0.06 0.29 0.81;0.00 0.62 0.79; ...
    0.04 0.58 0.31;0.57 0.53 0.08; ...
    0.91 0.38 0.06;0.77 0.08 0.11];
for a = 1:3
    Z = result{a};
    ax = nexttile(layout,2*a-1);
    hold(ax,'on');
    for g = 1:6
        plot(ax,t,Z.baselineCorrected(g,:), ...
            'Color',colors(g,:),'LineWidth',1.1);
    end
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
title(layout,'Figaro CompBack100 | d-prime hextile timing');
print(h,OUT.figureFile,'-dpng','-r160');
close(h);
writetable(summary,OUT.slopeFile);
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
