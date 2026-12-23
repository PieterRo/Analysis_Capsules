function OUT = Decode_Nilson_Capsule_Attention_Dprime_By_Distance(varargin)
% Fixed signed attention-d-prime readout in six capsule distance groups.
% Preserve the saved elastic-net population/trials; change the readout only.
% Weights are estimated on these same trials and held fixed in bootstraps.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
addpath(fullfile(repoRoot,'core','metrics'));
addpath(fullfile(repoRoot,'core','snr'));
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputDir',fullfile(repoRoot,'results','NilsonCapsuleDprime'));
addParameter(p,'BootstrapUnit','site');
addParameter(p,'BootstrapIterations',300);
addParameter(p,'RandomSeed',270926);
addParameter(p,'ReplotFrom','');
parse(p,varargin{:});
opt = p.Results;
opt.BootstrapUnit = validatestring(opt.BootstrapUnit,{'site','quartet'});
assert(opt.BootstrapIterations>=0 && ...
    opt.BootstrapIterations==floor(opt.BootstrapIterations));
if ~isempty(opt.ReplotFrom)
    A = load(opt.ReplotFrom,'OUT'); OUT = A.OUT;
    if ~isfolder(opt.OutputDir); mkdir(opt.OutputDir); end
    stem = 'Nilson_capsule_attention_dprime_six_distance_bins_N';
    OUT.figureFile = fullfile(opt.OutputDir,[stem '.png']);
    makeFigure(OUT.result,OUT.timeMs,OUT.figureFile);
    return
end

lowerFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
lowerBaseFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
itFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_IT_combined_nearestCurve_ITfunctional_N.mat');
A = load(lowerFile,'OUT'); lower = A.OUT;
A = load(lowerBaseFile,'OUT'); lowerBase = A.OUT;
A = load(itFile,'OUT'); it = A.OUT;
m = matfile(fullfile(cfg.dataRoot,'Mr Nilson', ...
    'ObjAtt_lines_normMUA.mat'));
trialFile = fullfile(cfg.dataRoot,'Mr Nilson', ...
    'ObjAtt_lines_MUA_trials.mat');
M = load(trialFile,'tb','ALLMAT');
exclusions=site_session_exclusions("N");
sampleTime = double(M.tb(:).');
assert(isequal(sampleTime,-200:499));
binTime = sampleTime(1:10:end)+4.5;
baselineBins = binTime>=-150 & binTime<0;
lateBins = binTime>=300 & binTime<500;
names = {'V1','V4','IT'};
if ~isfolder(opt.OutputDir); mkdir(opt.OutputDir); end
result = cell(3,1);
rows = cell(3,1);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
for area = 1:3
    name = names{area};
    if area==3
        R = it.IT;
        D = []; %#ok<NASGU>
    else
        R = lower.(name);
        D = lowerBase.(name);
        assert(isequal(R.siteIndexGlobal,D.siteIndexGlobal) && ...
            isequal(R.trialIndex,D.trialIndex));
    end
    T = load(fullfile(cfg.matDir,['Tall_' name '_lines_N.mat']), ...
        ['Tall_' name]);
    Tall = T.(['Tall_' name]);
    nSites = numel(R.siteIndexGlobal);
    localSite = double(R.siteIndexLocal(:));
    globalSite = double(R.siteIndexGlobal(:));
    weight = zeros(nSites,1); % estimated below from RF-aligned late responses
    trial = double(R.trialIndex(:));
    quartet = double(R.quartet(:));
    label = double(R.classLabel(:));
    eligible = unique(quartet);
    nQ = numel(eligible);
    assert(numel(Tall)==384 && numel(weight)==nSites && ...
        numel(localSite)==nSites && numel(trial)==numel(quartet) && ...
        all(ismember(label,[-1 1])));
    S = load_capsules_struct_exclusion_aware( ...
        fullfile(cfg.matDir,'SNR_capsules_N_d12.mat'),"N",'cfg',cfg);
    areaRange = {1:512,513:768,769:1024};
    areaRows=areaRange{area};
    S.meanAct=S.meanAct(areaRows,:,:); S.meanSqAct=S.meanSqAct(areaRows,:,:);
    if ~isvector(S.nTrials); S.nTrials=S.nTrials(areaRows,:); end
    snr=compute_snr_per_color_sites(S,Tall,(1:numel(areaRows)).','Verbose',false);
    top = max([snr.muYellowEarly(:),snr.muYellowLate(:), ...
        snr.muPurpleEarly(:),snr.muPurpleLate(:)],[],2,'omitnan');
    responseScale = double(top(localSite)-snr.muSpont(localSite));
    validScale=isfinite(responseScale) & responseScale>0;
    fprintf('%s: %d/%d sites have a positive response scale\n',name,nnz(validScale),nSites);
    if area==3
        assert(isequal(size(R.fullDataAlignmentByQuartetSite),[96 nSites]));
    end

    distance = nan(nSites,nQ);
    siteSign = zeros(nSites,nQ);
    for k = 1:nQ
        q = eligible(k);
        members = quartetMembers(q);
        first = Tall(members(1)).T;
        x = double(first.along_GC(localSite));
        overlap = logical(first.overlap(localSite));
        valid = isfinite(x) & ~overlap;
        for j = 2:4
            other = Tall(members(j)).T;
            xOther = double(other.along_GC(localSite));
            assert(all(isfinite(xOther(valid)) & ...
                ~other.overlap(localSite(valid)) & ...
                abs(xOther(valid)-x(valid))<1e-8), ...
                '%s quartet %d changed non-overlap RF distance.', ...
                name,q);
        end
        distance(valid,k) = x(valid);
        positiveStim=unique(M.ALLMAT(trial(quartet==q & label==1),1));
        negativeStim=unique(M.ALLMAT(trial(quartet==q & label==-1),1));
        assert(numel(positiveStim)==2 && numel(negativeStim)==2);
        roles=zeros(nSites,4);
        for j=1:4
            tab=Tall(members(j)).T;
            assignment=string(tab.assignment(localSite));
            roles(:,j)=double(assignment=="target")-double(assignment=="distractor");
            roles(tab.overlap(localSite)~=0,j)=0;
        end
        isPositive=ismember(members,positiveStim);
        role=roles(:,find(isPositive,1));
        eligibleRole=abs(role)==1 & all(roles(:,isPositive)==role,2) & ...
            all(roles(:,~isPositive)==-role,2);
        valid=valid & eligibleRole & validScale;
        distance(~valid,k)=NaN;
        siteSign(valid,k)=role(valid);

    end
    valid = isfinite(distance);
    nValid = nnz(valid);
    [~,order] = sortrows([distance(valid) (1:nValid).'],[1 2]);
    group = zeros(nValid,1,'uint8');
    group(order) = uint8(floor((0:nValid-1)*6/nValid)+1);
    groupMap = zeros(nSites,nQ,'uint8');
    groupMap(valid) = group;
    groupCounts = accumarray(double(group),1,[6 1]);
    medianDistance = accumarray(double(group), ...
        distance(valid),[6 1],@median);
    assert(all(diff(medianDistance)>0));

    nTrials = numel(trial);
    nBins = numel(binTime);
    positiveRows = cell(nQ,1);
    negativeRows = cell(nQ,1);
    for k = 1:nQ
        positiveRows{k} = find(quartet==eligible(k) & label==1);
        negativeRows{k} = find(quartet==eligible(k) & label==-1);
        assert(~isempty(positiveRows{k}) && ...
            ~isempty(negativeRows{k}));
    end
    siteSign(~valid) = 0;
    rawContrast = zeros(nSites,nQ,nBins,'single');
    dprime = nan(nSites,1);
    nValidQuartets = zeros(nSites,1);
    lateSamples = sampleTime>=300 & sampleTime<500;
    for site = 1:nSites
        if ~validScale(site) || ~any(valid(site,:)); continue; end
        raw = double(squeeze(m.normMUA(globalSite(site),:,:)));
        raw = raw(trial,:);
        assert(isequal(size(raw),[nTrials 700]) && all(isfinite(raw(:))));
        y = mean(raw(:,lateSamples),2);
        binned = squeeze(mean(reshape(raw,nTrials,10,nBins),2)) / responseScale(site);
        sumT=0; sumD=0; sumSqT=0; sumSqD=0; totalWeight=0;
        for k = 1:nQ
            if ~valid(site,k); continue; end
            assert(abs(siteSign(site,k))==1);
            goodTrial=~ismember(M.ALLMAT(trial,11), ...
                exclusions.day(exclusions.siteGlobal==globalSite(site)));
            positive=positiveRows{k}(goodTrial(positiveRows{k}));
            negative=negativeRows{k}(goodTrial(negativeRows{k}));
            if isempty(positive) || isempty(negative); continue; end
            if siteSign(site,k)==1
                target = positive; distractor = negative;
            else
                target = negative; distractor = positive;
            end
            yt=y(target); yd=y(distractor); w=min(numel(yt),numel(yd));
            sumT=sumT+w*mean(yt); sumD=sumD+w*mean(yd);
            sumSqT=sumSqT+w*mean(yt.^2); sumSqD=sumSqD+w*mean(yd.^2);
            totalWeight=totalWeight+w; nValidQuartets(site)=nValidQuartets(site)+1;
            delta=mean(binned(positive,:),1)-mean(binned(negative,:),1);
            assert(abs(mean(delta(lateBins)) - ...
                (mean(y(positive))-mean(y(negative)))/responseScale(site))<1e-7);
            rawContrast(site,k,:)=single(delta);
        end
        if nValidQuartets(site)>=5 && totalWeight>0
            muT=sumT/totalWeight; muD=sumD/totalWeight;
            varT=max(0,sumSqT/totalWeight-muT^2); varD=max(0,sumSqD/totalWeight-muD^2);
            pooledSD=sqrt((varT+varD)/2);
            if pooledSD>0; dprime(site)=(muT-muD)/pooledSD; end
        end
        if mod(site,20)==0 || site==nSites
            fprintf('%s: read %d/%d sites\n',name,site,nSites);
        end
    end
    weight=dprime; weight(~isfinite(weight))=0;
    fullDenominator=sum(abs(weight).*double(valid),1);
    scorableQuartet=fullDenominator>0;
    assert(any(scorableQuartet)); fullDenominator(~scorableQuartet)=1;
    contribution=double(rawContrast).*reshape(weight,[],1,1).* ...
        reshape(siteSign,nSites,nQ,1)./reshape(fullDenominator,1,nQ,1);
    fullScore=reshape(sum(contribution,1),nQ,nBins);
    assert(all(isfinite(contribution(:))));

    qGroup = nan(nQ,6,nBins);
    candidateSites = zeros(nQ,6);
    weightedSites = zeros(nQ,6);
    for k = 1:nQ
        for g = 1:6
            keep = groupMap(:,k)==g;
            candidateSites(k,g) = nnz(keep);
            weightedSites(k,g) = nnz(keep & ...
                abs(weight.*siteSign(:,k))>1e-8);
            if ~any(keep); continue; end
            qGroup(k,g,:) = sum(double( ...
                contribution(keep,k,:)),1);
        end
    end
    reconstructed=reshape(sum(qGroup,2,'omitnan'),nQ,nBins);
    decoderCheck=max(abs(reconstructed(:)-fullScore(:)));
    assert(decoderCheck<1e-10,'Six groups do not reconstruct the full readout.');
    assert(max(groupCounts)-min(groupCounts)<=1 && sum(groupCounts)==nValid);
    curve = reshape(mean(qGroup(scorableQuartet,:,:),1,'omitnan'),6,nBins);
    curve = curve-mean(curve(:,baselineBins),2);
    fit = fitGroups(curve,binTime,medianDistance);
    assert(fit.exitflag>0 && ...
        all(isfinite(fit.summary.t50)));
    line = fitSlope(medianDistance,fit.summary.t50);

    bootT50 = nan(opt.BootstrapIterations,6);
    bootSlope = nan(opt.BootstrapIterations,1);
    bootSlopeWithoutFirst = nan(opt.BootstrapIterations,1);
    retained = 1:6; if area==3; retained=2:6; end
    withoutFirst = fitSlope(medianDistance(retained),fit.summary.t50(retained));
    bootstrapPool=find(any(groupMap>0,2));
    for b = 1:opt.BootstrapIterations
        if strcmp(opt.BootstrapUnit,'quartet')
            draw = randi(nQ,nQ,1);
            draw = draw(scorableQuartet(draw));
            bootCurve = reshape(mean(qGroup(draw,:,:),1,'omitnan'),6,nBins);
        else
            draw = bootstrapPool(randi(numel(bootstrapPool),numel(bootstrapPool),1));
            multiplicity = accumarray(draw,1,[nSites 1]);
            bootGroup = nan(nQ,6,nBins);
            for g = 1:6
                keep=groupMap==g;
                score=reshape(sum(contribution.*reshape( ...
                    double(keep).*multiplicity,nSites,nQ,1),1),nQ,nBins);
                hasSite=any(keep & multiplicity>0,1).' & scorableQuartet(:);
                bootGroup(hasSite,g,:)=reshape(score(hasSite,:),[],1,nBins);
            end
            bootCurve=reshape(mean(bootGroup,1,'omitnan'),6,nBins);
        end
        bootCurve = bootCurve-mean( ...
            bootCurve(:,baselineBins),2);
        try
            bootFit = fitGroups(bootCurve,binTime,medianDistance);
            if bootFit.exitflag>0 && ...
                    all(isfinite(bootFit.summary.t50))
                bootT50(b,:) = bootFit.summary.t50(:).';
                bootLine = fitSlope(medianDistance, ...
                    bootFit.summary.t50);
                bootSlope(b) = bootLine.slope;
                bootLineWithoutFirst=fitSlope(medianDistance(retained),bootFit.summary.t50(retained));
                bootSlopeWithoutFirst(b)=bootLineWithoutFirst.slope;
            end
        catch
            % A nonconvergent resample contributes no timing estimate.
        end
    end
    t50CI = nan(6,2);
    for g = 1:6
        values = bootT50(isfinite(bootT50(:,g)),g);
        if ~isempty(values)
            t50CI(g,:) = prctile(values,[2.5 97.5]);
        end
    end
    validSlope = bootSlope(isfinite(bootSlope));
    slopeCI = [NaN NaN];
    if ~isempty(validSlope)
        slopeCI = prctile(validSlope,[2.5 97.5]);
    end
    withoutFirstCI=prctile(bootSlopeWithoutFirst(isfinite(bootSlopeWithoutFirst)),[2.5 97.5]);
    result{area} = struct('area',string(name), ...
        'eligibleQuartets',eligible,'medianDistance',medianDistance, ...
        'groupSiteQuartetCounts',groupCounts, ...
        'groupBySiteQuartet',groupMap, ...
        'candidateSitesByQuartet',candidateSites, ...
        'weightedSitesByQuartet',weightedSites, ...
        'quartetDifference',qGroup,'curve',curve,'fit',fit, ...
        'line',line,'t50CI',t50CI,'slopeCI',slopeCI, ...
        'bootstrapSlope',bootSlope, ...
        'decoderReconstructionError',decoderCheck, ...
        'globalSite',globalSite,'localSite',localSite,'trialIndex',trial, ...
        'dprime',dprime,'nValidQuartets',nValidQuartets, ...
        'responseScale',responseScale,'fullDenominator',fullDenominator, ...
        'siteSign',siteSign,'contribution',contribution,'sessionExclusions',exclusions, ...
        'scorableQuartet',scorableQuartet,'bootstrapT50',bootT50,'bootstrapSitePool',bootstrapPool, ...
        'withoutFirstIT',withoutFirst,'withoutFirstITCI',withoutFirstCI);
    rows{area} = table(string(name),nQ,nSites,nnz(isfinite(dprime)),nValid, ...
        line.slope,slopeCI(1),slopeCI(2),line.rSquared, ...
        fit.sharedTau,fit.sharedTau<=fit.options.minTau+1e-6, ...
        nnz(isfinite(bootSlope)),decoderCheck, ...
        withoutFirst.slope,withoutFirstCI(1),withoutFirstCI(2), ...
        'VariableNames',{'area','nQuartets','nSourceSites','nValidDprimeSites', ...
        'nEligibleSiteQuartets','slopeMsPerWidth','slopeCILow','slopeCIHigh', ...
        'timingRegressionRSquared','sharedTauMs','tauAtLowerBound', ...
        'nValidBootstrap','decoderReconstructionError', ...
        'slopeITWithoutFirst','slopeITWithoutFirstCILow','slopeITWithoutFirstCIHigh'});
    fprintf('%s: slope %.2f [%.2f %.2f] ms/width; tau %.2f ms\n', ...
        name,line.slope,slopeCI(1),slopeCI(2),fit.sharedTau);
    save(fullfile(opt.OutputDir,['checkpoint_' name '.mat']), ...
        'result','rows','opt','-v7.3');

end

summary = vertcat(rows{:});
if ~isfolder(opt.OutputDir); mkdir(opt.OutputDir); end
stem = 'Nilson_capsule_attention_dprime_six_distance_bins_N';
figureFile = fullfile(opt.OutputDir,[stem '.png']);
summaryFile = fullfile(opt.OutputDir,[stem '.csv']);
resultFile = fullfile(opt.OutputDir,[stem '.mat']);
makeFigure(result,binTime,figureFile);
OUT = struct('result',{result},'summary',summary, ...
    'timeMs',binTime,'options',opt, ...
    'sourceDecoderFiles',{{lowerFile,itFile}}, ...
    'sourceBaseFile',lowerBaseFile, ...
    'resultFile',resultFile,'summaryFile',summaryFile, ...
    'figureFile',figureFile, ...
    'description',['Fixed signed 300-500 ms attention-d-prime weights ' ...
    'from RF-eligible quartets, requiring at least five quartets per site. ' ...
    'Saved Nilson elastic-net site/trial selection retained; distance-eligible ' ...
    'RF target/distractor quartets and registered session exclusions applied. Responses ' ...
    'scaled by best early/late color response above spontaneous baseline; ' ...
    'sites without a finite positive scale are ineligible for the distance groups. ' ...
    'Six equal-count non-overlap cue-to-RF along-capsule/width groups, ' ...
    'group medians as regression x. Full quartet sum(abs(d-prime)) ' ...
    'denominator retained in every group; equal quartet averaging. ' ...
    'Sigmoid fit 80-450 ms on unsmoothed 10 ms bins. Ordinary regression ' ...
    'uses all six groups; IT groups 2-6 reported only as sensitivity. ' ...
    'Site/quartet bootstrap holds full-data weights and denominators fixed; ' ...
    'weights are estimated on the same trials used to evaluate timing.']);

writetable(summary,summaryFile);
save(resultFile,'OUT','-v7.3');
disp(summary);
end

function members = quartetMembers(q)
block = floor((q-1)/2);
if mod(q,2)==1
    offset = [1 2 5 6];
else
    offset = [3 4 7 8];
end
members = 8*block+offset;
end

function fit = fitGroups(Y,t,x)
G = struct('groupMeanSigned',Y, ...
    'timeWindows',[t(:) t(:)], ...
    'groupSummary',table((1:6).',x(:),x(:), ...
    'VariableNames',{'groupIdx','alongMin','alongMax'}));
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',80,'fitEndMs',450, ...
    'smoothW',1,'plotMode','none', ...
    'useT50SEWeightedRegression',false,'verbose',false);
end

function line = fitSlope(x,y)
x = double(x(:)); y = double(y(:));
X = [ones(numel(x),1) x];
beta = X\y;
residual = y-X*beta;
total = sum((y-mean(y)).^2);
line = struct('intercept',beta(1),'slope',beta(2), ...
    'rSquared',1-sum(residual.^2)/max(total,eps));
end

function makeFigure(result,t,figureFile)
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1900 1360]);
layout = tiledlayout(h,3,2,'Padding','compact', ...
    'TileSpacing','compact');
colors = [0.07 0.35 0.82; ...
          0.00 0.60 0.73; ...
          0.04 0.57 0.31; ...
          0.48 0.62 0.07; ...
          0.67 0.48 0.02; ...
          0.79 0.12 0.10];
for a = 1:3
    Z = result{a};
    ax = nexttile(layout,2*a-1);
    hold(ax,'on');
    fitMax = max(Z.fit.yFit(:,t>=0 & t<=500),[],2);
    for g = 1:6
        observed = movmean(Z.curve(g,:)/fitMax(g), ...
            5,2,'omitnan');
        plot(ax,t,observed,'Color', ...
            0.78*colors(g,:)+0.22*[1 1 1], ...
            'LineWidth',1.2,'HandleVisibility','off');
        plot(ax,t,Z.fit.yFit(g,:)/fitMax(g), ...
            'Color',colors(g,:),'LineWidth',2, ...
            'DisplayName',sprintf('Group %d',g));
    end
    xline(ax,0,':','HandleVisibility','off');
    xlim(ax,[0 500]); ylim(ax,[-0.12 1.2]);
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,'Fit normalized to max = 1');
    weightedQuartets = sum(Z.weightedSitesByQuartet>0,1);
    title(ax,sprintf('%s | %d total quartets | quartets with weighted sites %s', ...
        Z.area,numel(Z.eligibleQuartets), ...
        mat2str(weightedQuartets)), ...
        'FontWeight','bold');
    if a==1; legend(ax,'Location','southeast'); end
    ax = nexttile(layout,2*a);
    hold(ax,'on');
    for g = 1:6
        x = Z.medianDistance(g);
        y = Z.fit.summary.t50(g);
        ci = Z.t50CI(g,:);
        if all(isfinite(ci))
            errorbar(ax,x,y,max(y-ci(1),0),max(ci(2)-y,0), ...
                'o','Color',colors(g,:), ...
                'MarkerFaceColor',colors(g,:), ...
                'MarkerSize',7,'CapSize',0);
        else
            plot(ax,x,y,'o','Color',colors(g,:), ...
                'MarkerFaceColor',colors(g,:),'MarkerSize',7);
        end
    end
    xx = linspace(min(Z.medianDistance), ...
        max(Z.medianDistance),100);
    plot(ax,xx,Z.line.intercept+Z.line.slope*xx, ...
        'k--','LineWidth',1.5);
    grid(ax,'on'); box(ax,'off');
    ylabel(ax,'Fitted t_{50} (ms)');
    title(ax,sprintf('%s | slope %+.2f [%.2f, %.2f] ms/width', ...
        Z.area,Z.line.slope,Z.slopeCI(1),Z.slopeCI(2)), ...
        'FontWeight','bold');
    if a==3
        xlabel(ax,'Cue-to-RF along-capsule distance / width');
    end
end
title(layout,['Nilson capsules | fixed attention d-prime weights | ' ...
    'six pooled distance groups | overlap excluded'], ...
    'FontWeight','bold');
print(h,figureFile,'-dpng','-r180');
close(h);
end
