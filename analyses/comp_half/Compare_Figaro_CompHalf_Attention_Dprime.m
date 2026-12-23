function OUT = Compare_Figaro_CompHalf_Attention_Dprime(varargin)
% Capsule-style fixed attention-d-prime readout for Figaro CompHalf.
% All four animals contribute; this does not alter the elastic-net decoder.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputDir',fullfile(cfg.resultsRoot,'FigaroDecoderCrossover'));
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'QuartetSubset','all');
addParameter(p,'SNRThreshold',0.5);
addParameter(p,'MinQuartetsPerSite',5);
addParameter(p,'SaveOutputs',true);
parse(p,varargin{:});
opt = p.Results;
quartetSubset = lower(string(opt.QuartetSubset));
assert(opt.SNRThreshold==0.5 && opt.MinQuartetsPerSite>=1 && ...
    ismember(quartetSubset,["all" "intact"]));

root = fullfile(char(opt.InputRoot),'metadata');
selectionFile = fullfile(root, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
predictorFile = fullfile(root, ...
    'figaro_comp_half_growth_cone_predictors_provisional.mat');
responseFile = fullfile(root,'figaro_comp_half_responses_3window_raw.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
assert(all(cellfun(@isfile,{selectionFile,predictorFile, ...
    responseFile,trialFile})));
A=load(selectionFile,'OUT'); selectionResult=A.OUT; S=selectionResult.siteTable;
assert(isequal(S.area,figaro_comp_half_area_map()), ...
    'Rebuild Figaro CompHalf visual responsiveness with the native channel map.');
excludeSites=analysis_excluded_sites('F');
A=load(predictorFile,'OUT'); P=A.OUT;
A=load(responseFile,'CACHE'); C=A.CACHE;
m=matfile(trialFile);
readRaw=make_figaro_comp_half_raw_reader(m);
info=double(m.ALLMAT);
tb=double(m.tb(1,:));
[nAllSites,nAllTrials,nTimes]=size(m,'ALLMUA');
assert(nAllSites==1024 && nAllTrials==size(info,1) && ...
    nTimes==numel(tb) && isequal(size(P.objectCode),[1024 57]) && ...
    isequal(size(C.meanAct),[1024 228 3]) && ...
    all(info(:,10)==1) && isequal(double(S.site),(1:1024).'));
stimulus=info(:,1);
quartet=ceil(stimulus/4);
label=info(:,4)==2;
assert(all(quartet>=1 & quartet<=57) && ...
    all(ismember(unique(label),[false true])));
selectedQuartets=(1:57).';
if quartetSubset=="intact"
    selectedQuartets=selectedQuartets( ...
        selectionResult.quartetType(selectedQuartets)==1);
    assert(numel(selectedQuartets)==30, ...
        'The expected 30 intact Figaro quartets have changed.');
end
nQuartets=numel(selectedQuartets);
includedTrials=ismember(quartet,selectedQuartets);
stimulusIDs=reshape(4*(selectedQuartets-1)+(1:4),[],1);
lateSamples=find(tb>=300 & tb<500);
assert(numel(lateSamples)==200);

OUT=struct('description', ...
    ['Capsule-style site attention d-prime applied to the selected ' ...
     'Figaro CompHalf animals. Trial moments are pooled across matched T/D ' ...
     'conditions within each quartet, then across quartets with equal ' ...
     'T/D effective trial counts. Scores use quartet-centered response ' ...
     'divided by each site''s maximal early/late stimulus response ' ...
     'above baseline; fixed RF sign; and sum(abs(d-prime)) over ' ...
     'available sites. No fitted multivariate weights.'], ...
    'siteSelection', ...
    ['V1/V4 best-eight SNR > 0.5; IT best-quartet SNR > 0.5; ' ...
     'all sites require an in-bounds single-animal RF and at least ' ...
     'five valid quartets. Unlocalized IT sites cannot have an RF ' ...
     'target/distractor sign and are not scored.'], ...
    'sourceSelectionFile',selectionFile, ...
    'sourcePredictorFile',predictorFile, ...
    'sourceResponseFile',responseFile, ...
    'sourceTrialFile',trialFile, ...
    'bitmapValidated',false, ...
    'responseWindow',[300 500], ...
    'nIncludedTrials',nnz(includedTrials), ...
    'eligibleQuartets',selectedQuartets, ...
    'quartetSubset',char(quartetSubset), ...
    'minQuartetsPerSite',opt.MinQuartetsPerSite);
areas={'V1','V4','IT'};
for a=1:3
    name=areas{a};
    if strcmp(name,'IT'); visualScore=S.itQuartetMax;
    else; visualScore=S.maxEight; end
    choose=S.area==string(name) & S.hasInBoundsRF & ...
        visualScore>opt.SNRThreshold & ...
        isfinite(S.muSpont) & isfinite(S.sdSpont) & S.sdSpont>0 & ...
        ~ismember(S.site,excludeSites);
    if strcmp(name,'IT')
        choose=choose & any(isfinite(P.growthCone),2);
    end
    sites=double(S.site(choose));
    assert(~isempty(sites),'No %s sites selected.',name);
    nSites=numel(sites);
    signByQuartet=zeros(nSites,nQuartets);
    for k=1:nQuartets
        q=selectedQuartets(k);
        first=4*(q-1)+1;
        type=1+info(find(stimulus==first,1),9);
        primary=2*type-2+info(find(stimulus==first,1),5);
        obj=double(P.objectCode(sites,q));
        signByQuartet(obj==primary,k)=1;
        signByQuartet(obj>0 & obj~=primary,k)=-1;
    end
    responseScale=max(double(C.meanAct(sites,stimulusIDs,2:3)),[],[2 3], ...
        'omitnan')-S.muSpont(sites);
    responseScale=reshape(responseScale,nSites,1);
    responseScale(responseScale<=0 | ~isfinite(responseScale))=NaN;
    late=zeros(nAllTrials,nSites,'single');
    dprime=nan(nSites,1);
    nValidQuartets=zeros(nSites,1);
    effectiveTrials=zeros(nSites,1);
    for i=1:nSites
        raw=readRaw(sites(i));
        assert(isequal(size(raw),[nAllTrials nTimes]));
        y=mean(raw(:,lateSamples),2,'omitnan');
        late(:,i)=single((y-S.muSpont(sites(i)))/responseScale(i));
        sumT=0; sumD=0; sumSqT=0; sumSqD=0; totalWeight=0;
        for k=1:nQuartets
            q=selectedQuartets(k);
            sgn=signByQuartet(i,k);
            if sgn==0; continue; end
            rows=quartet==q & isfinite(y);
            target=rows & ((label & sgn==1) | (~label & sgn==-1));
            distractor=rows & ~target;
            distractor=distractor & rows;
            nT=nnz(target); nD=nnz(distractor);
            if nT==0 || nD==0; continue; end
            w=min(nT,nD);
            sumT=sumT+w*mean(y(target));
            sumD=sumD+w*mean(y(distractor));
            sumSqT=sumSqT+w*mean(y(target).^2);
            sumSqD=sumSqD+w*mean(y(distractor).^2);
            totalWeight=totalWeight+w;
            nValidQuartets(i)=nValidQuartets(i)+1;
        end
        effectiveTrials(i)=totalWeight;
        if nValidQuartets(i)>=opt.MinQuartetsPerSite && ...
                totalWeight>0
            muT=sumT/totalWeight; muD=sumD/totalWeight;
            varT=max(0,sumSqT/totalWeight-muT^2);
            varD=max(0,sumSqD/totalWeight-muD^2);
            pooledSD=sqrt((varT+varD)/2);
            if pooledSD>0
                dprime(i)=(muT-muD)/pooledSD;
            end
        end
        if i==1 || mod(i,40)==0 || i==nSites
            fprintf('CompHalf d-prime %s site %d/%d\n',name,i,nSites);
        end
    end
    validSite=isfinite(dprime) & isfinite(responseScale);
    means=zeros(57,nSites);
    for q=selectedQuartets(:).'
        means(q,:)=mean(late(quartet==q,:),1);
    end
    centered=double(late);
    centered(includedTrials,:)=centered(includedTrials,:)- ...
        means(quartet(includedTrials),:);
    score=nan(nAllTrials,1);
    nSitesUsed=zeros(nAllTrials,1);
    for k=1:nQuartets
        q=selectedQuartets(k);
        rows=find(quartet==q);
        keep=validSite & signByQuartet(:,k)~=0;
        weight=dprime(keep).*signByQuartet(keep,k);
        values=centered(rows,keep);
        available=isfinite(values);
        values(~available)=0;
        denominator=available*abs(weight);
        numerator=values*weight;
        good=denominator>0;
        score(rows(good))=numerator(good)./denominator(good);
        nSitesUsed(rows)=sum(available,2);
    end
    scored=isfinite(score);
    D=struct('region',name,'sites',sites, ...
        'signByQuartet',signByQuartet,'dprime',dprime, ...
        'validSite',validSite,'nValidQuartets',nValidQuartets, ...
        'effectiveMatchedTrials',effectiveTrials, ...
        'baseline',S.muSpont(sites),'responseScale',responseScale, ...
        'nSelected',nSites,'nValid',nnz(validSite), ...
        'nScored',nnz(scored),'nTrials',nnz(includedTrials), ...
        'nSitesUsed',nSitesUsed, ...
        'trialScore',score,'trialLabel',label, ...
        'accuracyInSample',mean((score(scored)>0)==label(scored)));
    OUT.(name)=D;
    fprintf('%s: selected %d, valid %d, scored %d/%d, in-sample %.1f%%\n', ...
        name,D.nSelected,D.nValid,D.nScored,D.nTrials, ...
        100*D.accuracyInSample);
end
if quartetSubset=="intact"
    stem='figaro_comp_half_intact_attention_dprime_snr0p5';
else
    stem='figaro_comp_half_four_animal_attention_dprime_snr0p5';
end
OUT.resultFile=fullfile(char(opt.OutputDir),[stem '.mat']);
OUT.figureFile=fullfile(char(opt.OutputDir),[stem '.png']);
if opt.SaveOutputs
    if ~isfolder(char(opt.OutputDir)); mkdir(char(opt.OutputDir)); end
    assert(~isfile(OUT.resultFile) && ~isfile(OUT.figureFile), ...
        'Crossover output exists; refusing to overwrite it.');
    save(OUT.resultFile,'OUT','-v7.3');
    plotSummary(OUT,areas);
end
end

function plotSummary(OUT,areas)
h=figure('Color','w','Visible','off','Position',[100 100 1150 420]);
t=tiledlayout(h,1,3,'Padding','compact');
for a=1:3
    D=OUT.(areas{a});
    ax=nexttile(t,a);
    histogram(ax,D.trialScore(~D.trialLabel),30, ...
        'FaceColor',[.85 .35 .30]); hold(ax,'on');
    histogram(ax,D.trialScore(D.trialLabel),30, ...
        'FaceColor',[.20 .48 .75]);
    xline(ax,0,'k:'); grid(ax,'on');
    title(ax,sprintf('%s | %d RF sites | %.1f%%', ...
        areas{a},D.nValid,100*D.accuracyInSample));
    xlabel(ax,'D-prime decision score'); ylabel(ax,'Trials');
    legend(ax,{'D','T'},'Location','best');
end
title(t,sprintf('Figaro CompHalf | %s quartets | fixed attention d-prime | in-sample', ...
    OUT.quartetSubset));
print(h,OUT.figureFile,'-dpng','-r180'); close(h);
end
