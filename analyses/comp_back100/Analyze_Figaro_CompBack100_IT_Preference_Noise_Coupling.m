function OUT = Analyze_Figaro_CompBack100_IT_Preference_Noise_Coupling(varargin)
% Exploratory Figaro analogue of the Nilson site-pair noise analysis.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
root = fullfile(cfg.resultsRoot,'FigaroCompBack100');
addParameter(p,'InputRoot',root);
addParameter(p,'OutputRoot',root);
addParameter(p,'PreferenceFile',fullfile(root,'metadata', ...
    'figaro_it_attended_animal_block_baseline_sites.csv'));
addParameter(p,'BootstrapSamples',2000);
addParameter(p,'RandomSeed',241002);
parse(p,varargin{:});
opt = p.Results;
selectionFile = fullfile(char(opt.InputRoot),'metadata', ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
responseFile = fullfile(char(opt.InputRoot),'metadata', ...
    'figaro_comp_back100_responses_3window_raw.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
assert(all(cellfun(@isfile,{selectionFile,responseFile, ...
    char(opt.PreferenceFile),trialFile})),'A Figaro input is missing.');
S = load(selectionFile,'OUT'); S = S.OUT;
C = load(responseFile,'CACHE'); C = C.CACHE;
P = readtable(char(opt.PreferenceFile));
assert(S.threshold==0.5 && isequal(size(S.visibleClass),[1024 120]) && ...
    isequal(size(C.meanAct),[1024 120 3]), ...
    'Figaro selection or response cache differs from the reviewed run.');
pref = P.p_quartet_signflip<0.05;
itSites = double(P.site(pref));
itPreference = repmat("crocodile",numel(itSites),1);
itPreference(P.monkey_minus_crocodile_sd(pref)>0) = "monkey";
assert(numel(itSites)==15 && nnz(itPreference=="monkey")==2 && ...
    nnz(itPreference=="crocodile")==13 && ...
    ~any(P.q_BH_FDR<0.05), ...
    'The nominal Figaro IT preference cohort changed.');
include = logical(S.siteTable.included) & ...
    ~ismember(S.siteTable.site,analysis_excluded_sites('F'));
selected = include & ...
    logical(S.siteTable.hasInBoundsRF);
lowerSites = find(selected(1:768));
allSites = find(include);
assert(all(ismember(itSites,allSites)));
objectOnly = zeros(1024,30,'uint8');
for q = 1:30
    ids = 4*(q-1)+(1:4);
    objectOnly(all(S.visibleClass(:,ids)==1,2),q) = 1;
    objectOnly(all(S.visibleClass(:,ids)==2,2),q) = 2;
end

m = matfile(trialFile);
info = double(m.ALLMAT);
tb = double(m.tb(1,:));
[nChannels,nTrials,nTimes] = size(m,'ALLMUA');
assert(nChannels==1024 && nTrials==2880 && nTimes==700 && ...
    isequal(tb,-200:499) && all(info(:,9)==1) && ...
    all(ismember(info(:,10),[6 7])) && ...
    all(accumarray(info(:,1),1,[120 1])==24), ...
    'The Figaro trial layout changed.');
stimulus = info(:,1);
quartet = ceil(stimulus/4);
block = info(:,10);
frontClass = info(:,5);
swap = info(:,4)==1;
frontClass(swap) = 3-frontClass(swap);
assert(all(ismember(frontClass,[1 2])));
windowSamples = find(tb>=300 & tb<500);
assert(numel(windowSamples)==200);

outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
cacheFile = fullfile(metadataDir, ...
    'figaro_comp_back100_selected_site_trial_response_300_500ms.mat');
if isfile(cacheFile)
    A = load(cacheFile,'siteResponse','sites','sourceTrialFile');
    [~,sourceName,sourceExt] = fileparts(A.sourceTrialFile);
    [~,trialName,trialExt] = fileparts(trialFile);
    assert(isequal(A.sites,allSites) && ...
        strcmp([sourceName sourceExt],[trialName trialExt]), ...
        'Trial-response cache changed.');
    siteResponse = A.siteResponse;
else
    siteResponse = nan(nTrials,numel(allSites),'single');
    for k = 1:numel(allSites)
        raw = double(m.ALLMUA(allSites(k),1:nTrials,windowSamples));
        siteResponse(:,k) = single(mean(reshape(raw,nTrials,[]),2,'omitnan'));
        if mod(k,25)==0 || k==numel(allSites)
            fprintf('Figaro site responses: %d/%d\n',k,numel(allSites));
        end
    end
    sites = allSites; sourceTrialFile = trialFile;
    save(cacheFile,'siteResponse','sites','sourceTrialFile','-v7.3');
end
assert(isequal(size(siteResponse),[nTrials numel(allSites)]) && ...
    all(isfinite(siteResponse(:))),'Nonfinite selected trial response.');
residual = double(siteResponse);
for s = 1:120
    for b = [6 7]
        rows = stimulus==s & block==b;
        assert(nnz(rows)>=2,'Stimulus/block has fewer than two trials.');
        residual(rows,:) = residual(rows,:)-mean(residual(rows,:),1);
    end
end

% Match the prior Figaro paired-quartet attention test for lower-area sites.
attentionSignificant = false(1024,1);
for site = lowerSites(:).'
    difference = nan(30,1);
    for q = 1:30
        animal = objectOnly(site,q);
        if animal==0; continue; end
        ids = 4*(q-1)+(1:4);
        primary = info(find(stimulus==ids(1),1),5);
        first = mean(C.meanAct(site,ids(1:2),3));
        second = mean(C.meanAct(site,ids(3:4),3));
        if animal==primary
            difference(q) = second-first;
        else
            difference(q) = first-second;
        end
    end
    values = difference(isfinite(difference));
    if numel(values)<3; continue; end
    [~,pValue] = ttest(values);
    attentionSignificant(site) = pValue<0.05;
end

areaNames = ["V1" "V4"];
pairRows = cell(2,1);
summaryRows = cell(6,1);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
for a = 1:2
    areaSites = lowerSites(lowerSites<=512);
    if a==2; areaSites = lowerSites(lowerSites>512); end
    nLower = numel(areaSites);
    nIT = numel(itSites);
    z = nan(nLower,nIT,2,2); % lower site, IT site, match, RF attended.
    nTrialsCell = zeros(nLower,nIT,2,2);
    nQuartetsCell = zeros(nLower,nIT,2,2);
    pairLower = repelem(areaSites,nIT);
    pairIT = repmat(itSites,nLower,1);
    pairPreference = repmat(itPreference,nLower,1);
    for i = 1:nLower
        lowerSite = areaSites(i);
        x = residual(:,allSites==lowerSite);
        class = double(objectOnly(lowerSite,quartet)).';
        for j = 1:nIT
            y = residual(:,allSites==itSites(j));
            for match = 1:2
                rfClass = 2;
                if (match==1 && itPreference(j)=="crocodile") || ...
                        (match==2 && itPreference(j)=="monkey")
                    rfClass = 1;
                end
                for attended = 0:1
                    rows = class==rfClass & ...
                        (frontClass==rfClass)==attended;
                    nTrialsCell(i,j,match,attended+1) = nnz(rows);
                    nQuartetsCell(i,j,match,attended+1) = ...
                        numel(unique(quartet(rows)));
                    if nnz(rows)>=20 && ...
                            nQuartetsCell(i,j,match,attended+1)>=3
                        r = corr(x(rows),y(rows));
                        if isfinite(r)
                            z(i,j,match,attended+1) = ...
                                atanh(max(-1+eps,min(1-eps,r)));
                        end
                    end
                end
            end
        end
    end
    pairRows{a} = table(repmat(areaNames(a),nLower*nIT,1), ...
        pairLower,pairIT,pairPreference, ...
        reshape(z(:,:,1,1).',[],1),reshape(z(:,:,1,2).',[],1), ...
        reshape(z(:,:,2,1).',[],1),reshape(z(:,:,2,2).',[],1), ...
        'VariableNames',{'area','lowerSite','itSite','itPreference', ...
        'zMatchDistractor','zMatchTarget','zOtherDistractor','zOtherTarget'});
    target = z(:,:,1,2)-z(:,:,2,2);
    distractor = z(:,:,1,1)-z(:,:,2,1);
    both = isfinite(target) & isfinite(distractor);
    target(~both) = NaN;
    distractor(~both) = NaN;
    groups = {1:nLower,find(attentionSignificant(areaSites)), ...
        find(~attentionSignificant(areaSites))};
    names = ["all" "attention+" "other"];
    for g = 1:3
        rows = groups{g};
        values = cat(3,target(rows,:),distractor(rows,:));
        observed = nan(1,2);
        ci = nan(2,2);
        for k = 1:2
            v = values(:,:,k);
            observed(k) = mean(v(isfinite(v)));
            boot = nan(opt.BootstrapSamples,1);
            for b = 1:opt.BootstrapSamples
                sample = v(randi(numel(rows),numel(rows),1), ...
                    randi(nIT,nIT,1));
                sample = sample(isfinite(sample));
                if ~isempty(sample); boot(b) = mean(sample); end
            end
            ci(:,k) = prctile(boot,[2.5 97.5]);
        end
        summaryRows{3*(a-1)+g} = table(areaNames(a),names(g), ...
            numel(rows),nIT,nnz(isfinite(values(:,:,1))), ...
            observed(1),ci(1,1),ci(2,1), ...
            observed(2),ci(1,2),ci(2,2), ...
            'VariableNames',{'area','siteGroup','nLowerSites','nITSites', ...
            'nPairsWithAllFour','targetDifferenceZ','targetCiLow', ...
            'targetCiHigh','distractorDifferenceZ', ...
            'distractorCiLow','distractorCiHigh'});
    end
end
summary = vertcat(summaryRows{:});
pairTable = vertcat(pairRows{:});
stem = 'figaro_comp_back100_IT_preference_sitepair_noise_300_500ms_nominal';
summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
pairFile = fullfile(metadataDir,[stem '_pairs.csv']);
writetable(summary,summaryFile);
writetable(pairTable,pairFile);
figureFile = fullfile(figureDir,[stem '_bars.png']);
drawBars(summary,figureFile);
OUT = struct('summary',summary,'pairTable',pairTable, ...
    'nITSites',numel(itSites),'nMonkeyPreferred', ...
    nnz(itPreference=="monkey"),'nCrocodilePreferred', ...
    nnz(itPreference=="crocodile"), ...
    'attentionSignificant',attentionSignificant, ...
    'trialResponseCache',cacheFile,'summaryFile',summaryFile, ...
    'pairFile',pairFile,'figureFile',figureFile,'options',opt, ...
    'caveat',['Nominal p<0.05 IT preferences; none survive FDR. ' ...
    'IT preference and coupling use the same trials. RF geometry ' ...
    'was inferred from logs and requires bitmap-level confirmation.']);
save(fullfile(metadataDir,[stem '.mat']),'OUT','-v7.3');
disp(summary);
end

function drawBars(S,figureFile)
h = figure('Color','w','Visible','off','Position',[60 60 1450 680]);
layout = tiledlayout(h,1,2,'Padding','compact','TileSpacing','compact');
for a = 1:2
    rows = 3*(a-1)+(1:3);
    values = [S.targetDifferenceZ(rows) S.distractorDifferenceZ(rows)];
    low = [S.targetCiLow(rows) S.distractorCiLow(rows)];
    high = [S.targetCiHigh(rows) S.distractorCiHigh(rows)];
    ax = nexttile(layout,a);
    bars = bar(ax,1:3,values,'grouped','BarWidth',0.7);
    bars(1).FaceColor = [0.76 0.24 0.20];
    bars(2).FaceColor = [0.24 0.46 0.67];
    hold(ax,'on');
    for k = 1:2
        errorbar(ax,bars(k).XEndPoints,values(:,k), ...
            values(:,k)-low(:,k),high(:,k)-values(:,k), ...
            'k.','LineWidth',1.3,'CapSize',8,'HandleVisibility','off');
    end
    yline(ax,0,':','HandleVisibility','off');
    ylim(ax,[-0.06 0.08]);
    xticks(ax,1:3);
    xticklabels(ax,{sprintf('All (%d pairs)',S.nPairsWithAllFour(rows(1))), ...
        sprintf('Attention+ (%d sites)',S.nLowerSites(rows(2))), ...
        sprintf('Other (%d sites)',S.nLowerSites(rows(3)))});
    ylabel(ax,'Preferred - other animal (Fisher z)');
    title(ax,sprintf('%s-IT',S.area(rows(1))));
    grid(ax,'on'); box(ax,'off');
    if a==1
        legend(ax,bars,{'RF on target','RF on distractor'}, ...
            'Location','best');
    end
end
title(layout,{'Figaro CompBack100 | IT-preferred animal noise coupling', ...
    'Nominal IT p<0.05 (2 monkey, 13 crocodile); 95% two-way site bootstrap'});
print(h,figureFile,'-dpng','-r200');
close(h);
end
