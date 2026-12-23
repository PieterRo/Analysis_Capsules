function OUT = Summarize_CompBack100_IT_Preference_Noise_Coupling_Strata(varargin)
% Stratify the preferred-animal coupling contrast by RF attention and T/D.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'BootstrapSamples',3000);
addParameter(p,'RandomSeed',241002);
parse(p,varargin{:});
opt = p.Results;
stem = 'comp_back100_IT_preference_sitepair_noise_coupling_300_500ms';
pairFile = fullfile(char(opt.InputRoot),'metadata',[stem '_pairs.csv']);
attentionFile = fullfile(char(opt.InputRoot),'metadata', ...
    'comp_back100_attention_index_histograms_V1_V4_IT_300_500ms.mat');
assert(isfile(pairFile) && isfile(attentionFile), ...
    'A site-pair or attention-index input is missing.');
P = readtable(pairFile);
A = load(attentionFile,'OUT'); A = A.OUT;
assert(A.options.Alpha==0.05 && A.options.SNRThreshold==0.7, ...
    'Attention-significance definition changed.');
areas = ["V1";"V4"];
summaryRows = cell(4,1);
comparisonRows = cell(2,1);
coverageRows = cell(2,1);
overallRows = cell(2,1);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
for a = 1:2
    T = P(string(P.area)==areas(a),:);
    lowerSites = unique(T.lowerSite,'stable');
    itSites = unique(T.itSite,'stable');
    nLower = numel(lowerSites);
    nIT = numel(itSites);
    assert(height(T)==nLower*nIT && nIT==20, ...
        'The site-pair grid changed.');
    t = A.area{a}.siteTable;
    [present,attentionRows] = ismember(lowerSites,t.site);
    assert(all(present),'A selected lower-area site lacks an attention test.');
    attentionSignificant = t.validSite(attentionRows) & ...
        t.pValue(attentionRows)<A.options.Alpha;
    [~,li] = ismember(T.lowerSite,lowerSites);
    [~,ii] = ismember(T.itSite,itSites);
    target = nan(nLower,nIT);
    distractor = nan(nLower,nIT);
    allFour = isfinite(T.zMatchAttended) & isfinite(T.zOtherAttended) & ...
        isfinite(T.zMatchUnattended) & isfinite(T.zOtherUnattended);
    for k = find(allFour).'
        target(li(k),ii(k)) = ...
            T.zMatchAttended(k)-T.zOtherAttended(k);
        distractor(li(k),ii(k)) = ...
            T.zMatchUnattended(k)-T.zOtherUnattended(k);
    end
    minTrials = min([T.nTrialsMatchUnattended(allFour) ...
        T.nTrialsMatchAttended(allFour) ...
        T.nTrialsOtherUnattended(allFour) ...
        T.nTrialsOtherAttended(allFour)],[],2);
    minQuartets = min([T.nQuartetsMatchUnattended(allFour) ...
        T.nQuartetsMatchAttended(allFour) ...
        T.nQuartetsOtherUnattended(allFour) ...
        T.nQuartetsOtherAttended(allFour)],[],2);
    coverageRows{a} = table(areas(a),nLower,nIT,nnz(allFour), ...
        median(minTrials),min(minTrials),median(minQuartets), ...
        min(minQuartets),'VariableNames',{'area','nLowerSites', ...
        'nITSites','nPairsWithAllFour','medianMinTrialsPerCell', ...
        'minimumTrialsPerCell','medianMinQuartetsPerCell', ...
        'minimumQuartetsPerCell'});
    pooled = (target+distractor)/2;
    targetMinusDistractor = target-distractor;
    allValues = {target,distractor,pooled,targetMinusDistractor};
    allEstimate = nan(1,4);
    allBoot = nan(opt.BootstrapSamples,4);
    for metric = 1:4
        v = allValues{metric};
        allEstimate(metric) = mean(v(isfinite(v)));
    end
    for b = 1:opt.BootstrapSamples
        rows = randi(nLower,nLower,1);
        cols = randi(nIT,nIT,1);
        for metric = 1:4
            v = allValues{metric};
            sample = v(rows,cols);
            allBoot(b,metric) = mean(sample(isfinite(sample)));
        end
    end
    allCi = prctile(allBoot,[2.5 97.5],1);
    overallRows{a} = table(areas(a),nnz(isfinite(pooled)), ...
        allEstimate(1),allCi(1,1),allCi(2,1), ...
        allEstimate(2),allCi(1,2),allCi(2,2), ...
        allEstimate(4),allCi(1,4),allCi(2,4), ...
        'VariableNames',{'area','nSitePairs','targetDifferenceZ', ...
        'targetCiLow','targetCiHigh','distractorDifferenceZ', ...
        'distractorCiLow','distractorCiHigh', ...
        'targetMinusDistractorZ','tdCiLow','tdCiHigh'});
    estimates = nan(2,4);
    bootByGroup = cell(2,1);
    itDraws = randi(nIT,nIT,opt.BootstrapSamples);
    for g = 1:2
        significant = g==1;
        groupRows = find(attentionSignificant==significant);
        nGroup = numel(groupRows);
        values = {target(groupRows,:),distractor(groupRows,:), ...
            pooled(groupRows,:),targetMinusDistractor(groupRows,:)};
        boot = nan(opt.BootstrapSamples,4);
        for metric = 1:4
            v = values{metric};
            estimates(g,metric) = mean(v(isfinite(v)));
        end
        for b = 1:opt.BootstrapSamples
            rows = randi(nGroup,nGroup,1);
            cols = itDraws(:,b);
            for metric = 1:4
                sample = values{metric}(rows,cols);
                boot(b,metric) = mean(sample(isfinite(sample)));
            end
        end
        bootByGroup{g} = boot;
        ci = prctile(boot,[2.5 97.5],1);
        summaryRows{2*(a-1)+g} = table(areas(a),significant, ...
            nGroup,nnz(isfinite(values{3})), ...
            estimates(g,1),ci(1,1),ci(2,1), ...
            estimates(g,2),ci(1,2),ci(2,2), ...
            estimates(g,3),ci(1,3),ci(2,3), ...
            estimates(g,4),ci(1,4),ci(2,4), ...
            'VariableNames',{'area','lowerAttentionSignificant', ...
            'nLowerSites','nValidPairs','targetDifferenceZ', ...
            'targetCiLow','targetCiHigh','distractorDifferenceZ', ...
            'distractorCiLow','distractorCiHigh','pooledDifferenceZ', ...
            'pooledCiLow','pooledCiHigh','targetMinusDistractorZ', ...
            'tdCiLow','tdCiHigh'});
    end
    groupDifference = estimates(1,:)-estimates(2,:);
    ci = prctile(bootByGroup{1}-bootByGroup{2},[2.5 97.5],1);
    comparisonRows{a} = table(areas(a),groupDifference(1), ...
        ci(1,1),ci(2,1),groupDifference(2),ci(1,2),ci(2,2), ...
        groupDifference(3),ci(1,3),ci(2,3), ...
        'VariableNames',{'area','significantMinusOtherTargetZ', ...
        'targetCiLow','targetCiHigh', ...
        'significantMinusOtherDistractorZ','distractorCiLow', ...
        'distractorCiHigh','significantMinusOtherPooledZ', ...
        'pooledCiLow','pooledCiHigh'});
end
OUT = struct();
OUT.coverage = vertcat(coverageRows{:});
OUT.overall = vertcat(overallRows{:});
OUT.summary = vertcat(summaryRows{:});
OUT.significantVsOther = vertcat(comparisonRows{:});
OUT.description = ['Within-site-pair Fisher-z difference between RF on ' ...
    'IT-preferred and other animal, separately when the RF animal is ' ...
    'target or distractor. Lower-area attention significance uses the ' ...
    'existing uncorrected p<0.05 site test. Intervals resample ' ...
    'lower-area and IT sites, not quartets.'];
OUT.caveat = ['Attention significance and noise correlations use the ' ...
    'same data; subgroup comparisons are exploratory. Target/distractor ' ...
    'status changes which animal is attended.'];
OUT.sourceFiles = {pairFile,attentionFile};
OUT.options = opt;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(metadataDir); mkdir(metadataDir); end
outStem = [stem '_attention_and_target_strata'];
OUT.resultFile = fullfile(metadataDir,[outStem '.mat']);
OUT.coverageFile = fullfile(metadataDir,[outStem '_coverage.csv']);
OUT.overallFile = fullfile(metadataDir,[outStem '_overall.csv']);
OUT.summaryFile = fullfile(metadataDir,[outStem '_summary.csv']);
OUT.comparisonFile = fullfile(metadataDir,[outStem '_comparison.csv']);
save(OUT.resultFile,'OUT','-v7.3');
writetable(OUT.coverage,OUT.coverageFile);
writetable(OUT.overall,OUT.overallFile);
writetable(OUT.summary,OUT.summaryFile);
writetable(OUT.significantVsOther,OUT.comparisonFile);
disp(OUT.coverage);
disp(OUT.overall);
disp(OUT.summary);
disp(OUT.significantVsOther);
end
