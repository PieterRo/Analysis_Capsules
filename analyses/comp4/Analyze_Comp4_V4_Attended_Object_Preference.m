function OUT = Analyze_Comp4_V4_Attended_Object_Preference(varargin)
%ANALYZE_COMP4_V4_ATTENDED_OBJECT_PREFERENCE Compare V4 condition preference.
% The all-quartet and RF-on-animal analyses use the same paired, color-
% balanced monkey-minus-crocodile response in the 300-500 ms window.

p = inputParser;
p.addParameter('SNRThreshold',0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinimumTrialsPerStimulus',2, ...
    @(x) isnumeric(x) && isscalar(x) && x>=2 && x==floor(x));
p.addParameter('MinimumRFQuartets',10, ...
    @(x) isnumeric(x) && isscalar(x) && x>=4 && x==floor(x));
p.addParameter('PermutationSamples',20000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=100 && x==floor(x));
p.addParameter('BootstrapSamples',3000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=100 && x==floor(x));
p.addParameter('SplitRepeats',1000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=1 && x==floor(x));
p.addParameter('Alpha',0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x>0 && x<1);
p.addParameter('RandomSeed',240926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('OutputDir','',@(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs',true,@(x) islogical(x) && isscalar(x));
p.addParameter('Visible',false,@(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
metadataDir = fullfile(cfg.resultsRoot,'Comp4','metadata');
responseFile = fullfile(metadataDir,'comp4_responses_3window_raw_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
rfFile = fullfile(metadataDir,'comp4_rf_metadata_N.mat');
assert(isfile(responseFile) && isfile(selectionFile) && isfile(rfFile), ...
    'One or more required Comp4 metadata files are missing.');
ResponseData = load(responseFile,'OUT');
SelectionData = load(selectionFile,'resultToSave');
RFData = load(rfFile,'OUT');
R = ResponseData.OUT;
selectionTable = SelectionData.resultToSave.siteTable;
Tall = RFData.OUT.Tall_Comp4;
assert(isequal(double(R.timeWindows(3,:)),[300 500]) && ...
    size(R.meanAct,2)==320 && numel(Tall)==320, ...
    'Unexpected Comp4 response window or stimulus count.');

area = string(selectionTable.area)=="V4";
validNoise = isfinite(selectionTable.sdSpont) & ...
    selectionTable.sdSpont>0;
legacy = area & validNoise & ...
    isfinite(selectionTable.bestColorSeparated) & ...
    selectionTable.bestColorSeparated>opt.SNRThreshold;
additionalNoRF = area & validNoise & ...
    ~selectionTable.hasInBoundsRF & ...
    isfinite(selectionTable.bestAllStimuli) & ...
    selectionTable.bestAllStimuli>opt.SNRThreshold;
selected = legacy | additionalNoRF;
sites = double(selectionTable.site(selected));
noiseSD = double(selectionTable.sdSpont(selected));
hasInBoundsRF = logical(selectionTable.hasInBoundsRF(selected));
selectionBasis = repmat("RF-color SNR",numel(sites),1);
selectionBasis(~legacy(selected)) = ...
    "all-stimulus SNR (no in-bounds RF)";
assert(nnz(legacy)>0 && numel(sites)>nnz(legacy), ...
    'Expected both RF-qualified and no-RF V4 cohorts.');

trialCounts = double(R.nTrials(:));
assert(numel(trialCounts)==320 && all(isfinite(trialCounts)), ...
    'Correct-trial counts are missing.');
eligible = find(all(reshape(trialCounts,4,80) >= ...
    opt.MinimumTrialsPerStimulus,1));
nSites = numel(sites);
nQuartets = numel(eligible);
assert(nQuartets>=20,'Too few complete quartets.');
differenceSD = nan(nSites,nQuartets);
rfOnAnimal = false(nSites,nQuartets);
overlap = false(nSites,nQuartets);
for index = 1:nQuartets
    quartet = eligible(index);
    stimuli = (quartet-1)*4+(1:4);
    checkQuartet(Tall,stimuli,quartet);
    attended = string({Tall(stimuli).attendedObject});
    monkeyStimuli = stimuli(attended=="monkey");
    crocStimuli = stimuli(attended=="crocodile");
    monkeyResponse = mean(reshape(double( ...
        R.meanAct(sites,monkeyStimuli,3)),nSites,2),2);
    crocResponse = mean(reshape(double( ...
        R.meanAct(sites,crocStimuli,3)),nSites,2),2);
    differenceSD(:,index) = (monkeyResponse-crocResponse)./noiseSD;
    T = Tall(stimuli(1)).T;
    rfOnAnimal(:,index) = logical(T.onMonkey(sites) | ...
        T.onCrocodile(sites));
    overlap(:,index) = logical(T.onMonkey(sites) & ...
        T.onCrocodile(sites));
end
assert(all(isfinite(differenceSD(:))) && ...
    all(~rfOnAnimal(~hasInBoundsRF,:),'all'), ...
    'Invalid response or RF-on-animal mask.');

priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng));
rng(opt.RandomSeed,'twister');
allMask = true(nSites,nQuartets);
RFMask = rfOnAnimal;
RFMask(sum(RFMask,2)<opt.MinimumRFQuartets,:) = false;
allResult = analyzeMode(differenceSD,allMask,sites, ...
    hasInBoundsRF,selectionBasis,opt,'all quartets');
RFResult = analyzeMode(differenceSD,RFMask,sites, ...
    hasInBoundsRF,selectionBasis,opt,'RF on animal');
matchedAll = allResult.siteResults( ...
    ismember(allResult.siteResults.site,RFResult.siteResults.site),:);
matchedAll.qFDR = benjaminiHochberg(matchedAll.pPermutation);
matchedAll.preference = labelPreference( ...
    matchedAll.monkeyMinusCrocodileSD,matchedAll.qFDR,opt.Alpha);

OUT = struct();
OUT.description = ['V4 site preference for monkey-attended versus ' ...
    'crocodile-attended Comp4 conditions, with all eligible quartets ' ...
    'or only quartets whose RF covers either animal.'];
OUT.conditionCaveat = 'Attended object is always foreground.';
OUT.RFCriterion = ['RF-on-animal means onMonkey or onCrocodile at the ' ...
    'recorded RF center; overlap is included.'];
OUT.siteSelection = ['Legacy RF-color SNR > threshold, plus no-RF ' ...
    'sites with all-stimulus SNR > threshold for all-quartet mode.'];
OUT.inference = ['Two-sided paired quartet sign-flip permutation per ' ...
    'site; BH FDR separately within each analysis cohort.'];
OUT.splitDefinition = ['Repeated independent half-splits of each ' ...
    'site''s retained quartets; all four stimuli stay together.'];
OUT.options = opt;
OUT.quartet = eligible(:);
OUT.trialCounts = trialCounts;
OUT.selectedSites = sites;
OUT.differenceSD = differenceSD;
OUT.rfOnAnimal = rfOnAnimal;
OUT.overlap = overlap;
OUT.allQuartets = allResult;
OUT.rfOnAnimalQuartets = RFResult;
OUT.matchedAllSiteResults = matchedAll;
OUT.countLegacy = nnz(legacy);
OUT.countAdditionalNoRF = nnz(selected & ~legacy);

fprintf(['Comp4 V4 preference, all quartets: %d sites (%d no-RF), ' ...
    '%d quartets; FDR monkey %d, crocodile %d.\n'], ...
    height(allResult.siteResults),OUT.countAdditionalNoRF,nQuartets, ...
    allResult.countMonkey,allResult.countCrocodile);
fprintf(['Comp4 V4 preference, RF on animal: %d sites, median %g ' ...
    'quartets; FDR monkey %d, crocodile %d.\n'], ...
    height(RFResult.siteResults), ...
    median(RFResult.siteResults.nQuartets), ...
    RFResult.countMonkey,RFResult.countCrocodile);
fprintf(['Matched-site all-quartet comparison (%d sites): ' ...
    'FDR monkey %d, crocodile %d.\n'],height(matchedAll), ...
    nnz(matchedAll.preference=="monkey"), ...
    nnz(matchedAll.preference=="crocodile"));

maximum = max(abs([allResult.siteResults.monkeyMinusCrocodileSD; ...
    RFResult.siteResults.monkeyMinusCrocodileSD]));
effectLimit = max(0.1,ceil(maximum*10)/10);
allFigure = plotMode(allResult,opt.Visible,effectLimit);
rfFigure = plotMode(RFResult,opt.Visible,effectLimit);
comparisonFigure = plotMatchedComparison(matchedAll,RFResult,opt.Visible);
if opt.SaveOutputs
    outputDir = char(opt.OutputDir);
    if isempty(outputDir)
        outputDir = fullfile(cfg.resultsRoot,'Comp4','attention');
    end
    if ~exist(outputDir,'dir')
        mkdir(outputDir);
    end
    stem = fullfile(outputDir, ...
        'comp4_V4_attended_object_preference_300_500ms');
    save([stem '.mat'],'OUT','-v7.3');
    writetable(allResult.siteResults,[stem '_all_sites.csv']);
    writetable(RFResult.siteResults,[stem '_RFon_sites.csv']);
    writetable(matchedAll,[stem '_matched_all_sites.csv']);
    print(allFigure,[stem '_all.png'],'-dpng','-r180');
    print(rfFigure,[stem '_RFon.png'],'-dpng','-r180');
    print(comparisonFigure,[stem '_matched_comparison.png'], ...
        '-dpng','-r180');
    savefig(allFigure,[stem '_all.fig']);
    savefig(rfFigure,[stem '_RFon.fig']);
    savefig(comparisonFigure,[stem '_matched_comparison.fig']);
    fprintf('Saved V4 preference outputs: %s\n',stem);
end
if ~opt.Visible
    close(allFigure);
    close(rfFigure);
    close(comparisonFigure);
end
end

function checkQuartet(Tall,stimuli,quartet)
attended = string({Tall(stimuli).attendedObject});
assert(nnz(attended=="monkey")==2 && ...
    nnz(attended=="crocodile")==2, ...
    'Quartet %d lacks an attended-object pair.',quartet);
for object = ["monkey" "crocodile"]
    members = stimuli(attended==object);
    assert(isequal(sort(string({Tall(members).attendedColor})), ...
        ["purple" "yellow"]), ...
        'Quartet %d does not balance attended color.',quartet);
end
reference = Tall(stimuli(1));
for position = 2:4
    current = Tall(stimuli(position));
    for object = ["monkey" "crocodile"]
        field = char(object+"Transform");
        first = reference.(field);
        second = current.(field);
        assert(abs(first.scale-second.scale)<1e-8 && ...
            norm(first.rotation-second.rotation,'fro')<1e-8 && ...
            norm(first.targetOrigin-second.targetOrigin)<1e-8, ...
            'Object pose changes within quartet %d.',quartet);
    end
end
end

function result = analyzeMode(difference,mask,sites,hasRF,basis,opt,label)
[~,nQuartets] = size(difference);
included = sum(mask,2)>0;
rows = find(included);
assert(~isempty(rows),'No sites in %s mode.',label);
permutationSigns = 2*(rand(nQuartets,opt.PermutationSamples)>=0.5)-1;
n = numel(rows);
meanDifference = nan(n,1);
confidence = nan(n,2);
pValue = nan(n,1);
agreement = nan(n,1);
heldOutAligned = nan(n,1);
firstTrain = nan(n,1);
firstTest = nan(n,1);
nUsed = nan(n,1);
for index = 1:n
    siteRow = rows(index);
    used = find(mask(siteRow,:));
    d = difference(siteRow,used);
    nUsed(index) = numel(used);
    meanDifference(index) = mean(d);
    nullMeans = abs(d*permutationSigns(used,:)/numel(used));
    pValue(index) = (1+nnz(nullMeans>=abs(meanDifference(index))))/ ...
        (opt.PermutationSamples+1);
    boot = nan(opt.BootstrapSamples,1);
    for sample = 1:opt.BootstrapSamples
        boot(sample) = mean(d(randi(numel(used),numel(used),1)));
    end
    confidence(index,:) = prctile(boot,[2.5 97.5]);
    train = nan(opt.SplitRepeats,1);
    test = nan(opt.SplitRepeats,1);
    for repeat = 1:opt.SplitRepeats
        order = randperm(numel(used));
        midpoint = floor(numel(used)/2);
        train(repeat) = mean(d(order(1:midpoint)));
        test(repeat) = mean(d(order(midpoint+1:end)));
    end
    firstTrain(index) = train(1);
    firstTest(index) = test(1);
    agreement(index) = mean(sign(train)==sign(test));
    heldOutAligned(index) = mean(sign(train).*test);
end
qValue = benjaminiHochberg(pValue);
preference = labelPreference(meanDifference,qValue,opt.Alpha);
siteResults = table(sites(rows),hasRF(rows),basis(rows),nUsed, ...
    meanDifference,confidence(:,1),confidence(:,2), ...
    pValue,qValue,preference,agreement,heldOutAligned, ...
    'VariableNames',{'site','hasInBoundsRF','selectionBasis', ...
    'nQuartets','monkeyMinusCrocodileSD','confidenceLowSD', ...
    'confidenceHighSD','pPermutation','qFDR','preference', ...
    'splitAgreement','heldOutAlignedSD'});
result = struct();
result.label = label;
result.siteResults = siteResults;
result.firstTrainSD = firstTrain;
result.firstTestSD = firstTest;
result.countMonkey = nnz(preference=="monkey");
result.countCrocodile = nnz(preference=="crocodile");
result.countNotSignificant = nnz(preference=="not significant");
result.minimumQuartets = min(nUsed);
end

function qValue = benjaminiHochberg(pValue)
m = numel(pValue);
[ordered,index] = sort(pValue);
adjusted = ordered.*m./(1:m)';
adjusted = flipud(cummin(flipud(adjusted)));
qValue = nan(m,1);
qValue(index) = min(adjusted,1);
end

function preference = labelPreference(effect,qValue,alpha)
preference = repmat("not significant",numel(effect),1);
preference(qValue<alpha & effect>0) = "monkey";
preference(qValue<alpha & effect<0) = "crocodile";
end

function fig = plotMode(result,visible,effectLimit)
if visible
    state = 'on';
else
    state = 'off';
end
fig = figure('Color','w','Visible',state, ...
    'Position',[80 80 1440 670], ...
    'Name',['Comp4 V4 preference: ' result.label]);
layout = tiledlayout(fig,1,2,'Padding','compact', ...
    'TileSpacing','compact');
T = result.siteResults;
effect = T.monkeyMinusCrocodileSD;
groups = ["not significant" "monkey" "crocodile"];
edges = linspace(-effectLimit,effectLimit,21);
centers = (edges(1:end-1)+edges(2:end))/2;
counts = zeros(numel(centers),3);
for group = 1:3
    counts(:,group) = histcounts( ...
        effect(T.preference==groups(group)),edges)';
end
assert(sum(counts(:))==height(T), ...
    'Histogram does not count every site once.');
ax = nexttile(layout,1);
bars = bar(ax,centers,counts,'stacked','BarWidth',1);
for group = 1:3
    bars(group).FaceColor = preferenceColor(groups(group));
    bars(group).EdgeColor = 'none';
end
xlim(ax,[-effectLimit effectLimit]);
grid(ax,'on');
xlabel(ax,'Monkey - crocodile attended response (spontaneous SD)');
ylabel(ax,'Number of V4 sites');
title(ax,sprintf('%s | %d sites, median %g quartets', ...
    result.label,height(T),median(T.nQuartets)));
legend(ax,bars,{'Not significant','Monkey','Crocodile'}, ...
    'Location','northwest');

ax = nexttile(layout,2);
hold(ax,'on');
x = result.firstTrainSD;
y = result.firstTestSD;
bound = max(abs([x(:);y(:)]))*1.08;
plot(ax,[-bound bound],[-bound bound],':', ...
    'Color',[0.5 0.5 0.5],'HandleVisibility','off');
xline(ax,0,':','HandleVisibility','off');
yline(ax,0,':','HandleVisibility','off');
for kind = ["monkey" "crocodile" "not significant"]
    rows = T.preference==kind;
    scatter(ax,x(rows),y(rows),34, ...
        preferenceColor(kind),'filled','DisplayName',char(kind));
end
axis(ax,[-bound bound -bound bound]);
axis(ax,'square');
grid(ax,'on');
xlabel(ax,'First split: training quartets (SD)');
ylabel(ax,'First split: held-out quartets (SD)');
title(ax,'One fixed quartet split');
legend(ax,'Location','northwest');
title(layout,sprintf(['V4 attended-object preference | %s | ' ...
    'FDR q<0.05: monkey %d, crocodile %d'], ...
    result.label,result.countMonkey,result.countCrocodile));
end

function color = preferenceColor(kind)
if kind=="monkey"
    color = [0.80 0.22 0.18];
elseif kind=="crocodile"
    color = [0.16 0.42 0.72];
else
    color = [0.52 0.55 0.58];
end
end

function fig = plotMatchedComparison(allSites,rfResult,visible)
if visible
    state = 'on';
else
    state = 'off';
end
fig = figure('Color','w','Visible',state, ...
    'Position',[100 100 860 800], ...
    'Name','Comp4 V4 matched-site preference comparison');
RF = rfResult.siteResults;
[found,order] = ismember(RF.site,allSites.site);
assert(all(found),'RF-on sites are missing from matched all-quartet results.');
allEffect = allSites.monkeyMinusCrocodileSD(order);
rfEffect = RF.monkeyMinusCrocodileSD;
bound = max(abs([allEffect;rfEffect]))*1.08;
ax = axes(fig);
hold(ax,'on');
plot(ax,[-bound bound],[-bound bound],':', ...
    'Color',[0.5 0.5 0.5],'HandleVisibility','off');
xline(ax,0,':','HandleVisibility','off');
yline(ax,0,':','HandleVisibility','off');
scatter(ax,allEffect,rfEffect,35,[0.28 0.45 0.57],'filled', ...
    'MarkerFaceAlpha',0.65);
axis(ax,[-bound bound -bound bound]);
axis(ax,'square');
grid(ax,'on');
xlabel(ax,'All eligible quartets: monkey - crocodile (SD)');
ylabel(ax,'RF on animal: monkey - crocodile (SD)');
title(ax,sprintf('V4 matched sites | n=%d | r=%.2f', ...
    height(RF),corr(allEffect,rfEffect)));
end
