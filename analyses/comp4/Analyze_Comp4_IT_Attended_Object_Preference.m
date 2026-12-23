function OUT = Analyze_Comp4_IT_Attended_Object_Preference(varargin)
%ANALYZE_COMP4_IT_ATTENDED_OBJECT_PREFERENCE Paired IT condition preferences.
% Tests monkey-attended minus crocodile-attended responses over complete,
% color-balanced quartets, then checks direction on held-out quartets.

p = inputParser;
p.addParameter('SNRThreshold',0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('IncludeNoRFVisualSites',true, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('MinimumTrialsPerStimulus',2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('PermutationSamples',20000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('BootstrapSamples',5000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('SplitRepeats',1000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('Alpha',0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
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
siteSelection = SelectionData.resultToSave.siteTable;
Tall = RFData.OUT.Tall_Comp4;
assert(isequal(double(R.timeWindows(3,:)),[300 500]) && ...
    isequal(size(R.meanAct,2),numel(Tall)) && numel(Tall)==320, ...
    'The response cache does not match the 320 Comp4 stimuli.');

legacySelected = string(siteSelection.area)=="IT" & ...
    isfinite(siteSelection.bestColorSeparated) & ...
    siteSelection.bestColorSeparated > opt.SNRThreshold & ...
    isfinite(siteSelection.sdSpont) & siteSelection.sdSpont>0;
additionalNoRF = string(siteSelection.area)=="IT" & ...
    ~siteSelection.hasInBoundsRF & ...
    isfinite(siteSelection.bestAllStimuli) & ...
    siteSelection.bestAllStimuli > opt.SNRThreshold & ...
    isfinite(siteSelection.sdSpont) & siteSelection.sdSpont>0;
selected = legacySelected | ...
    (opt.IncludeNoRFVisualSites & additionalNoRF);
sites = double(siteSelection.site(selected));
noiseSD = double(siteSelection.sdSpont(selected));
hasInBoundsRF = logical(siteSelection.hasInBoundsRF(selected));
selectionBasis = repmat("RF-color SNR",numel(sites),1);
selectionBasis(~legacySelected(selected)) = ...
    "all-stimulus SNR (no in-bounds RF)";
assert(~isempty(sites),'No visually responsive IT sites passed selection.');

trialCounts = double(R.nTrials(:));
assert(numel(trialCounts)==320 && all(isfinite(trialCounts)), ...
    'Missing correct-trial counts.');
eligible = find(all(reshape(trialCounts,4,80) >= ...
    opt.MinimumTrialsPerStimulus,1));
nSites = numel(sites);
nQuartets = numel(eligible);
assert(nQuartets >= 20,'Too few complete quartets for split-half checks.');
responseMonkey = nan(nSites,nQuartets);
responseCrocodile = nan(nSites,nQuartets);
for index = 1:nQuartets
    quartet = eligible(index);
    stimuli = (quartet-1)*4+(1:4);
    checkQuartet(Tall,stimuli,quartet);
    attended = string({Tall(stimuli).attendedObject});
    monkeyStimuli = stimuli(attended=="monkey");
    crocodileStimuli = stimuli(attended=="crocodile");
    responseMonkey(:,index) = mean(reshape(double( ...
        R.meanAct(sites,monkeyStimuli,3)),nSites,2),2);
    responseCrocodile(:,index) = mean(reshape(double( ...
        R.meanAct(sites,crocodileStimuli,3)),nSites,2),2);
end
assert(all(isfinite(responseMonkey(:))) && ...
    all(isfinite(responseCrocodile(:))), ...
    'Nonfinite correct-trial responses in an eligible quartet.');
differenceRaw = responseMonkey-responseCrocodile;
differenceSD = differenceRaw ./ noiseSD;
meanDifference = mean(differenceSD,2);

priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng));
rng(opt.RandomSeed,'twister');
pValue = permutationPvalue(differenceSD,opt.PermutationSamples);
qValue = benjaminiHochberg(pValue);
confidence95 = bootstrapCI(differenceSD,opt.BootstrapSamples);
split = splitQuartets(differenceSD,opt.SplitRepeats);

preference = repmat("not significant",nSites,1);
preference(qValue<opt.Alpha & meanDifference>0) = "monkey";
preference(qValue<opt.Alpha & meanDifference<0) = "crocodile";
siteResults = table(sites(:),hasInBoundsRF,selectionBasis, ...
    meanDifference,confidence95(:,1), ...
    confidence95(:,2),pValue,qValue,preference, ...
    split.agreementFraction,split.heldOutAlignedMean, ...
    'VariableNames',{'site','hasInBoundsRF','selectionBasis', ...
    'monkeyMinusCrocodileSD', ...
    'confidenceLowSD','confidenceHighSD','pPermutation', ...
    'qFDR','preference','splitAgreement','heldOutAlignedSD'});

OUT = struct();
OUT.description = ['IT site preference for monkey-attended versus ' ...
    'crocodile-attended Comp4 conditions in the 300-500 ms window.'];
OUT.siteSelection = ['Legacy IT bestColorSeparated SNR > threshold, ' ...
    'plus IT sites without an in-bounds RF whose bestAllStimuli SNR ' ...
    'exceeds the same threshold, when enabled. No attention- or ' ...
    'preference-based preselection.'];
OUT.conditionCaveat = ['The attended object is always the foreground ' ...
    'object; this contrast cannot isolate attention from foreground order.'];
OUT.orientationCaveat = ['Preference is averaged over the sampled ' ...
    'quartet orientations, not invariant to orientation.'];
OUT.measure = ['Equal average of two color swaps per attended condition; ' ...
    'monkey minus crocodile, divided by site spontaneous SD.'];
OUT.inference = ['Two-sided quartet-level paired sign-flip permutation ' ...
    'per site; Benjamini-Hochberg FDR across IT sites.'];
OUT.splitDefinition = ['Each repeat divides whole quartets into halves. ' ...
    'Preference sign is learned from the first half and evaluated on ' ...
    'the second half. Agreement fraction is descriptive.'];
OUT.options = opt;
OUT.quartet = eligible(:);
OUT.trialCounts = trialCounts;
OUT.responseMonkey = responseMonkey;
OUT.responseCrocodile = responseCrocodile;
OUT.differenceRaw = differenceRaw;
OUT.differenceSD = differenceSD;
OUT.siteResults = siteResults;
OUT.split = split;
OUT.countMonkey = nnz(preference=="monkey");
OUT.countCrocodile = nnz(preference=="crocodile");
OUT.countNotSignificant = nnz(preference=="not significant");
OUT.countLegacySites = nnz(legacySelected);
OUT.countAdditionalNoRFSites = nnz(selected & ~legacySelected);
fprintf(['Comp4 IT attended-object preference: %d sites; %d/80 ' ...
    'complete quartets; %d added no-RF sites; FDR q<%.2f: ' ...
    'monkey %d, crocodile %d, not significant %d.\n'], ...
    nSites,nQuartets,OUT.countAdditionalNoRFSites,opt.Alpha, ...
    OUT.countMonkey,OUT.countCrocodile,OUT.countNotSignificant);

fig = plotPreference(OUT,opt.Visible);
if opt.SaveOutputs
    outputDir = char(opt.OutputDir);
    if isempty(outputDir)
        outputDir = fullfile(cfg.resultsRoot,'Comp4','attention');
    end
    if ~exist(outputDir,'dir')
        mkdir(outputDir);
    end
    stem = fullfile(outputDir, ...
        'comp4_IT_attended_object_preference_300_500ms');
    if opt.IncludeNoRFVisualSites
        stem = [stem '_plus_noRF'];
    end
    save([stem '.mat'],'OUT','-v7.3');
    writetable(siteResults,[stem '_sites.csv']);
    print(fig,[stem '.png'],'-dpng','-r180');
    savefig(fig,[stem '.fig']);
    fprintf('Saved attended-object preference: %s\n',stem);
end
if ~opt.Visible
    close(fig);
end
end

function checkQuartet(Tall,stimuli,quartet)
attended = string({Tall(stimuli).attendedObject});
assert(nnz(attended=="monkey")==2 && ...
    nnz(attended=="crocodile")==2, ...
    'Quartet %d is not balanced across attended animals.',quartet);
for object = ["monkey" "crocodile"]
    members = stimuli(attended==object);
    colors = string({Tall(members).attendedColor});
    assert(isequal(sort(colors),["purple" "yellow"]), ...
        'Quartet %d has unbalanced colors for %s.',quartet,object);
end
reference = Tall(stimuli(1));
for position = 2:4
    candidate = Tall(stimuli(position));
    for object = ["monkey" "crocodile"]
        field = char(object+"Transform");
        first = reference.(field);
        other = candidate.(field);
        assert(abs(first.scale-other.scale)<1e-8 && ...
            norm(first.rotation-other.rotation,'fro')<1e-8 && ...
            norm(first.targetOrigin-other.targetOrigin)<1e-8, ...
            'Object pose changes within quartet %d.',quartet);
    end
end
end

function pValue = permutationPvalue(difference,nSamples)
[nSites,nQuartets] = size(difference);
observed = abs(mean(difference,2));
signs = 2*(rand(nQuartets,nSamples)>=0.5)-1;
nullMeans = abs(difference*signs/nQuartets);
pValue = (1+sum(nullMeans>=observed,2))/(nSamples+1);
assert(numel(pValue)==nSites);
end

function qValue = benjaminiHochberg(pValue)
m = numel(pValue);
[ordered,index] = sort(pValue);
adjusted = ordered .* m ./ (1:m)';
adjusted = flipud(cummin(flipud(adjusted)));
qValue = nan(m,1);
qValue(index) = min(adjusted,1);
end

function interval = bootstrapCI(difference,nSamples)
[nSites,nQuartets] = size(difference);
bootstrap = nan(nSites,nSamples);
for sample = 1:nSamples
    rows = randi(nQuartets,nQuartets,1);
    bootstrap(:,sample) = mean(difference(:,rows),2);
end
interval = prctile(bootstrap,[2.5 97.5],2);
end

function split = splitQuartets(difference,nRepeats)
[nSites,nQuartets] = size(difference);
train = nan(nSites,nRepeats);
test = nan(nSites,nRepeats);
for repeat = 1:nRepeats
    order = randperm(nQuartets);
    first = order(1:floor(nQuartets/2));
    second = order(floor(nQuartets/2)+1:end);
    train(:,repeat) = mean(difference(:,first),2);
    test(:,repeat) = mean(difference(:,second),2);
end
split = struct();
split.firstTrainSD = train(:,1);
split.firstTestSD = test(:,1);
split.agreementFraction = mean(sign(train)==sign(test),2);
split.heldOutAlignedMean = mean(sign(train).*test,2);
split.nRepeats = nRepeats;
split.nTrainQuartets = floor(nQuartets/2);
split.nTestQuartets = ceil(nQuartets/2);
end

function fig = plotPreference(OUT,visible)
if visible
    state = 'on';
else
    state = 'off';
end
fig = figure('Color','w','Visible',state, ...
    'Position',[80 50 1600 1250], ...
    'Name','Comp4 IT attended-object preference');
layout = tiledlayout(fig,3,2,'TileSpacing','compact', ...
    'Padding','compact');
siteTable = OUT.siteResults;
effect = siteTable.monkeyMinusCrocodileSD;
effectLimit = max(0.1,ceil(10*max(abs([ ...
    siteTable.confidenceLowSD;siteTable.confidenceHighSD])))/10);
[~,order] = sort(effect);
colors = zeros(height(siteTable),3);
for site = 1:height(siteTable)
    colors(site,:) = preferenceColor(siteTable.preference(site));
end

sortedAx = nexttile(layout,1,[2 1]);
hold(sortedAx,'on');
for position = 1:numel(order)
    row = order(position);
    low = siteTable.confidenceLowSD(row);
    high = siteTable.confidenceHighSD(row);
    line(sortedAx,[low high],[position position], ...
        'Color',colors(row,:),'LineWidth',1.1);
    plot(sortedAx,[low low],[position-0.18 position+0.18], ...
        'Color',colors(row,:),'LineWidth',1.1);
    plot(sortedAx,[high high],[position-0.18 position+0.18], ...
        'Color',colors(row,:),'LineWidth',1.1);
    scatter(sortedAx,effect(row),position,27,colors(row,:),'filled');
end
xline(sortedAx,0,':','Color',[0.2 0.2 0.2]);
labels = string(siteTable.site(order));
labels(~siteTable.hasInBoundsRF(order)) = ...
    labels(~siteTable.hasInBoundsRF(order))+" *";
set(sortedAx,'YTick',1:numel(order), ...
    'YTickLabel',labels, ...
    'FontSize',7);
ylim(sortedAx,[0 numel(order)+1]);
xlim(sortedAx,[-effectLimit effectLimit]);
grid(sortedAx,'on');
xlabel(sortedAx,'Monkey - crocodile attended response (spontaneous SD)');
ylabel(sortedAx,'IT MUA site (sorted; * no in-bounds RF)');
title(sortedAx,'Per-site paired quartet effect and 95% bootstrap CI');

histAx = nexttile(layout,5);
edges = linspace(-effectLimit,effectLimit,21);
centers = (edges(1:end-1)+edges(2:end))/2;
groups = ["not significant" "monkey" "crocodile"];
counts = zeros(numel(centers),numel(groups));
for group = 1:numel(groups)
    counts(:,group) = histcounts( ...
        effect(siteTable.preference==groups(group)),edges)';
end
assert(sum(counts(:))==height(siteTable), ...
    'The histogram does not count every selected IT site once.');
bars = bar(histAx,centers,counts,'stacked','BarWidth',1);
for group = 1:numel(groups)
    bars(group).FaceColor = preferenceColor(groups(group));
    bars(group).EdgeColor = 'none';
end
xlim(histAx,[-effectLimit effectLimit]);
linkaxes([sortedAx histAx],'x');
grid(histAx,'on');
xlabel(histAx,'Monkey - crocodile attended response (spontaneous SD)');
ylabel(histAx,'Number of sites');
title(histAx,'Preference distribution');
legend(histAx,bars,{'Not significant','Monkey','Crocodile'}, ...
    'Location','northwest');

ax = nexttile(layout,2,[2 1]);
hold(ax,'on');
x = OUT.split.firstTrainSD;
y = OUT.split.firstTestSD;
bound = max(abs([x(:);y(:)]))*1.08;
plot(ax,[-bound bound],[-bound bound],':', ...
    'Color',[0.5 0.5 0.5],'HandleVisibility','off');
xline(ax,0,':','HandleVisibility','off');
yline(ax,0,':','HandleVisibility','off');
for kind = ["monkey" "crocodile" "not significant"]
    rows = siteTable.preference==kind;
    scatter(ax,x(rows),y(rows),35, ...
        preferenceColor(kind),'filled','DisplayName',char(kind));
end
axis(ax,[-bound bound -bound bound]);
axis(ax,'square');
grid(ax,'on');
xlabel(ax,'First split: training half (SD)');
ylabel(ax,'First split: held-out half (SD)');
title(ax,sprintf('One fixed %d/%d-quartet split', ...
    OUT.split.nTrainQuartets,OUT.split.nTestQuartets));
legend(ax,'Location','northwest');

ax = nexttile(layout,6);
hold(ax,'on');
y = siteTable.splitAgreement;
for kind = ["monkey" "crocodile" "not significant"]
    rows = siteTable.preference==kind;
    scatter(ax,effect(rows),y(rows),35, ...
        preferenceColor(kind),'filled');
end
yline(ax,0.5,':','Color',[0.3 0.3 0.3]);
xline(ax,0,':','Color',[0.3 0.3 0.3]);
ylim(ax,[0 1]);
grid(ax,'on');
xlabel(ax,'Full-data monkey - crocodile effect (SD)');
ylabel(ax,'Split-half sign agreement');
title(ax,sprintf('Direction stability over %d quartet splits', ...
    OUT.split.nRepeats));

title(layout,sprintf(['IT attended-object condition preference | ' ...
    '%d sites (%d added no-RF), %d quartets | ' ...
    'FDR q<%.2f: monkey %d, crocodile %d'], ...
    height(siteTable),OUT.countAdditionalNoRFSites, ...
    numel(OUT.quartet),OUT.options.Alpha, ...
    OUT.countMonkey,OUT.countCrocodile));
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
