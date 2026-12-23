function OUT = Compare_Comp4_IT_Shape_Space_Timecourses(varargin)
%COMPARE_COMP4_IT_SHAPE_SPACE_TIMECOURSES Contrast object and RF attention.
% Within a quartet, the monkey-minus-crocodile attended contrast is
% spatial T-D for a monkey RF and spatial D-T for a crocodile RF.

p = inputParser;
p.addParameter('ShapePreferenceFile','', ...
    @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir','',@(x) ischar(x) || isstring(x));
p.addParameter('SmoothWindowMs',15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x>=0);
p.addParameter('SaveOutputs',true,@(x) islogical(x) && isscalar(x));
p.addParameter('Visible',false,@(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
metadataDir = fullfile(cfg.resultsRoot,'Comp4','metadata');
shapeFile = char(opt.ShapePreferenceFile);
if isempty(shapeFile)
    shapeFile = fullfile(cfg.resultsRoot,'Comp4','attention', ...
        'comp4_IT_attended_object_preference_300_500ms_plus_noRF.mat');
end
attentionFile = fullfile(metadataDir, ...
    'comp4_attention_index_histograms_V1_V4_IT_300_500ms.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
rfFile = fullfile(metadataDir,'comp4_rf_metadata_N.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
assert(isfile(shapeFile) && isfile(attentionFile) && ...
    isfile(selectionFile) && isfile(rfFile) && isfile(trialFile), ...
    'One or more required Comp4 inputs are missing.');

ShapeData = load(shapeFile,'OUT');
shape = ShapeData.OUT;
AttentionData = load(attentionFile,'resultToSave');
attention = AttentionData.resultToSave.area(3);
assert(attention.area=="IT",'Unexpected attention area order.');
SelectionData = load(selectionFile,'resultToSave');
selection = SelectionData.resultToSave.siteTable;
RFData = load(rfFile,'OUT');
Tall = RFData.OUT.Tall_Comp4;

spatialSelected = attention.siteTable.validSite & ...
    attention.siteTable.pValue<0.05;
sites = double(attention.siteTable.site(spatialSelected));
sourceRows = find(spatialSelected);
quartets = double(attention.eligibleQuartets(:));
assert(isequal(quartets,double(shape.quartet(:))) && ...
    numel(Tall)==320 && numel(sites)>0, ...
    'Spatial and shape analyses do not share the expected quartets.');
assert(all(selection.site(sites)==sites) && ...
    all(isfinite(selection.sdSpont(sites)) & ...
    selection.sdSpont(sites)>0), ...
    'Invalid spatial-site normalization.');

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && size(ALLMAT,1)==nTrials && ...
    numel(timeMs)==nTimes,'Unexpected raw Comp4 trial dimensions.');
stimulus = ALLMAT(:,1);
correct = ALLMAT(:,9)==1;
trialsByStimulus = cell(320,1);
for stim = 1:320
    trialsByStimulus{stim} = find(correct & stimulus==stim);
end
late = timeMs>=300 & timeMs<=500;
baseline = timeMs>=-150 & timeMs<=-1;
assert(any(late) && any(baseline), ...
    'Time axis does not contain the required windows.');

% Columns index the RF animal: monkey, crocodile.
monkeyMinusCrocodile = nan(numel(sites),2,nTimes);
nQuartetsByRF = zeros(numel(sites),2);
allQuartetDifference = nan(numel(sites),nTimes);
shapeRows = zeros(numel(sites),1);
for siteIndex = 1:numel(sites)
    site = sites(siteIndex);
    sourceRow = sourceRows(siteIndex);
    [found,shapeRows(siteIndex)] = ismember(site,shape.siteResults.site);
    if ~found
        shapeRows(siteIndex) = 0;
    end
    siteData = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(siteData),[nTrials nTimes]), ...
        'Unexpected raw trial slice for site %d.',site);
    difference = nan(numel(quartets),nTimes);
    rfAnimal = zeros(numel(quartets),1);
    for index = 1:numel(quartets)
        quartet = quartets(index);
        stimuli = 4*(quartet-1)+(1:4);
        attended = string({Tall(stimuli).attendedObject});
        monkeyStimuli = stimuli(attended=="monkey");
        crocodileStimuli = stimuli(attended=="crocodile");
        assert(numel(monkeyStimuli)==2 && ...
            numel(crocodileStimuli)==2 && ...
            all(cellfun(@numel,trialsByStimulus(stimuli))>=2), ...
            'Invalid paired or incomplete quartet %d.',quartet);
        monkeyTrace = conditionMean(siteData,trialsByStimulus, ...
            monkeyStimuli);
        crocTrace = conditionMean(siteData,trialsByStimulus, ...
            crocodileStimuli);
        difference(index,:) = (monkeyTrace-crocTrace)/ ...
            double(selection.sdSpont(site));
        object = attention.rfObjectByQuartet(sourceRow,index);
        if object=="monkey"
            rfAnimal(index) = 1;
        elseif object=="crocodile"
            rfAnimal(index) = 2;
        end
    end
    allQuartetDifference(siteIndex,:) = mean(difference,1);
    for animal = 1:2
        rows = rfAnimal==animal;
        nQuartetsByRF(siteIndex,animal) = nnz(rows);
        assert(any(rows),'Site %d lacks RF-on-animal quartets.',site);
        monkeyMinusCrocodile(siteIndex,animal,:) = ...
            mean(difference(rows,:),1);
    end
    nUsed = sum(nQuartetsByRF(siteIndex,:));
    assert(nUsed==attention.siteTable.nQuartets(sourceRow), ...
        'RF quartet count differs for site %d.',site);
    onMonkey = reshape(monkeyMinusCrocodile(siteIndex,1,:),1,[]);
    onCroc = reshape(monkeyMinusCrocodile(siteIndex,2,:),1,[]);
    spatialTrace = (onMonkey*nQuartetsByRF(siteIndex,1)- ...
        onCroc*nQuartetsByRF(siteIndex,2))/nUsed;
    expected = attention.siteTable.muT(sourceRow)- ...
        attention.siteTable.muD(sourceRow);
    assert(abs(mean(spatialTrace(late))-expected)<1e-6, ...
        'Site %d spatial late effect is not reproduced.',site);
    if shapeRows(siteIndex)>0
        expectedShape = shape.siteResults.monkeyMinusCrocodileSD( ...
            shapeRows(siteIndex));
        assert(abs(mean(allQuartetDifference(siteIndex,late))- ...
            expectedShape)<1e-6, ...
            'Site %d shape late effect is not reproduced.',site);
    end
    fprintf('Comp4 IT shape-space comparison: site %d/%d\n', ...
        siteIndex,numel(sites));
end

sampleMs = median(diff(timeMs));
smoothSamples = max(1,round(opt.SmoothWindowMs/sampleMs));
if mod(smoothSamples,2)==0
    smoothSamples = smoothSamples+1;
end
monkeyRF = reshape(monkeyMinusCrocodile(:,1,:), ...
    numel(sites),nTimes);
crocRF = -reshape(monkeyMinusCrocodile(:,2,:), ...
    numel(sites),nTimes);
monkeyRF = smoothAndBaseline(monkeyRF,baseline,smoothSamples);
crocRF = smoothAndBaseline(crocRF,baseline,smoothSamples);
spatialMean = [mean(monkeyRF,1);mean(crocRF,1)];
spatialSEM = [std(monkeyRF,0,1);std(crocRF,0,1)]/sqrt(numel(sites));

matched = shapeRows>0 & ...
    shape.siteResults.preference(max(shapeRows,1))~="not significant";
matchedPreference = shape.siteResults.preference(shapeRows(matched));
matchedSites = sites(matched);
shapeComponent = (monkeyRF(matched,:)-crocRF(matched,:))/2;
spatialComponent = (monkeyRF(matched,:)+crocRF(matched,:))/2;
shapeSign = ones(numel(matchedSites),1);
shapeSign(matchedPreference=="crocodile") = -1;
shapeAligned = shapeComponent.*shapeSign;
assert(numel(matchedSites)>0 && ...
    all(isfinite(shapeAligned(:))) && ...
    all(isfinite(spatialComponent(:))), ...
    'Matched shape-space decomposition is incomplete.');

visibleState = 'off';
if opt.Visible
    visibleState = 'on';
end
spatialFig = figure('Color','w','Visible',visibleState, ...
    'Position',[80 80 1350 600], ...
    'Name','Comp4 IT RF attention time courses');
ax = axes(spatialFig);
hold(ax,'on');
colors = [0.80 0.22 0.18;0.16 0.42 0.72];
labels = {'RF on monkey','RF on crocodile'};
for animal = 1:2
    drawBand(ax,timeMs,spatialMean(animal,:), ...
        spatialSEM(animal,:),colors(animal,:));
    plot(ax,timeMs,spatialMean(animal,:), ...
        'Color',colors(animal,:),'LineWidth',2, ...
        'DisplayName',labels{animal});
end
decorateAxis(ax,timeMs);
ylabel(ax,'RF object attended - unattended (SD)');
title(ax,sprintf(['IT spatial attention | %d sites | ' ...
    '%d monkey-RF, %d crocodile-RF site-quartets'], ...
    numel(sites),sum(nQuartetsByRF(:,1)), ...
    sum(nQuartetsByRF(:,2))));
legend(ax,'Location','northwest');

matchedFig = figure('Color','w','Visible',visibleState, ...
    'Position',[80 80 1550 590], ...
    'Name','Comp4 IT matched shape-space components');
layout = tiledlayout(matchedFig,1,3,'Padding','compact', ...
    'TileSpacing','compact');
groupNames = ["all" "monkey" "crocodile"];
for group = 1:3
    rows = true(numel(matchedSites),1);
    if group>1
        rows = matchedPreference==groupNames(group);
    end
    ax = nexttile(layout,group);
    hold(ax,'on');
    shapeMean = mean(shapeAligned(rows,:),1);
    spaceMean = mean(spatialComponent(rows,:),1);
    shapeSEM = std(shapeAligned(rows,:),0,1)/sqrt(nnz(rows));
    spaceSEM = std(spatialComponent(rows,:),0,1)/sqrt(nnz(rows));
    drawBand(ax,timeMs,shapeMean,shapeSEM,colors(1,:));
    drawBand(ax,timeMs,spaceMean,spaceSEM,colors(2,:));
    plot(ax,timeMs,shapeMean,'Color',colors(1,:), ...
        'LineWidth',2,'DisplayName','Attended-animal component');
    plot(ax,timeMs,spaceMean,'Color',colors(2,:), ...
        'LineWidth',2,'DisplayName','RF-aligned component');
    decorateAxis(ax,timeMs);
    ylim(ax,[-0.2 0.42]);
    yline(ax,0,':','Color',[0.5 0.5 0.5], ...
        'HandleVisibility','off');
    ylabel(ax,'Component amplitude (SD)');
    title(ax,sprintf('%s preference | n=%d', ...
        upperFirst(groupNames(group)),nnz(rows)));
    if group==1
        legend(ax,'Location','northwest');
    end
end
title(layout,{['IT same-site decomposition of monkey-minus-' ...
    'crocodile attended responses'], ...
    sprintf(['13 sites significant in both late tests; ' ...
    '%g ms smoothing; SEM across sites'],opt.SmoothWindowMs)});

OUT = struct();
OUT.description = ['Spatial T-D traces for attention-significant IT sites, ' ...
    'and shape/space decomposition for sites significant in both ' ...
    'shape preference and spatial attention tests.'];
OUT.conditionCaveat = 'Attended object is always foreground.';
OUT.selectionCaveat = ['Both site selections use 300-500 ms, so late ' ...
    'separation is expected. Component timing is descriptive.'];
OUT.decomposition = ['Let M and C be monkey-minus-crocodile attended ' ...
    'responses with RF on monkey or crocodile. Shape=(M+C)/2; ' ...
    'space=(M-C)/2. Shape sign is aligned by the separate ' ...
    'all-quartet late preference label from these same data.'];
OUT.decompositionCaveat = ['These algebraic components are not pure ' ...
    'shape and spatial mechanisms: the two RF strata contain different ' ...
    'quartets, and attended object is always foreground.'];
OUT.timeMs = timeMs;
OUT.quartet = quartets;
OUT.spatialSites = sites;
OUT.nQuartetsByRF = nQuartetsByRF;
OUT.spatialMean = spatialMean;
OUT.spatialSEM = spatialSEM;
OUT.matchedSites = matchedSites;
OUT.matchedPreference = matchedPreference;
OUT.shapeAlignedBySite = shapeAligned;
OUT.spatialComponentBySite = spatialComponent;
OUT.smoothWindowMs = opt.SmoothWindowMs;
OUT.sourceShapeFile = shapeFile;
OUT.sourceAttentionFile = attentionFile;
if opt.SaveOutputs
    outputDir = char(opt.OutputDir);
    if isempty(outputDir)
        outputDir = fullfile(cfg.resultsRoot,'Comp4','attention');
    end
    if ~exist(outputDir,'dir')
        mkdir(outputDir);
    end
    stem = fullfile(outputDir,'comp4_IT_shape_space_timecourses');
    save([stem '.mat'],'OUT','-v7.3');
    print(spatialFig,[stem '_spatial.png'],'-dpng','-r180');
    print(matchedFig,[stem '_matched.png'],'-dpng','-r180');
    savefig(spatialFig,[stem '_spatial.fig']);
    savefig(matchedFig,[stem '_matched.fig']);
    fprintf('Saved IT shape-space time courses: %s\n',stem);
end
if ~opt.Visible
    close(spatialFig);
    close(matchedFig);
end
end

function trace = conditionMean(siteData,trialsByStimulus,stimuli)
trace = zeros(1,size(siteData,2));
for index = 1:2
    trace = trace+mean(siteData(trialsByStimulus{stimuli(index)},:), ...
        1,'omitnan')/2;
end
end

function trace = smoothAndBaseline(trace,baseline,nSamples)
trace = trace-mean(trace(:,baseline),2);
trace = movmean(trace,nSamples,2);
end

function decorateAxis(ax,timeMs)
xline(ax,0,'--','Color',[0.35 0.35 0.35], ...
    'HandleVisibility','off');
xline(ax,300,':','Color',[0.55 0.55 0.55], ...
    'HandleVisibility','off');
xlim(ax,[min(timeMs) max(timeMs)]);
grid(ax,'on');
box(ax,'off');
xlabel(ax,'Time from stimulus onset (ms)');
end

function drawBand(ax,x,center,sem,color)
fill(ax,[x fliplr(x)],[center-sem fliplr(center+sem)], ...
    color,'FaceAlpha',0.15,'EdgeColor','none', ...
    'HandleVisibility','off');
end

function label = upperFirst(value)
label = char(value);
label(1) = upper(label(1));
end
