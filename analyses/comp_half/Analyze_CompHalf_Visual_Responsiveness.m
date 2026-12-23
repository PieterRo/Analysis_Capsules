function OUT = Analyze_CompHalf_Visual_Responsiveness(varargin)
% Correct-trial visual responsiveness for the four CompHalf animals.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'ReferenceThreshold',0.7);
addParameter(p,'ChunkTrials',40);
parse(p,varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figuresDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figuresDir); mkdir(figuresDir); end

extras = fullfile(cfg.extrasRoot,'monkeyN');
sessionFile = fullfile(extras,'_logs', ...
    'ObjAtt_Shapes_comp_half_monkeyN_20230317_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
rfFile = fullfile(cfg.matDir,'THINGS_RF1s_N.mat');
geometryFiles = {fullfile(extras,'_logs','temp_figs.mat'), ...
    fullfile(extras,'_logs','temp_figs_half.mat')};
stimulusDir = fullfile(extras,'comp_half');
assert(isfile(sessionFile) && isfile(trialFile) && isfile(rfFile) && ...
    all(cellfun(@isfile,geometryFiles)) && isfolder(stimulusDir), ...
    'A CompHalf input is missing.');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
R = load(rfFile,'all_centrex','all_centrey');
G = load(geometryFiles{1},'temp_figures');
H = load(geometryFiles{2},'temp_figures');
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
tb = double(m.tb(1,:));
[nSites,nAllTrials,nTimes] = size(m,'ALLMUA');
conditions = double(S.ALLMAT);
nStimuli = size(conditions,1);
assert(nSites==1024 && nStimuli==596 && numel(tb)==nTimes && ...
    size(trialInfo,1)==nAllTrials && size(trialInfo,2)==12 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=nStimuli & ...
    trialInfo(:,1)==floor(trialInfo(:,1))) && ...
    all(max(abs(trialInfo(:,1:9)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    all(ismember(unique(trialInfo(:,10)),[-1 1])), ...
    'Trial conditions, outcomes, or raw dimensions are invalid.');
stimulus = trialInfo(:,1);
include = trialInfo(:,10)==1;
nTrials = accumarray(stimulus(include),1,[nStimuli 1]);
timeWindows = [-200 0;40 240;300 500];
windowSamples = cell(3,1);
sampledTimeWindows = nan(3,2);
for w = 1:3
    windowSamples{w} = find(tb>=timeWindows(w,1) & ...
        tb<=timeWindows(w,2));
    assert(~isempty(windowSamples{w}),'A response window is empty.');
    sampledTimeWindows(w,:) = tb(windowSamples{w}([1 end]));
end

responseFile = fullfile(metadataDir, ...
    'comp_half_responses_3window_raw_N.mat');
if isfile(responseFile)
    C = load(responseFile,'CACHE');
    CACHE = C.CACHE;
    assert(strcmp(CACHE.sourceTrialFile,trialFile) && ...
        CACHE.nAllTrials==nAllTrials && ...
        isequal(CACHE.timeWindows,timeWindows) && ...
        isequal(CACHE.nTrials,nTrials), ...
        'The existing CompHalf response cache is incompatible.');
else
    sumAct = zeros(nSites,nStimuli,3);
    sumSqAct = zeros(nSites,nStimuli,3);
    nObservations = zeros(nSites,nStimuli,3,'uint16');
    for first = 1:opt.ChunkTrials:nAllTrials
        last = min(nAllTrials,first+opt.ChunkTrials-1);
        trials = first:last;
        selected = include(trials);
        if ~any(selected); continue; end
        block = double(m.ALLMUA(:,trials,:));
        block = block(:,selected,:);
        stimulusChunk = stimulus(trials(selected));
        levels = unique(stimulusChunk);
        for w = 1:3
            segment = block(:,:,windowSamples{w});
            trialMean = mean(segment,3,'omitnan');
            trialMeanSq = mean(segment.^2,3,'omitnan');
            for li = 1:numel(levels)
                stim = levels(li);
                use = stimulusChunk==stim;
                values = trialMean(:,use);
                squared = trialMeanSq(:,use);
                sumAct(:,stim,w) = sumAct(:,stim,w)+ ...
                    sum(values,2,'omitnan');
                sumSqAct(:,stim,w) = sumSqAct(:,stim,w)+ ...
                    sum(squared,2,'omitnan');
                nObservations(:,stim,w) = nObservations(:,stim,w)+ ...
                    uint16(sum(isfinite(values),2));
            end
        end
        if mod(first-1,400)<opt.ChunkTrials
            fprintf('CompHalf response trials %d/%d\n',last,nAllTrials);
        end
    end
    denominator = double(nObservations);
    meanAct = sumAct./denominator;
    meanSqAct = sumSqAct./denominator;
    meanAct(denominator==0) = NaN;
    meanSqAct(denominator==0) = NaN;
    CACHE = struct('meanAct',meanAct,'meanSqAct',meanSqAct, ...
        'nObservations',nObservations,'nTrials',nTrials, ...
        'nAllTrials',nAllTrials,'nIncludedTrials',nnz(include), ...
        'timeWindows',timeWindows, ...
        'sampledTimeWindows',sampledTimeWindows, ...
        'sourceTrialFile',trialFile,'onlyCorrect',true, ...
        'signalSource','raw ALLMUA');
    save(responseFile,'CACHE','-v7.3');
end

xRF = double(R.all_centrex(:));
yRF = double(R.all_centrey(:));
assert(numel(xRF)==nSites && numel(yRF)==nSites, ...
    'RF map does not contain all sites.');
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF>=-512 & xRF<=512 & yRF>=-384 & yRF<=384;
visibleClass = zeros(nSites,nStimuli,'uint8');
reconstructionIoU = nan(149,1);
quartetType = zeros(149,1);
for q = 1:149
    stimuli = 4*(q-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7 9])== ...
        rows(1,[2 3 5 6 7 9]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Unexpected quartet structure at %d.',q);
    type = 1+rows(1,9);
    assert(ismember(type,[1 2]),'Invalid quartet type.');
    quartetType(q) = type;
    pair = objects{type};
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    [transforms,~] = recover_comp4_object_transforms( ...
        pair,rows(1,:),coordinates);
    on = cell(1,2);
    predictedMask = false(768,1024);
    for c = 1:2
        xy = apply_comp4_similarity( ...
            [double(pair{c}.X(:)),double(pair{c}.Y(:))], ...
            transforms{c});
        on{c} = inBounds & inpolygon(xRF,yRF,xy(:,1),xy(:,2));
        predictedMask = predictedMask | poly2mask( ...
            512+xy(:,1),384-xy(:,2),768,1024);
    end
    firstImage = imread(fullfile(stimulusDir, ...
        sprintf('%03d.bmp',stimuli(1))));
    secondImage = imread(fullfile(stimulusDir, ...
        sprintf('%03d.bmp',stimuli(2))));
    observedMask = all(firstImage==secondImage,3);
    reconstructionIoU(q) = nnz(predictedMask & observedMask)/ ...
        nnz(predictedMask | observedMask);
    assert(reconstructionIoU(q)>0.95, ...
        'Poor object reconstruction in quartet %d.',q);
    for j = 1:4
        frontClass = rows(j,5);
        if rows(j,4)==1; frontClass = 3-frontClass; end
        visible = zeros(nSites,1,'uint8');
        visible(on{1} & ~on{2}) = uint8(2*type-1);
        visible(on{2} & ~on{1}) = uint8(2*type);
        visible(on{1} & on{2}) = uint8(2*type-2+frontClass);
        visible(~inBounds) = 5;
        visibleClass(:,stimuli(j)) = visible;
    end
end
assert(nnz(quartetType==1)==80 && nnz(quartetType==2)==69, ...
    'Unexpected intact/chimera quartet counts.');
visibilityFile = fullfile(metadataDir, ...
    'comp_half_rf_visible_object_N.mat');
VIS = struct('visibleClass',visibleClass,'inBounds',inBounds, ...
    'xRF',xRF,'yRF',yRF,'quartetType',quartetType, ...
    'reconstructionIoU',reconstructionIoU, ...
    'sourceRFFile',rfFile,'sourceSessionFile',sessionFile, ...
    'rfProvenanceNote',['Shared Nilson RF map; independent March 2023 ' ...
    'RF-position and channel-order validation remains needed.']);
save(visibilityFile,'VIS','-v7.3');

weights = double(CACHE.nObservations(:,:,1));
means = CACHE.meanAct(:,:,1);
squares = CACHE.meanSqAct(:,:,1);
valid = weights>0 & isfinite(means) & isfinite(squares);
weights(~valid) = 0;
means(~valid) = 0;
squares(~valid) = 0;
nSpont = sum(weights,2);
muSpont = sum(weights.*means,2)./nSpont;
secondMoment = sum(weights.*squares,2)./nSpont;
sdSpont = sqrt(max(0,secondMoment-muSpont.^2).* ...
    nSpont./(nSpont-1));
sdSpont(nSpont<=1) = NaN;
objectNames = {'crocodile','monkey','cronkey','moncodile'};
scores = nan(nSites,8);
groupNTrials = zeros(nSites,8);
for c = 1:4
    mask = visibleClass==c;
    for w = 1:2
        column = 2*(c-1)+w;
        values = CACHE.meanAct(:,:,w+1);
        weight = double(CACHE.nObservations(:,:,w+1));
        good = mask & weight>0 & isfinite(values);
        weight(~good) = 0;
        values(~good) = 0;
        groupNTrials(:,column) = sum(weight,2);
        mu = sum(weight.*values,2)./groupNTrials(:,column);
        scores(:,column) = (mu-muSpont)./sdSpont;
    end
end
maxEight = max(scores,[],2,'omitnan');
maxEight(all(~isfinite(scores),2)) = NaN;
[~,bestIndex] = max(scores,[],2,'omitnan');
conditionNames = strings(8,1);
for c = 1:4
    conditionNames(2*c-1) = string(objectNames{c})+" early";
    conditionNames(2*c) = string(objectNames{c})+" late";
end
bestCondition = conditionNames(bestIndex);
bestCondition(~isfinite(maxEight)) = "none";

itSites = (769:1024).';
quartetScores = nan(numel(itSites),149,2);
quartetNTrials = zeros(numel(itSites),149,2);
for q = 1:149
    stimuli = 4*(q-1)+(1:4);
    for w = 1:2
        values = double(CACHE.meanAct(itSites,stimuli,w+1));
        weight = double(CACHE.nObservations(itSites,stimuli,w+1));
        good = weight>0 & isfinite(values);
        values(~good) = 0;
        weight(~good) = 0;
        quartetNTrials(:,q,w) = sum(weight,2);
        mu = sum(weight.*values,2)./quartetNTrials(:,q,w);
        quartetScores(:,q,w) = (mu-muSpont(itSites))./sdSpont(itSites);
    end
end
flat = reshape(quartetScores,numel(itSites),[]);
maxITQuartet = max(flat,[],2,'omitnan');
maxITQuartet(all(~isfinite(flat),2)) = NaN;
[~,bestITIndex] = max(flat,[],2,'omitnan');
bestITQuartet = mod(bestITIndex-1,149)+1;
bestITWindow = ceil(bestITIndex/149);
bestITQuartet(~isfinite(maxITQuartet)) = NaN;
bestITWindow(~isfinite(maxITQuartet)) = NaN;

area = repmat("unknown",nSites,1);
area(1:512) = "V1";
area(513:768) = "V4";
area(769:1024) = "IT";
itQuartetMax = nan(nSites,1);
itQuartetMax(itSites) = maxITQuartet;
siteTable = table((1:nSites).',area,inBounds,muSpont, ...
    sdSpont,nSpont,maxEight,bestCondition,itQuartetMax, ...
    'VariableNames',{'site','area','hasInBoundsRF','muSpont', ...
    'sdSpont','nSpontObservations','maxEight','bestCondition', ...
    'itQuartetMax'});
areaNames = ["V1";"V4";"IT"];
nAreaSites = [512;256;256];
nInBoundsRF = zeros(3,1);
nValidEight = zeros(3,1);
nAboveReference = zeros(3,1);
medianMaxEight = nan(3,1);
for a = 1:3
    sel = area==areaNames(a);
    nInBoundsRF(a) = nnz(sel & inBounds);
    nValidEight(a) = nnz(sel & isfinite(maxEight));
    nAboveReference(a) = nnz(sel & maxEight>opt.ReferenceThreshold);
    medianMaxEight(a) = median(maxEight(sel),'omitnan');
end
summary = table(areaNames,nAreaSites,nInBoundsRF, ...
    nValidEight,nAboveReference,medianMaxEight);
OUT = struct('siteTable',siteTable,'summary',summary, ...
    'objectNames',{objectNames},'objectWindowScores',scores, ...
    'objectWindowNTrials',groupNTrials, ...
    'itQuartetScores',quartetScores, ...
    'itQuartetNTrials',quartetNTrials, ...
    'itMaxQuartet',maxITQuartet, ...
    'itBestQuartet',bestITQuartet, ...
    'itBestQuartetWindow',bestITWindow, ...
    'referenceThreshold',opt.ReferenceThreshold, ...
    'timeWindows',timeWindows, ...
    'sampledTimeWindows',sampledTimeWindows, ...
    'sourceResponseFile',responseFile, ...
    'sourceVisibilityFile',visibilityFile, ...
    'rfProvenanceNote',VIS.rfProvenanceNote);
resultFile = fullfile(metadataDir, ...
    'comp_half_visual_responsiveness_object_windows_N.mat');
save(resultFile,'OUT','-v7.3');

allValues = [maxEight;maxITQuartet];
allValues = allValues(isfinite(allValues));
assert(~isempty(allValues),'No finite responsiveness scores.');
maximum = max(7.25,ceil(max(allValues)*4)/4+0.25);
binEdges = -0.5:0.25:maximum;
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1440 900], ...
    'Name','CompHalf visual responsiveness');
layout = tiledlayout(h,2,2,'Padding','compact', ...
    'TileSpacing','compact');
areaColors = [0.20 0.48 0.69;0.16 0.56 0.45; ...
    0.77 0.42 0.24];
for a = 1:3
    ax = nexttile(layout,a);
    values = maxEight(area==areaNames(a));
    values = values(isfinite(values));
    histogram(ax,values,'BinEdges',binEdges, ...
        'Normalization','probability', ...
        'FaceColor',areaColors(a,:),'EdgeColor','none');
    hold(ax,'on');
    xline(ax,opt.ReferenceThreshold,'--', ...
        'Color',[0.28 0.28 0.28],'LineWidth',1.2);
    title(ax,sprintf('%s: %d sites, %d above %.1f', ...
        areaNames(a),numel(values), ...
        nnz(values>opt.ReferenceThreshold),opt.ReferenceThreshold));
    xlabel(ax,'Maximum of eight visible-animal scores (spontaneous SD)');
    ylabel(ax,'Fraction of sites');
    xlim(ax,binEdges([1 end])); grid(ax,'on');
    ax.XGrid = 'off'; box(ax,'off');
end
ax = nexttile(layout,4);
values = maxITQuartet(isfinite(maxITQuartet));
histogram(ax,values,'BinEdges',binEdges, ...
    'Normalization','probability', ...
    'FaceColor',[0.45 0.49 0.57],'EdgeColor','none');
hold(ax,'on');
xline(ax,opt.ReferenceThreshold,'--', ...
    'Color',[0.28 0.28 0.28],'LineWidth',1.2);
title(ax,sprintf('IT: %d sites, %d above %.1f (149 quartets x 2 windows)', ...
    numel(values),nnz(values>opt.ReferenceThreshold), ...
    opt.ReferenceThreshold));
xlabel(ax,'Quartet-based maximum (spontaneous SD)');
ylabel(ax,'Fraction of sites');
xlim(ax,binEdges([1 end])); grid(ax,'on');
ax.XGrid = 'off'; box(ax,'off');
title(layout,'CompHalf visual responsiveness | correct trials', ...
    'FontWeight','bold');
figureFile = fullfile(figuresDir, ...
    'comp_half_visual_responsiveness_object_and_IT_quartet_histograms.png');
print(h,figureFile,'-dpng','-r220');
close(h);
fprintf('CompHalf: %d/%d correct trials; min silhouette IoU %.4f.\n', ...
    nnz(include),nAllTrials,min(reconstructionIoU));
disp(summary);
fprintf('IT quartet >%.1f: %d/%d sites.\n', ...
    opt.ReferenceThreshold,nnz(maxITQuartet>opt.ReferenceThreshold), ...
    nnz(isfinite(maxITQuartet)));
fprintf('Saved %s\n',figureFile);
end
