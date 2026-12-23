function OUT = Analyze_Figaro_CompHalf_Visual_Responsiveness(varargin)
% Correct-trial CompHalf SNR with inferred RF-on-animal masks for Figaro.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'Threshold',0.5);
addParameter(p,'ChunkTrials',40);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end

sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_half', ...
    'ObjAtt_Shapes_comp_half_monkeyF_20240501_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
rfFile = fullfile(cfg.matDir,'THINGS_RF1s_F.mat');
templateDir = fullfile(cfg.extrasRoot,'monkeyN','_logs');
intactFile = fullfile(templateDir,'temp_figs.mat');
chimeraFile = fullfile(templateDir,'temp_figs_half.mat');
assert(all(cellfun(@isfile,{sessionFile,trialFile,rfFile, ...
    intactFile,chimeraFile})),'A Figaro CompHalf input is missing.');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
R = load(rfFile,'all_centrex','all_centrey');
G = load(intactFile,'temp_figures');
H = load(chimeraFile,'temp_figures');
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
conditions = double(S.ALLMAT);
tb = double(m.tb(1,:));
[nSites,nAllTrials,nTimes] = size(m,'ALLMUA');
nStimuli = size(conditions,1);
assert(nSites==1024 && nStimuli==228 && numel(tb)==nTimes && ...
    size(trialInfo,1)==nAllTrials && size(trialInfo,2)==11 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=nStimuli & ...
    trialInfo(:,1)==floor(trialInfo(:,1))) && ...
    all(max(abs(trialInfo(:,1:9)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    all(trialInfo(:,10)==1), ...
    'Trial metadata or raw array does not match the session log.');
stimulus = trialInfo(:,1);
nTrials = accumarray(stimulus,1,[nStimuli 1]);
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
    'figaro_comp_half_responses_3window_raw.mat');
if isfile(responseFile)
    C = load(responseFile,'CACHE');
    CACHE = C.CACHE;
    assert(strcmp(CACHE.sourceTrialFile,trialFile) && ...
        CACHE.nAllTrials==nAllTrials && ...
        isequal(CACHE.timeWindows,timeWindows) && ...
        isequal(CACHE.nTrials,nTrials), ...
        'Existing response cache is incompatible.');
else
    sumAct = zeros(nSites,nStimuli,3);
    sumSqAct = zeros(nSites,nStimuli,3);
    nObservations = zeros(nSites,nStimuli,3,'uint16');
    for first = 1:opt.ChunkTrials:nAllTrials
        last = min(nAllTrials,first+opt.ChunkTrials-1);
        trials = first:last;
        block = double(m.ALLMUA(:,trials,:));
        stimulusChunk = stimulus(trials);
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
            fprintf('Figaro CompHalf response trials %d/%d\n',last,nAllTrials);
        end
    end
    denominator = double(nObservations);
    meanAct = sumAct./denominator;
    meanSqAct = sumSqAct./denominator;
    meanAct(denominator==0) = NaN;
    meanSqAct(denominator==0) = NaN;
    CACHE = struct('meanAct',meanAct,'meanSqAct',meanSqAct, ...
        'nObservations',nObservations,'nTrials',nTrials, ...
        'nAllTrials',nAllTrials,'timeWindows',timeWindows, ...
        'sampledTimeWindows',sampledTimeWindows, ...
        'sourceTrialFile',trialFile,'onlyCorrect',true, ...
        'signalSource','raw ALLMUA');
    save(responseFile,'CACHE','-v7.3');
end

xRF = double(R.all_centrex(:));
yRF = double(R.all_centrey(:));
assert(numel(xRF)==nSites && numel(yRF)==nSites, ...
    'RF map does not contain all 1024 sites.');
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF>=-512 & xRF<=512 & yRF>=-384 & yRF<=384;
visibleClass = zeros(nSites,nStimuli,'uint8');
quartetType = zeros(57,1);
for q = 1:57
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
    for c = 1:2
        xy = apply_comp4_similarity( ...
            [double(pair{c}.X(:)),double(pair{c}.Y(:))], ...
            transforms{c});
        on{c} = inBounds & inpolygon(xRF,yRF,xy(:,1),xy(:,2));
    end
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
assert(nnz(quartetType==1)==30 && nnz(quartetType==2)==27, ...
    'Unexpected intact/chimera quartet counts.');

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

area = figaro_comp_half_area_map();
itSites = find(area=="IT");
quartetScores = nan(numel(itSites),57,2);
quartetNTrials = zeros(numel(itSites),57,2);
for q = 1:57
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
bestITQuartet = mod(bestITIndex-1,57)+1;
bestITWindow = ceil(bestITIndex/57);
bestITQuartet(~isfinite(maxITQuartet)) = NaN;
bestITWindow(~isfinite(maxITQuartet)) = NaN;

itQuartetMax = nan(nSites,1);
itQuartetMax(itSites) = maxITQuartet;
included = maxEight>opt.Threshold;
included(itSites) = included(itSites) | ...
    maxITQuartet>opt.Threshold;
included(analysis_excluded_sites('F')) = false;
siteTable = table((1:nSites).',area,inBounds,muSpont, ...
    sdSpont,nSpont,maxEight,itQuartetMax,included, ...
    'VariableNames',{'site','area','hasInBoundsRF','muSpont', ...
    'sdSpont','nSpontObservations','maxEight','itQuartetMax', ...
    'included'});
areaNames = ["V1";"V4";"IT"];
nAreaSites = zeros(3,1);
nValidEight = zeros(3,1);
nAboveThreshold = zeros(3,1);
nIncluded = zeros(3,1);
nInBoundsRF = zeros(3,1);
for a = 1:3
    sel = area==areaNames(a);
    nAreaSites(a) = nnz(sel);
    nInBoundsRF(a) = nnz(sel & inBounds);
    nValidEight(a) = nnz(sel & isfinite(maxEight));
    nAboveThreshold(a) = nnz(sel & maxEight>opt.Threshold);
    nIncluded(a) = nnz(sel & included);
end
summary = table(areaNames,nAreaSites,nInBoundsRF, ...
    nValidEight,nAboveThreshold,nIncluded);
OUT = struct('siteTable',siteTable,'summary',summary, ...
    'visibleClass',visibleClass,'quartetType',quartetType, ...
    'inBounds',inBounds, ...
    'objectWindowScores',scores,'objectWindowNTrials',groupNTrials, ...
    'itQuartetSites',itSites,'itQuartetScores',quartetScores, ...
    'itQuartetNTrials',quartetNTrials, ...
    'itMaxQuartet',maxITQuartet, ...
    'itBestQuartet',bestITQuartet, ...
    'itBestQuartetWindow',bestITWindow, ...
    'threshold',opt.Threshold,'timeWindows',timeWindows, ...
    'sampledTimeWindows',sampledTimeWindows, ...
    'sourceResponseFile',responseFile, ...
    'sourceRFFile',rfFile,'sourceSessionFile',sessionFile, ...
    'sourceGeometryFiles',{{intactFile,chimeraFile}}, ...
    'bitmapValidated',false, ...
    'rfOnAnimalProvisional',true, ...
    'rfProvenanceNote',['The Figaro bitmap files are unavailable locally. ' ...
    'RF-on-animal classification uses Nilson canonical polygons and ' ...
    'inferred Figaro transforms; V1/V4 and eight-window IT counts ' ...
    'must be verified against Figaro bitmaps. Quartet IT is independent ' ...
    'of this inferred geometry.']);
resultFile = fullfile(metadataDir, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
save(resultFile,'OUT','-v7.3');

allValues = [maxEight;maxITQuartet];
allValues = allValues(isfinite(allValues));
assert(~isempty(allValues),'No finite responsiveness scores.');
maximum = max(7.25,ceil(max(allValues)*4)/4+0.25);
binEdges = -0.5:0.25:maximum;
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1440 900], ...
    'Name','Figaro CompHalf visual responsiveness');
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
    xline(ax,opt.Threshold,'--', ...
        'Color',[0.28 0.28 0.28],'LineWidth',1.2);
    title(ax,sprintf('%s: %d sites, %d above %.1f', ...
        areaNames(a),numel(values), ...
        nnz(values>opt.Threshold),opt.Threshold));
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
xline(ax,opt.Threshold,'--', ...
    'Color',[0.28 0.28 0.28],'LineWidth',1.2);
title(ax,sprintf('IT: %d sites, %d above %.1f (57 quartets x 2 windows)', ...
    numel(values),nnz(values>opt.Threshold),opt.Threshold));
xlabel(ax,'Quartet-based maximum (spontaneous SD)');
ylabel(ax,'Fraction of sites');
xlim(ax,binEdges([1 end])); grid(ax,'on');
ax.XGrid = 'off'; box(ax,'off');
title(layout,{ ...
    'Figaro CompHalf visual responsiveness | correct trials', ...
    'RF-on-animal panels use inferred geometry; IT quartet panel does not'}, ...
    'FontWeight','bold');
figureFile = fullfile(figureDir, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.png');
print(h,figureFile,'-dpng','-r220');
close(h);
disp(summary);
fprintf('IT quartet >%.1f: %d/%d sites.\n', ...
    opt.Threshold,nnz(maxITQuartet>opt.Threshold), ...
    nnz(isfinite(maxITQuartet)));
fprintf('Saved %s\n',figureFile);
end
