function OUT = Analyze_Figaro_CompBack100_Visual_Responsiveness(varargin)
% Correct-trial Figaro CompBack100 responsiveness with best-quartet IT.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'Threshold',0.5);
addParameter(p,'ChunkTrials',40);
parse(p,varargin{:});
opt = p.Results;

sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_monkeyF_20240429_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
rfFile = fullfile(cfg.matDir,'THINGS_RF1s_F.mat');
templateFile = fullfile(cfg.extrasRoot,'monkeyN','_logs','temp_figs.mat');
assert(all(cellfun(@isfile,{sessionFile,trialFile,rfFile,templateFile})), ...
    'A Figaro CompBack100 input is missing.');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
R = load(rfFile,'all_centrex','all_centrey');
G = load(templateFile,'temp_figures');
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
conditions = double(S.ALLMAT);
tb = double(m.tb(1,:));
[nSites,nAllTrials,nTimes] = size(m,'ALLMUA');
nStimuli = size(conditions,1);
assert(nSites==1024 && nStimuli==120 && ...
    numel(tb)==nTimes && size(trialInfo,1)==nAllTrials && ...
    size(trialInfo,2)==10 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=nStimuli & ...
    trialInfo(:,1)==floor(trialInfo(:,1))) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    all(trialInfo(:,9)==1), ...
    'Figaro trials do not match the 120 logged conditions.');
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

metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
responseFile = fullfile(metadataDir, ...
    'figaro_comp_back100_responses_3window_raw.mat');
if isfile(responseFile)
    C = load(responseFile,'CACHE');
    CACHE = C.CACHE;
    assert(strcmp(CACHE.sourceTrialFile,trialFile) && ...
        CACHE.nAllTrials==nAllTrials && ...
        isequal(CACHE.timeWindows,timeWindows) && ...
        isequal(CACHE.nTrials,nTrials), ...
        'Existing Figaro response cache is incompatible.');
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
            fprintf('Figaro CompBack100 response trials %d/%d\n',last,nAllTrials);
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
    'RF map does not contain all sites.');
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF>=-512 & xRF<=512 & yRF>=-384 & yRF<=384;
visibleClass = zeros(nSites,nStimuli,'uint8');
for quartet = 1:30
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Unexpected quartet structure at %d.',quartet);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    [transforms,~] = recover_comp4_object_transforms( ...
        objects,rows(1,:),coordinates);
    on = cell(1,2);
    for c = 1:2
        xy = apply_comp4_similarity( ...
            [double(objects{c}.X(:)),double(objects{c}.Y(:))], ...
            transforms{c});
        assert(all(abs(xy(:,1))<=512+1e-5) && ...
            all(abs(xy(:,2))<=384+1e-5), ...
            'Inferred animal %d leaves the display in quartet %d.', ...
            c,quartet);
        on{c} = inBounds & inpolygon(xRF,yRF,xy(:,1),xy(:,2));
    end
    for j = 1:4
        frontClass = rows(j,5);
        if rows(j,4)==1; frontClass = 3-frontClass; end
        visible = zeros(nSites,1,'uint8');
        visible(on{1} & ~on{2}) = 1;
        visible(on{2} & ~on{1}) = 2;
        visible(on{1} & on{2}) = uint8(frontClass);
        visible(~inBounds) = 3;
        visibleClass(:,stimuli(j)) = visible;
    end
end

weights = double(CACHE.nObservations(:,:,1));
means = CACHE.meanAct(:,:,1);
squares = CACHE.meanSqAct(:,:,1);
good = weights>0 & isfinite(means) & isfinite(squares);
weights(~good) = 0;
means(~good) = 0;
squares(~good) = 0;
nSpont = sum(weights,2);
muSpont = sum(weights.*means,2)./nSpont;
secondMoment = sum(weights.*squares,2)./nSpont;
sdSpont = sqrt(max(0,secondMoment-muSpont.^2).* ...
    nSpont./(nSpont-1));
sdSpont(nSpont<=1) = NaN;

objectScores = nan(nSites,4);
for c = 1:2
    mask = visibleClass==c;
    for w = 1:2
        column = 2*(c-1)+w;
        values = CACHE.meanAct(:,:,w+1);
        weight = double(CACHE.nObservations(:,:,w+1));
        good = mask & weight>0 & isfinite(values);
        weight(~good) = 0;
        values(~good) = 0;
        mu = sum(weight.*values,2)./sum(weight,2);
        objectScores(:,column) = (mu-muSpont)./sdSpont;
    end
end
maxFour = max(objectScores,[],2,'omitnan');
maxFour(all(~isfinite(objectScores),2)) = NaN;

itSites = (769:1024).';
quartetScores = nan(numel(itSites),30,2);
for quartet = 1:30
    stimuli = 4*(quartet-1)+(1:4);
    for w = 1:2
        values = CACHE.meanAct(itSites,stimuli,w+1);
        weight = double(CACHE.nObservations(itSites,stimuli,w+1));
        good = weight>0 & isfinite(values);
        values(~good) = 0;
        weight(~good) = 0;
        mu = sum(weight.*values,2)./sum(weight,2);
        quartetScores(:,quartet,w) = (mu-muSpont(itSites))./ ...
            sdSpont(itSites);
    end
end
flat = reshape(quartetScores,numel(itSites),[]);
maxITQuartet = max(flat,[],2,'omitnan');
maxITQuartet(all(~isfinite(flat),2)) = NaN;
[~,bestIndex] = max(flat,[],2,'omitnan');
bestITQuartet = mod(bestIndex-1,30)+1;
bestITWindow = ceil(bestIndex/30);
bestITQuartet(~isfinite(maxITQuartet)) = NaN;
bestITWindow(~isfinite(maxITQuartet)) = NaN;

included = false(nSites,1);
included(1:768) = maxFour(1:768)>opt.Threshold;
included(itSites) = maxITQuartet>opt.Threshold;
included(analysis_excluded_sites('F')) = false;
area = repmat("unknown",nSites,1);
area(1:512) = "V1";
area(513:768) = "V4";
area(itSites) = "IT";
itQuartetMax = nan(nSites,1);
itQuartetMax(itSites) = maxITQuartet;
siteTable = table((1:nSites).',area,inBounds,maxFour, ...
    itQuartetMax,sdSpont,included, ...
    'VariableNames',{'site','area','hasInBoundsRF','maxFour', ...
    'itQuartetMax','sdSpont','included'});
areaNames = ["V1";"V4";"IT"];
nValid = [nnz(isfinite(maxFour(1:512))); ...
    nnz(isfinite(maxFour(513:768)));nnz(isfinite(maxITQuartet))];
nSelected = [nnz(included(1:512));nnz(included(513:768)); ...
    nnz(included(itSites))];
summary = table(areaNames,[512;256;256],nValid,nSelected, ...
    'VariableNames',{'area','nSites','nValid','nSelected'});

OUT = struct('siteTable',siteTable,'summary',summary, ...
    'visibleClass',visibleClass,'objectWindowScores',objectScores, ...
    'itQuartetScores',quartetScores,'itMaxQuartet',maxITQuartet, ...
    'itBestQuartet',bestITQuartet,'itBestQuartetWindow',bestITWindow, ...
    'threshold',opt.Threshold,'timeWindows',timeWindows, ...
    'sampledTimeWindows',sampledTimeWindows, ...
    'sourceResponseFile',responseFile,'sourceRFFile',rfFile, ...
    'sourceSessionFile',sessionFile,'sourceGeometryFile',templateFile, ...
    'bitmapValidated',false,'rfOnAnimalProvisional',true, ...
    'rfProvenanceNote',['V1/V4 RF-on-visible-animal masks use ' ...
    'Nilson canonical outlines and inferred Figaro transforms. ' ...
    'IT best-quartet selection is independent of inferred geometry.']);
resultFile = fullfile(metadataDir, ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
save(resultFile,'OUT','-v7.3');

allValues = [maxFour(1:768);maxITQuartet];
allValues = allValues(isfinite(allValues));
binEdges = -0.5:0.25:max(7.25,ceil(max(allValues)*4)/4+0.25);
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1500 520], ...
    'Name','Figaro CompBack100 visual responsiveness');
layout = tiledlayout(h,1,3,'Padding','compact', ...
    'TileSpacing','compact');
colors = [0.20 0.48 0.69;0.16 0.56 0.45;0.77 0.42 0.24];
valuesByArea = {maxFour(1:512),maxFour(513:768),maxITQuartet};
for a = 1:3
    ax = nexttile(layout,a);
    values = valuesByArea{a};
    values = values(isfinite(values));
    histogram(ax,values,'BinEdges',binEdges, ...
        'Normalization','probability', ...
        'FaceColor',colors(a,:),'EdgeColor','none');
    hold(ax,'on');
    xline(ax,opt.Threshold,'--','Color',[0.25 0.25 0.25]);
    title(ax,sprintf('%s: %d valid, %d above %.1f', ...
        areaNames(a),numel(values),nnz(values>opt.Threshold), ...
        opt.Threshold));
    xlabel(ax,'Max response / spontaneous SD');
    ylabel(ax,'Fraction of sites');
    xlim(ax,binEdges([1 end]));
    grid(ax,'on');ax.XGrid = 'off';box(ax,'off');
end
title(layout,{ ...
    'Figaro CompBack100 visual responsiveness | correct trials', ...
    'V1/V4: provisional RF masks; IT: best of 30 quartets x 2 windows'}, ...
    'FontWeight','bold');
figureFile = fullfile(figureDir, ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.png');
print(h,figureFile,'-dpng','-r180');
close(h);
disp(summary);
fprintf('Saved %s and %s\n',resultFile,figureFile);
end
