function OUT = Analyze_Comp4_Color_Preference_Histograms(varargin)
%ANALYZE_COMP4_COLOR_PREFERENCE_HISTOGRAMS Paired RF-color tuning by area.
% Each complete quartet contains two yellow/purple swaps, one per attended
% animal. Only RFs on exactly one animal contribute to the primary result.

p = inputParser;
p.addParameter('SNRThreshold',0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinimumTrialsPerStimulus',2, ...
    @(x) isnumeric(x) && isscalar(x) && x>=2 && x==floor(x));
p.addParameter('PermutationSamples',20000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=100 && x==floor(x));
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
    'Missing Comp4 response, selection, or RF metadata.');
ResponseData = load(responseFile,'OUT');
SelectionData = load(selectionFile,'resultToSave');
RFData = load(rfFile,'OUT');
R = ResponseData.OUT;
selection = SelectionData.resultToSave.siteTable;
Tall = RFData.OUT.Tall_Comp4;
assert(isequal(double(R.timeWindows),[-200 0;40 240;300 500]) && ...
    size(R.meanAct,1)==1024 && size(R.meanAct,2)==320 && ...
    numel(Tall)==320,'Unexpected Comp4 response or RF dimensions.');

areaNames = ["V1" "V4" "IT"];
windows = [2 3];
windowNames = ["Early (40-240 ms)" "Late (300-500 ms)"];
windowKeys = ["early" "late"];
selected = ismember(string(selection.area),areaNames) & ...
    isfinite(selection.bestColorSeparated) & ...
    selection.bestColorSeparated>opt.SNRThreshold & ...
    isfinite(selection.sdSpont) & selection.sdSpont>0;
sites = double(selection.site(selected));
areas = string(selection.area(selected));
nSites = numel(sites);
assert(nSites>0,'No Comp4 sites passed the visual SNR threshold.');
trialCounts = double(R.nTrials(:));
eligible = find(all(reshape(trialCounts,4,80)>= ...
    opt.MinimumTrialsPerStimulus,1));
nQuartets = numel(eligible);
assert(nQuartets>=20,'Too few complete Comp4 quartets.');

yellowByQuartet = nan(nSites,nQuartets,2);
purpleByQuartet = nan(nSites,nQuartets,2);
pairCount = zeros(nSites,nQuartets,2);
exclusiveRF = false(nSites,nQuartets);
for index = 1:nQuartets
    quartet = eligible(index);
    stimuli = 4*(quartet-1)+(1:4);
    attended = string({Tall(stimuli).attendedObject});
    assert(nnz(attended=="monkey")==2 && ...
        nnz(attended=="crocodile")==2, ...
        'Quartet %d lacks two stimuli per attended animal.',quartet);
    T = Tall(stimuli(1)).T;
    exclusiveRF(:,index) = xor( ...
        logical(T.onMonkey(sites)),logical(T.onCrocodile(sites)));
    for object = ["monkey" "crocodile"]
        members = stimuli(attended==object);
        for row = find(exclusiveRF(:,index)).'
            site = sites(row);
            colors = strings(1,2);
            for condition = 1:2
                colors(condition) = string( ...
                    Tall(members(condition)).T.visibleColorAtRF(site));
            end
            assert(nnz(colors=="yellow")==1 && ...
                nnz(colors=="purple")==1, ...
                ['Quartet %d site %d is not a within-attended-object ' ...
                 'visible-color swap.'],quartet,site);
            yellowStimulus = members(colors=="yellow");
            purpleStimulus = members(colors=="purple");
            for windowIndex = 1:2
                window = windows(windowIndex);
                y = double(R.meanAct(site,yellowStimulus,window));
                purple = double(R.meanAct(site,purpleStimulus,window));
                if isfinite(y) && isfinite(purple)
                    pairCount(row,index,windowIndex) = ...
                        pairCount(row,index,windowIndex)+1;
                    if isnan(yellowByQuartet(row,index,windowIndex))
                        yellowByQuartet(row,index,windowIndex) = y/2;
                        purpleByQuartet(row,index,windowIndex) = purple/2;
                    else
                        yellowByQuartet(row,index,windowIndex) = ...
                            yellowByQuartet(row,index,windowIndex)+y/2;
                        purpleByQuartet(row,index,windowIndex) = ...
                            purpleByQuartet(row,index,windowIndex)+purple/2;
                    end
                end
            end
        end
    end
end

priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng));
rng(opt.RandomSeed,'twister');
signs = 2*(rand(nQuartets,opt.PermutationSamples)>=0.5)-1;
rows = nSites*2;
siteColumn = repmat(sites,2,1);
areaColumn = repmat(areas,2,1);
windowColumn = [repmat("early",nSites,1); ...
    repmat("late",nSites,1)];
usedQuartets = zeros(rows,1);
meanYellow = nan(rows,1);
meanPurple = nan(rows,1);
colorIndex = nan(rows,1);
meanDifference = nan(rows,1);
pPermutation = nan(rows,1);
for windowIndex = 1:2
    for siteIndex = 1:nSites
        row = (windowIndex-1)*nSites+siteIndex;
        yellow = yellowByQuartet(siteIndex,:,windowIndex);
        purple = purpleByQuartet(siteIndex,:,windowIndex);
        valid = exclusiveRF(siteIndex,:) & ...
            pairCount(siteIndex,:,windowIndex)==2 & ...
            isfinite(yellow) & isfinite(purple);
        usedQuartets(row) = nnz(valid);
        if usedQuartets(row)<2
            continue;
        end
        meanYellow(row) = mean(yellow(valid));
        meanPurple(row) = mean(purple(valid));
        meanDifference(row) = meanYellow(row)-meanPurple(row);
        denominator = abs((meanYellow(row)+meanPurple(row))/2);
        if denominator>0
            colorIndex(row) = meanDifference(row)/denominator;
        end
        d = yellow(valid)-purple(valid);
        nullDifference = abs(d*signs(valid,:)/numel(d));
        pPermutation(row) = (1+nnz(nullDifference>= ...
            abs(meanDifference(row))))/(opt.PermutationSamples+1);
    end
end
qFDR = nan(rows,1);
for area = areaNames
    for window = ["early" "late"]
        group = areaColumn==area & windowColumn==window & ...
            isfinite(pPermutation);
        qFDR(group) = benjaminiHochberg(pPermutation(group));
    end
end
siteResults = table(siteColumn,areaColumn,windowColumn, ...
    usedQuartets,meanYellow,meanPurple,meanDifference,colorIndex, ...
    pPermutation,qFDR, ...
    'VariableNames',{'site','area','window','nQuartets', ...
    'meanYellow','meanPurple','yellowMinusPurple', ...
    'colorIndex','pPermutation','qFDR'});

allIndices = colorIndex(isfinite(colorIndex));
assert(~isempty(allIndices),'No finite color indices.');
maxMagnitude = max(abs(allIndices));
outer = max(0.2,ceil(maxMagnitude*10)/10);
edges = linspace(-outer,outer,31);
centers = (edges(1:end-1)+edges(2:end))/2;
counts = zeros(2,3,numel(centers),2);
for windowIndex = 1:2
    for areaIndex = 1:3
        group = siteResults.area==areaNames(areaIndex) & ...
            siteResults.window==windowKeys(windowIndex) & ...
            isfinite(siteResults.colorIndex);
        significant = group & siteResults.pPermutation<opt.Alpha;
        counts(windowIndex,areaIndex,:,1) = histcounts( ...
            siteResults.colorIndex(group & ~significant),edges);
        counts(windowIndex,areaIndex,:,2) = histcounts( ...
            siteResults.colorIndex(significant),edges);
        assert(sum(counts(windowIndex,areaIndex,:,:),'all')==nnz(group), ...
            'Histogram lost sites in %s %s.', ...
            areaNames(areaIndex),windowNames(windowIndex));
    end
end

visibleState = 'off';
if opt.Visible
    visibleState = 'on';
end
fig = figure('Color','w','Visible',visibleState, ...
    'Position',[65 65 1570 940], ...
    'Name','Comp4 color preference histograms');
layout = tiledlayout(fig,2,3,'Padding','compact', ...
    'TileSpacing','compact');
for areaIndex = 1:3
    yMax = max(max(sum(counts(:,areaIndex,:,:),4),[],3));
    for windowIndex = 1:2
        ax = nexttile(layout,(windowIndex-1)*3+areaIndex);
        bins = reshape(counts(windowIndex,areaIndex,:,:), ...
            numel(centers),2);
        bars = bar(ax,centers,bins,'stacked','BarWidth',1);
        bars(1).FaceColor = [0.72 0.74 0.76];
        bars(2).FaceColor = [0.80 0.22 0.18];
        for component = 1:2
            bars(component).EdgeColor = 'none';
        end
        xline(ax,0,':','Color',[0.3 0.3 0.3], ...
            'HandleVisibility','off');
        xlim(ax,[-outer outer]);
        ylim(ax,[0 max(1,yMax)*1.07]);
        grid(ax,'on');
        box(ax,'off');
        group = siteResults.area==areaNames(areaIndex) & ...
            siteResults.window==windowKeys(windowIndex);
        nSignificant = nnz(group & siteResults.pPermutation<opt.Alpha);
        nFDR = nnz(group & siteResults.qFDR<opt.Alpha);
        title(ax,sprintf('%s | %s | n=%d, p<0.05: %d, FDR: %d', ...
            areaNames(areaIndex),windowNames(windowIndex), ...
            nnz(group),nSignificant,nFDR));
        xlabel(ax,'Color index (yellow - purple)');
        if areaIndex==1
            ylabel(ax,'Number of sites');
        end
        if areaIndex==1 && windowIndex==1
            legend(ax,bars,{'Not significant','p < 0.05'}, ...
                'Location','northwest');
        end
    end
end
title(layout,{['Comp4 visible-color preference at the RF ' ...
    '| SNR > 0.7'], ...
    'Exclusive animal RFs; paired color swaps; gray = nonsignificant'});

OUT = struct();
OUT.description = ['Color index and paired-quartet color-swap ' ...
    'significance for visually responsive V1, V4, and IT sites.'];
OUT.colorIndexDefinition = '(mean yellow - mean purple) / abs(mean of means)';
OUT.inference = ['Two-sided quartet sign-flip permutation; red sites ' ...
    'have uncorrected p<0.05. FDR is BH within each area and window.'];
OUT.selectionCaveat = ['SNR threshold uses bestColorSeparated ' ...
    'across early/late windows; this can enrich the tails of the ' ...
    'color-index distributions.'];
OUT.rfCriterion = ['RF center lies on exactly one animal; ' ...
    'background and object-overlap quartets are excluded.'];
OUT.options = opt;
OUT.eligibleQuartets = eligible(:);
OUT.siteResults = siteResults;
OUT.histogramEdges = edges;
OUT.histogramCounts = counts;
OUT.sourceResponseFile = responseFile;
OUT.sourceRFFile = rfFile;
OUT.sourceSelectionFile = selectionFile;
for areaIndex = 1:3
    for windowIndex = 1:2
        group = siteResults.area==areaNames(areaIndex) & ...
            siteResults.window==windowKeys(windowIndex);
        fprintf(['%s %s: %d sites; median %g quartets; ' ...
            'p<%.2f %d; FDR %d.\n'], ...
            areaNames(areaIndex),windowNames(windowIndex), ...
            nnz(group),median(siteResults.nQuartets(group)), ...
            opt.Alpha,nnz(group & siteResults.pPermutation<opt.Alpha), ...
            nnz(group & siteResults.qFDR<opt.Alpha));
    end
end
if opt.SaveOutputs
    outputDir = char(opt.OutputDir);
    if isempty(outputDir)
        outputDir = fullfile(cfg.resultsRoot,'Comp4','figures');
    end
    if ~exist(outputDir,'dir')
        mkdir(outputDir);
    end
    stem = fullfile(outputDir,'comp4_color_preference_V1_V4_IT');
    save([stem '.mat'],'OUT','-v7.3');
    writetable(siteResults,[stem '_sites.csv']);
    print(fig,[stem '.png'],'-dpng','-r180');
    savefig(fig,[stem '.fig']);
    fprintf('Saved Comp4 color preference: %s\n',stem);
end
if ~opt.Visible
    close(fig);
end
end

function qValue = benjaminiHochberg(pValue)
m = numel(pValue);
[ordered,index] = sort(pValue);
adjusted = ordered.*m./(1:m)';
adjusted = flipud(cummin(flipud(adjusted)));
qValue = nan(m,1);
qValue(index) = min(adjusted,1);
end
