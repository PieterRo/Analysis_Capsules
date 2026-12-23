function OUT = Plot_Comp4_V4_IT_Monkey_Early_DminusT_By_Cue(varargin)
%PLOT_COMP4_V4_IT_MONKEY_EARLY_DMINUST_BY_CUE Map early D-T inside monkey.

p = inputParser;
p.addParameter('WindowMs', [60 120], @(x) isnumeric(x) && ...
    numel(x) == 2 && all(isfinite(x)) && x(1) < x(2));
p.addParameter('Alpha', 0.05, @(x) isnumeric(x) && ...
    isscalar(x) && x > 0 && x < 1);
p.addParameter('SmoothSigmaPx', 15, @(x) isnumeric(x) && ...
    isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SupportFraction', 0.05, @(x) isnumeric(x) && ...
    isscalar(x) && x > 0 && x < 1);
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Verbose', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
attentionFile = fullfile(metadataDir, ...
    'comp4_attention_index_histograms_V1_V4_IT_300_500ms.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'temp_figs.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
referenceFile = fullfile(metadataDir, ...
    'comp4_attention_timecourses_significant_V1_V4_IT_by_rf_object.mat');
assert(isfile(attentionFile) && isfile(selectionFile) && ...
    isfile(rfFile) && isfile(geometryFile) && ...
    isfile(trialFile) && isfile(referenceFile), ...
    'Missing a required Comp4 source file.');

A = load(attentionFile, 'resultToSave');
S = load(selectionFile, 'resultToSave');
R = load(rfFile, 'OUT');
G = load(geometryFile, 'temp_figures');
C = load(referenceFile, 'resultToSave');
selection = S.resultToSave.siteTable;
Tall = R.OUT.Tall_Comp4;
monkey = G.temp_figures.class2_complexity4;
reference = C.resultToSave;

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites == 1024 && size(ALLMAT,1) == nTrials && ...
    numel(timeMs) == nTimes && height(selection) == nAllSites && ...
    isequal(double(selection.site(:)),(1:nAllSites).'), ...
    'Raw data and selection metadata disagree.');
timeMask = timeMs >= opt.WindowMs(1) & timeMs < opt.WindowMs(2);
assert(any(timeMask), 'No samples lie in the selected time window.');
stimulus = double(ALLMAT(:,1));
correct = ALLMAT(:,9) == 1;
assert(all(stimulus == floor(stimulus) & ...
    stimulus >= 1 & stimulus <= numel(Tall)), ...
    'Invalid stimulus indices.');

areaNames = ["V4"; "IT"];
areaResults = struct([]);
summaryRows = cell(4,1);
for areaIndex = 1:2
    areaName = areaNames(areaIndex);
    source = A.resultToSave.area(areaIndex+1);
    assert(source.area == areaName, ...
        'Attention-result area order is invalid.');
    selected = source.siteTable.validSite & ...
        source.siteTable.pValue < opt.Alpha;
    sourceRows = find(selected);
    sites = double(source.siteTable.site(selected));
    quartets = double(source.eligibleQuartets(:));
    nExpected = nnz(source.rfObjectByQuartet(sourceRows,:) == "monkey");
    assert(~isempty(sites) && nExpected > 0, ...
        'No selected monkey-RF cases in %s.', areaName);
    sampleSite = nan(nExpected,1);
    sampleQuartet = nan(nExpected,1);
    sampleCue = nan(nExpected,1);
    sampleX = nan(nExpected,1);
    sampleY = nan(nExpected,1);
    sampleEffect = nan(nExpected,1);
    next = 0;

    for siteIndex = 1:numel(sites)
        site = sites(siteIndex);
        raw = double(squeeze(m.ALLMUA(site,:,find(timeMask))));
        assert(isequal(size(raw),[nTrials nnz(timeMask)]), ...
            'Unexpected time-window slice for site %d.',site);
        trialMean = mean(raw,2,'omitnan');
        stimulusMean = accumarray(stimulus(correct), ...
            trialMean(correct),[numel(Tall) 1],@mean,NaN);
        sdSpont = double(selection.sdSpont(site));
        assert(isfinite(sdSpont) && sdSpont > 0, ...
            'Invalid spontaneous SD for site %d.',site);
        used = find(source.rfObjectByQuartet(sourceRows(siteIndex),:) ...
            == "monkey");
        for useIndex = 1:numel(used)
            quartet = quartets(used(useIndex));
            stimuli = 4*(quartet-1)+(1:4);
            geometry = Tall(stimuli(1));
            T = geometry.T;
            cueIndex = double(geometry.monkeyCueIndex);
            x = double(T.monkeyCanonicalX(site));
            y = double(T.monkeyCanonicalY(site));
            assert(logical(T.onMonkey(site)) && ...
                ~logical(T.onCrocodile(site)) && ...
                logical(T.inBounds(site)) && ...
                ismember(cueIndex,[1 2]) && ...
                isfinite(x) && isfinite(y) && ...
                inpolygon(x,y,double(monkey.X),double(monkey.Y)), ...
                'Invalid %s monkey-only RF for site %d, quartet %d.', ...
                areaName,site,quartet);
            attended = string({Tall(stimuli).attendedObject});
            target = attended == "monkey";
            monkeyColor = string({Tall(stimuli).monkeyColor});
            assert(nnz(target) == 2 && ...
                nnz(target & monkeyColor == "purple") == 1 && ...
                nnz(~target & monkeyColor == "purple") == 1 && ...
                nnz(target & monkeyColor == "yellow") == 1 && ...
                nnz(~target & monkeyColor == "yellow") == 1 && ...
                all(isfinite(stimulusMean(stimuli))), ...
                'Quartet %d has invalid color-balanced responses.', ...
                quartet);

            next = next+1;
            sampleSite(next) = site;
            sampleQuartet(next) = quartet;
            sampleCue(next) = cueIndex;
            sampleX(next) = x;
            sampleY(next) = y;
            sampleEffect(next) = ...
                (mean(stimulusMean(stimuli(~target))) - ...
                mean(stimulusMean(stimuli(target))))/sdSpont;
        end
        if opt.Verbose && (siteIndex == 1 || mod(siteIndex,20) == 0 || ...
                siteIndex == numel(sites))
            fprintf('%s monkey RF early map: site %d/%d\n', ...
                areaName,siteIndex,numel(sites));
        end
    end
    assert(next == nExpected && all(isfinite(sampleEffect)), ...
        '%s monkey-RF sample count or effect mismatch.',areaName);
    samples = table(sampleSite,sampleQuartet,sampleCue, ...
        sampleX,sampleY,sampleEffect, ...
        'VariableNames',{'site','quartet','cueIndex','x','y', ...
        'distractorMinusTarget'});

    referenceRows = find(string({reference.area.area}) == areaName & ...
        string({reference.area.rfObject}) == "monkey");
    assert(numel(referenceRows) == 1 && ...
        isequal(double(reference.area(referenceRows).sites(:)), ...
        sites(:)) && isequal(double(reference.timeMs(:)), ...
        timeMs(:)), ...
        'Saved %s monkey time courses have a different selection.', ...
        areaName);
    referenceArea = reference.area(referenceRows);
    reconstructionError = zeros(numel(sites),1);
    for siteIndex = 1:numel(sites)
        rows = samples.site == sites(siteIndex);
        observed = mean(samples.distractorMinusTarget(rows));
        expected = mean(referenceArea.distractorBySite( ...
            siteIndex,timeMask) - ...
            referenceArea.targetBySite(siteIndex,timeMask));
        reconstructionError(siteIndex) = abs(observed-expected);
        assert(nnz(rows) == referenceArea.nQuartets(siteIndex), ...
            'Quartet count differs from saved %s site %d.', ...
            areaName,sites(siteIndex));
    end
    assert(max(reconstructionError) < 1e-5, ...
        '%s early effects do not reproduce saved time courses.', ...
        areaName);

    maps = struct([]);
    for cueIndex = 1:2
        cueSamples = samples(samples.cueIndex == cueIndex,:);
        assert(~isempty(cueSamples), ...
            'No %s monkey RF samples for cue %d.',areaName,cueIndex);
        map = makeMap(cueSamples,monkey,opt);
        if isempty(maps)
            maps = map;
        else
            maps(end+1,1) = map; %#ok<AGROW>
        end
        siteMeans = accumarray(cueSamples.site, ...
            cueSamples.distractorMinusTarget,[1024 1],@mean,NaN);
        siteMeans = siteMeans(isfinite(siteMeans));
        summaryRows{(areaIndex-1)*2+cueIndex} = table( ...
            areaName,cueIndex,height(cueSamples),numel(siteMeans), ...
            mean(siteMeans),std(siteMeans)/sqrt(numel(siteMeans)), ...
            mean(siteMeans > 0),'VariableNames', ...
            {'area','cueIndex','nSiteQuartets','nSites', ...
            'meanSiteDMinusT','semSiteDMinusT', ...
            'fractionSitesDGreaterThanT'});
    end
    result = struct('area',areaName,'sites',sites, ...
        'samples',samples,'maps',maps, ...
        'reconstructionMaxError',max(reconstructionError));
    if isempty(areaResults)
        areaResults = result;
    else
        areaResults(end+1,1) = result; %#ok<AGROW>
    end
end
summary = vertcat(summaryRows{:});
supportedEffects = [];
for areaIndex = 1:2
    for cueIndex = 1:2
        map = areaResults(areaIndex).maps(cueIndex);
        supportedEffects = [supportedEffects; ...
            map.effect(map.support)]; %#ok<AGROW>
    end
end
assert(~isempty(supportedEffects), 'No supported pixels in maps.');
colorLimit = max(0.05,prctile(abs(supportedEffects),95));

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
effectFigure = figure('Color','w','Visible',visibleState, ...
    'Name','Comp4 V4 and IT monkey RF early D-T by cue', ...
    'NumberTitle','off','Position',[60 80 1740 1070]);
effectLayout = tiledlayout(effectFigure,2,2, ...
    'Padding','loose','TileSpacing','loose');
coverageFigure = figure('Color','w','Visible',visibleState, ...
    'Name','Comp4 V4 and IT monkey RF coverage by cue', ...
    'NumberTitle','off','Position',[80 100 1740 1070]);
coverageLayout = tiledlayout(coverageFigure,2,2, ...
    'Padding','loose','TileSpacing','loose');
effectColors = divergingColors(256);
for areaIndex = 1:2
    for cueIndex = 1:2
        panel = (areaIndex-1)*2+cueIndex;
        result = areaResults(areaIndex);
        map = result.maps(cueIndex);
        ax = nexttile(effectLayout,panel);
        drawSilhouette(ax,monkey,map);
        effectImage = imagesc(ax,map.xGrid,map.yGrid,map.effect);
        set(effectImage,'AlphaData',map.effectAlpha);
        plotOutlineAndCues(ax,monkey,cueIndex);
        colormap(ax,effectColors);
        caxis(ax,[-colorLimit colorLimit]);
        cb = colorbar(ax);
        cb.Label.String = 'Early D - T (spontaneous SD)';
        title(ax,sprintf('%s | cue %d | %g-%g ms D - T\n%d sites, %d quartets | mean %+.3f SD', ...
            result.area,cueIndex,opt.WindowMs(1),opt.WindowMs(2), ...
            summary.nSites(panel), ...
            summary.nSiteQuartets(panel), ...
            summary.meanSiteDMinusT(panel)), ...
            'FontWeight','bold');

        ax = nexttile(coverageLayout,panel);
        drawSilhouette(ax,monkey,map);
        coverageImage = imagesc(ax,map.xGrid,map.yGrid, ...
            map.coverage);
        set(coverageImage,'AlphaData', ...
            0.85*double(map.shapeMask));
        plotOutlineAndCues(ax,monkey,cueIndex);
        colormap(ax,flipud(gray(256)));
        caxis(ax,[0 max(map.coverage(:))]);
        cb = colorbar(ax);
        cb.Label.String = 'Smoothed site-quartet coverage';
        title(ax,sprintf('%s | cue %d | sampling coverage', ...
            result.area,cueIndex),'FontWeight','bold');
    end
end
xlabel(effectLayout,sprintf(['Sites selected by pooled 300-500 ms ' ...
    'attention (p<%.2f); common color scale. Red: D>T; ' ...
    'blue: T>D; grey: low support.'],opt.Alpha));
xlabel(coverageLayout,['Coverage scales are panel-specific; ' ...
    'use site and quartet counts when comparing areas.']);

OUT = struct();
OUT.description = ['Early distractor-minus-target response in ' ...
    'attention-significant V4 and IT monkey-only RF site-quartets, ' ...
    'split by monkey cue. T and D each average one purple and one ' ...
    'yellow stimulus per quartet. Each site has equal total weight ' ...
    'within a cue in the spatial smoother. Maps are descriptive, ' ...
    'not pixelwise significance tests.'];
OUT.area = areaResults;
OUT.summary = summary;
OUT.windowMs = opt.WindowMs;
OUT.colorLimit = colorLimit;
OUT.options = opt;
OUT.sourceFiles = {attentionFile,selectionFile,rfFile, ...
    geometryFile,trialFile,referenceFile};
OUT.effectFigure = effectFigure;
OUT.coverageFigure = coverageFigure;
fprintf('V4 and IT monkey RF early D-T map summary\n');
disp(summary);
fprintf('Common effect-map color limit: +/- %.3g SD\n',colorLimit);
fprintf('Maximum saved time-course reconstruction error: %.3g SD\n', ...
    max([areaResults.reconstructionMaxError]));

if opt.SaveOutputs
    if exist(figuresDir,'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = sprintf('comp4_V4_IT_monkey_early_DminusT_by_cue_%g_%gms', ...
        opt.WindowMs(1),opt.WindowMs(2));
    effectPng = fullfile(figuresDir,[stem '.png']);
    effectPdf = fullfile(figuresDir,[stem '.pdf']);
    coveragePng = fullfile(figuresDir,[stem '_coverage.png']);
    coveragePdf = fullfile(figuresDir,[stem '_coverage.pdf']);
    effectFig = fullfile(figuresDir,[stem '.fig']);
    coverageFig = fullfile(figuresDir,[stem '_coverage.fig']);
    resultFile = fullfile(metadataDir,[stem '.mat']);
    summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
    figures = [effectFigure coverageFigure];
    pngFiles = {effectPng,coveragePng};
    pdfFiles = {effectPdf,coveragePdf};
    figFiles = {effectFig,coverageFig};
    for figureIndex = 1:2
        print(figures(figureIndex),pngFiles{figureIndex}, ...
            '-dpng','-r220');
        set(figures(figureIndex),'PaperUnits','inches', ...
            'PaperSize',[17.4 10.7], ...
            'PaperPosition',[0 0 17.4 10.7]);
        print(figures(figureIndex),pdfFiles{figureIndex}, ...
            '-dpdf','-painters');
        savefig(figures(figureIndex),figFiles{figureIndex});
    end
    resultToSave = rmfield(OUT,{'effectFigure','coverageFigure'});
    save(resultFile,'resultToSave','-v7.3');
    writetable(summary,summaryFile);
    OUT.effectPng = effectPng;
    OUT.effectPdf = effectPdf;
    OUT.coveragePng = coveragePng;
    OUT.coveragePdf = coveragePdf;
    OUT.effectFig = effectFig;
    OUT.coverageFig = coverageFig;
    OUT.resultFile = resultFile;
    OUT.summaryFile = summaryFile;
    fprintf('Saved %s\n',effectPng);
    fprintf('Saved %s\n',coveragePng);
end
end


function map = makeMap(samples,monkey,opt)
xGrid = floor(min(double(monkey.X)))-25 : ...
    ceil(max(double(monkey.X)))+25;
yGrid = floor(min(double(monkey.Y)))-25 : ...
    ceil(max(double(monkey.Y)))+25;
[X,Y] = meshgrid(xGrid,yGrid);
shapeMask = inpolygon(X,Y,double(monkey.X),double(monkey.Y));
heightPx = numel(yGrid);
widthPx = numel(xGrid);
xi = round(samples.x)-xGrid(1)+1;
yi = round(samples.y)-yGrid(1)+1;
assert(all(xi >= 1 & xi <= widthPx & ...
    yi >= 1 & yi <= heightPx), ...
    'A monkey RF sample falls outside the map frame.');
linearIndex = sub2ind([heightPx widthPx],yi,xi);
countsBySite = accumarray(samples.site,1,[1024 1],@sum,0);
siteWeight = 1 ./ countsBySite(samples.site);
weightedCount = reshape(accumarray(linearIndex,siteWeight, ...
    [heightPx*widthPx 1],@sum,0),heightPx,widthPx);
weightedEffect = reshape(accumarray(linearIndex, ...
    siteWeight .* samples.distractorMinusTarget, ...
    [heightPx*widthPx 1],@sum,0),heightPx,widthPx);
rawCount = reshape(accumarray(linearIndex,1, ...
    [heightPx*widthPx 1],@sum,0),heightPx,widthPx);

radius = max(1,ceil(3*opt.SmoothSigmaPx));
coordinate = -radius:radius;
kernel = exp(-0.5*(coordinate./opt.SmoothSigmaPx).^2);
kernel = kernel/sum(kernel);
blur = @(value) conv2(conv2(value,kernel,'same'),kernel','same');
weightDensity = blur(weightedCount);
effect = blur(weightedEffect) ./ max(weightDensity,eps);
coverage = blur(rawCount);
support = shapeMask & weightDensity >= ...
    opt.SupportFraction * max(weightDensity(:));
effect(~support) = NaN;
effectAlpha = zeros(size(effect));
effectAlpha(support) = 0.9*min(1, ...
    weightDensity(support) ./ (0.25*max(weightDensity(:))));
map = struct('xGrid',xGrid,'yGrid',yGrid, ...
    'shapeMask',shapeMask,'effect',effect, ...
    'coverage',coverage,'support',support, ...
    'effectAlpha',effectAlpha,'weightDensity',weightDensity);
end


function drawSilhouette(ax,monkey,map)
hold(ax,'on');
patch(ax,double(monkey.X),double(monkey.Y), ...
    [0.91 0.91 0.91],'EdgeColor','none');
set(ax,'YDir','normal');
xlim(ax,[map.xGrid(1) map.xGrid(end)]);
ylim(ax,[map.yGrid(1) map.yGrid(end)]);
axis(ax,'image');
axis(ax,'off');
end


function plotOutlineAndCues(ax,monkey,cueIndex)
plot(ax,monkey.X,monkey.Y,'-', ...
    'Color',[0.17 0.17 0.17],'LineWidth',1.25);
inactive = 3-cueIndex;
plot(ax,monkey.cues(inactive,1),monkey.cues(inactive,2),'o', ...
    'MarkerFaceColor','w','MarkerEdgeColor',[0.35 0.35 0.35], ...
    'MarkerSize',7,'LineWidth',1.1);
plot(ax,monkey.cues(cueIndex,1),monkey.cues(cueIndex,2),'p', ...
    'MarkerFaceColor',[0.05 0.05 0.05],'MarkerEdgeColor','w', ...
    'MarkerSize',13,'LineWidth',1.2);
end


function colors = divergingColors(n)
colors = interp1([0 0.5 1], ...
    [0.12 0.37 0.73; 1 1 1; 0.81 0.18 0.13], ...
    linspace(0,1,n),'linear');
end
