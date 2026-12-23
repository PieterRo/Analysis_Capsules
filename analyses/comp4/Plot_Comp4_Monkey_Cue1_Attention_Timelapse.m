function OUT = Plot_Comp4_Monkey_Cue1_Attention_Timelapse(varargin)
%PLOT_COMP4_MONKEY_CUE1_ATTENTION_TIMELAPSE Map object-cue-1 D-T in 50 ms bins.

p = inputParser;
p.addParameter('RFObject','monkey',@(x) ischar(x) || ...
    (isstring(x) && isscalar(x)));
p.addParameter('BinEdgesMs', 0:50:500, @(x) isnumeric(x) && ...
    isrow(x) && numel(x) == 11 && all(isfinite(x)) && ...
    all(diff(x) > 0));
p.addParameter('Alpha', 0.05, @(x) isnumeric(x) && ...
    isscalar(x) && x > 0 && x < 1);
p.addParameter('SmoothSigmaPx', 15, @(x) isnumeric(x) && ...
    isscalar(x) && isfinite(x) && x > 0);
p.addParameter('SupportFraction', 0.05, @(x) isnumeric(x) && ...
    isscalar(x) && x > 0 && x < 1);
p.addParameter('FrameDelaySeconds', 0.7, @(x) isnumeric(x) && ...
    isscalar(x) && isfinite(x) && x > 0);
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Verbose', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
rfObject = string(opt.RFObject);
assert(ismember(rfObject,["monkey" "crocodile"]), ...
    'RFObject must be monkey or crocodile.');
objectName = char(rfObject);
if rfObject == "monkey"
    otherObject = "crocodile";
    objectField = 'class2_complexity4';
else
    otherObject = "monkey";
    objectField = 'class1_complexity4';
end
cueField = [objectName 'CueIndex'];
colorField = [objectName 'Color'];
onField = ['on' upper(objectName(1)) objectName(2:end)];
otherObjectName = char(otherObject);
otherOnField = ['on' upper(otherObjectName(1)) otherObjectName(2:end)];
xField = [objectName 'CanonicalX'];
yField = [objectName 'CanonicalY'];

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
object = G.temp_figures.(objectField);
reference = C.resultToSave;

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites == 1024 && size(ALLMAT,1) == nTrials && ...
    numel(timeMs) == nTimes && height(selection) == nAllSites && ...
    isequal(double(selection.site(:)),(1:nAllSites).'), ...
    'Raw data and site metadata disagree.');
stimulus = double(ALLMAT(:,1));
correct = ALLMAT(:,9) == 1;
assert(all(stimulus == floor(stimulus) & ...
    stimulus >= 1 & stimulus <= numel(Tall)), ...
    'Invalid stimulus indices.');
binEdgesMs = double(opt.BinEdgesMs);
nBins = numel(binEdgesMs)-1;
wholeMask = timeMs >= binEdgesMs(1) & ...
    timeMs < binEdgesMs(end);
selectedTimeMs = timeMs(wholeMask);
binMasks = false(nBins,numel(selectedTimeMs));
for bin = 1:nBins
    binMasks(bin,:) = selectedTimeMs >= binEdgesMs(bin) & ...
        selectedTimeMs < binEdgesMs(bin+1);
end
assert(all(sum(binMasks,2) > 0) && ...
    all(sum(binMasks,1) == 1), ...
    'Time bins are empty or overlap.');

areaNames = ["V1"; "V4"; "IT"];
areaResults = struct([]);
summaryRows = cell(numel(areaNames)*nBins,1);
for areaIndex = 1:numel(areaNames)
    areaName = areaNames(areaIndex);
    source = A.resultToSave.area(areaIndex);
    assert(source.area == areaName, ...
        'Attention-result area order is invalid.');
    selected = source.siteTable.validSite & ...
        source.siteTable.pValue < opt.Alpha;
    sourceRows = find(selected);
    sites = double(source.siteTable.site(selected));
    quartets = double(source.eligibleQuartets(:));
    cue1Quartet = false(numel(quartets),1);
    for quartetIndex = 1:numel(quartets)
        geometry = Tall(4*(quartets(quartetIndex)-1)+1);
        cue1Quartet(quartetIndex) = geometry.(cueField) == 1;
    end
    nExpected = nnz(source.rfObjectByQuartet(sourceRows,cue1Quartet) ...
        == rfObject);
    assert(~isempty(sites) && nExpected > 0, ...
        'No selected cue-1 %s-RF cases in %s.',objectName,areaName);
    sampleSite = nan(nExpected,1);
    sampleQuartet = nan(nExpected,1);
    sampleX = nan(nExpected,1);
    sampleY = nan(nExpected,1);
    sampleEffect = nan(nExpected,nBins);
    next = 0;
    reconstructionMaxError = 0;

    referenceRows = find(string({reference.area.area}) == areaName & ...
        string({reference.area.rfObject}) == rfObject);
    assert(numel(referenceRows) == 1 && ...
        isequal(double(reference.area(referenceRows).sites(:)), ...
        sites(:)) && isequal(double(reference.timeMs(:)), ...
        timeMs(:)), ...
        'Saved %s %s time courses have a different selection.', ...
        areaName,objectName);
    referenceArea = reference.area(referenceRows);

    for siteIndex = 1:numel(sites)
        site = sites(siteIndex);
        raw = double(squeeze(m.ALLMUA(site,:,find(wholeMask))));
        assert(isequal(size(raw),[nTrials numel(selectedTimeMs)]), ...
            'Unexpected time slice for site %d.',site);
        stimulusMean = nan(numel(Tall),nBins);
        for bin = 1:nBins
            trialBinMean = mean(raw(:,binMasks(bin,:)),2,'omitnan');
            stimulusMean(:,bin) = accumarray( ...
                stimulus(correct),trialBinMean(correct), ...
                [numel(Tall) 1],@mean,NaN);
        end
        sdSpont = double(selection.sdSpont(site));
        assert(isfinite(sdSpont) && sdSpont > 0, ...
            'Invalid spontaneous SD for site %d.',site);
        used = find(source.rfObjectByQuartet( ...
            sourceRows(siteIndex),:) == rfObject);
        siteEffectsAll = nan(numel(used),nBins);
        firstSample = next+1;
        for useIndex = 1:numel(used)
            quartet = quartets(used(useIndex));
            stimuli = 4*(quartet-1)+(1:4);
            geometry = Tall(stimuli(1));
            T = geometry.T;
            objectX = T.(xField);
            objectY = T.(yField);
            onObject = T.(onField);
            onOtherObject = T.(otherOnField);
            x = double(objectX(site));
            y = double(objectY(site));
            assert(logical(onObject(site)) && ...
                ~logical(onOtherObject(site)) && ...
                logical(T.inBounds(site)) && ...
                isfinite(x) && isfinite(y) && ...
                inpolygon(x,y,double(object.X),double(object.Y)), ...
                'Invalid %s cue-1 %s RF for site %d, quartet %d.', ...
                areaName,objectName,site,quartet);
            attended = string({Tall(stimuli).attendedObject});
            target = attended == rfObject;
            objectColor = string({Tall(stimuli).(colorField)});
            assert(nnz(target) == 2 && ...
                nnz(target & objectColor == "purple") == 1 && ...
                nnz(~target & objectColor == "purple") == 1 && ...
                nnz(target & objectColor == "yellow") == 1 && ...
                nnz(~target & objectColor == "yellow") == 1 && ...
                all(all(isfinite(stimulusMean(stimuli,:)))), ...
                'Quartet %d has invalid color-balanced responses.', ...
                quartet);

            effect = (mean(stimulusMean(stimuli(~target),:),1) - ...
                mean(stimulusMean(stimuli(target),:),1)) ...
                / sdSpont;
            siteEffectsAll(useIndex,:) = effect;
            if geometry.(cueField) ~= 1
                continue;
            end
            next = next+1;
            sampleSite(next) = site;
            sampleQuartet(next) = quartet;
            sampleX(next) = x;
            sampleY(next) = y;
            sampleEffect(next,:) = effect;
        end
        assert(next-firstSample+1 == nnz( ...
            source.rfObjectByQuartet(sourceRows(siteIndex),:) ...
            == rfObject & cue1Quartet.'), ...
            'Cue-1 quartet count mismatch for site %d.',site);
        assert(numel(used) == referenceArea.nQuartets(siteIndex) && ...
            all(isfinite(siteEffectsAll(:))), ...
            'Reference quartet count or effect mismatch for site %d.',site);
        for bin = 1:nBins
            mask = timeMs >= binEdgesMs(bin) & ...
                timeMs < binEdgesMs(bin+1);
            expected = mean(referenceArea.distractorBySite( ...
                siteIndex,mask) - ...
                referenceArea.targetBySite(siteIndex,mask));
            reconstructionMaxError = max(reconstructionMaxError, ...
                abs(mean(siteEffectsAll(:,bin))-expected));
        end
        if opt.Verbose && (siteIndex == 1 || mod(siteIndex,20) == 0 || ...
                siteIndex == numel(sites))
            fprintf('%s %s cue-1 time-lapse: site %d/%d\n', ...
                areaName,objectName,siteIndex,numel(sites));
        end
    end
    assert(next == nExpected && all(isfinite(sampleEffect(:))), ...
        '%s cue-1 sample count or effect mismatch.',areaName);
    assert(reconstructionMaxError < 1e-5, ...
        '%s binned effects do not reproduce saved time courses.', ...
        areaName);
    samples = table(sampleSite,sampleQuartet,sampleX,sampleY, ...
        'VariableNames',{'site','quartet','x','y'});

    spatial = prepareSpatial(samples,object,opt);
    maps = cell(nBins,1);
    for bin = 1:nBins
        maps{bin} = spatialMap(spatial,sampleEffect(:,bin));
        siteMeans = accumarray(samples.site,sampleEffect(:,bin), ...
            [1024 1],@mean,NaN);
        siteMeans = siteMeans(isfinite(siteMeans));
        summaryRows{(areaIndex-1)*nBins+bin} = table( ...
            areaName,bin,binEdgesMs(bin),binEdgesMs(bin+1), ...
            numel(siteMeans),height(samples),mean(siteMeans), ...
            std(siteMeans)/sqrt(numel(siteMeans)), ...
            'VariableNames',{'area','bin','startMs','endMs', ...
            'nSites','nSiteQuartets','meanSiteDMinusT', ...
            'semSiteDMinusT'});
    end
    result = struct('area',areaName,'sites',sites, ...
        'samples',samples,'effectBySample',sampleEffect, ...
        'spatial',spatial,'maps',{maps}, ...
        'validationMaxError',reconstructionMaxError);
    if isempty(areaResults)
        areaResults = result;
    else
        areaResults(end+1,1) = result; %#ok<AGROW>
    end
end
summary = vertcat(summaryRows{:});
supportedEffects = [];
for areaIndex = 1:3
    for bin = 1:nBins
        map = areaResults(areaIndex).maps{bin};
        supportedEffects = [supportedEffects; ...
            map.effect(map.support)]; %#ok<AGROW>
    end
end
assert(~isempty(supportedEffects), 'No supported map pixels.');
colorLimit = max(0.05,prctile(abs(supportedEffects),95));
effectColors = divergingColors(256);

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
sheetFigures = gobjects(3,1);
for areaIndex = 1:3
    areaName = areaNames(areaIndex);
    h = figure('Color','w','Visible',visibleState, ...
        'Name',sprintf('Comp4 %s cue-1 %s D-T time-lapse', ...
        areaName,objectName), ...
        'NumberTitle','off','Position',[35 85 2500 900]);
    layout = tiledlayout(h,2,5,'Padding','loose', ...
        'TileSpacing','loose');
    for bin = 1:nBins
        ax = nexttile(layout,bin);
        map = areaResults(areaIndex).maps{bin};
        drawMap(ax,object,map,effectColors,colorLimit,false);
        row = (areaIndex-1)*nBins+bin;
        title(ax,sprintf('%g-%g ms\nmean %+.3f SD', ...
            binEdgesMs(bin),binEdgesMs(bin+1), ...
            summary.meanSiteDMinusT(row)), ...
            'FontWeight','bold');
        if ismember(bin,[5 10])
            cb = colorbar(ax);
            cb.Label.String = 'D - T (SD)';
        end
    end
    xlabel(layout,sprintf(['%s | cue 1 | %s-only RFs | ' ...
        '%d attention-significant sites | %d site-quartets | ' ...
        'fixed color scale +/- %.3f SD'], ...
        areaName,objectName,numel(areaResults(areaIndex).sites), ...
        height(areaResults(areaIndex).samples),colorLimit));
    sheetFigures(areaIndex) = h;
end

OUT = struct();
OUT.description = sprintf(['Comp4 cue-1 %s-only RF attention maps in ten ' ...
    'nonoverlapping 50 ms bins from 0 to 500 ms. Sites were selected ' ...
    'by the pooled 300-500 ms paired attention test. Within each ' ...
    'quartet, T and D each average one purple and one yellow stimulus. ' ...
    'Each site has equal total weight in the spatial smoother. ' ...
    'The support mask is fixed across time within each area, and the ' ...
    'signed color scale is fixed across all areas and frames. Maps ' ...
    'are descriptive, not pixelwise significance tests.'],objectName);
OUT.area = areaResults;
OUT.summary = summary;
OUT.binEdgesMs = binEdgesMs;
OUT.colorLimit = colorLimit;
OUT.options = opt;
OUT.sourceFiles = {attentionFile,selectionFile,rfFile, ...
    geometryFile,trialFile,referenceFile};
OUT.sheetFigures = sheetFigures;
fprintf('Comp4 cue-1 %s D-T time-lapse summary\n',objectName);
disp(summary);
fprintf('Fixed map color limit: +/- %.3g SD\n',colorLimit);
fprintf('Maximum cue-1 validation error: %.3g SD\n', ...
    max([areaResults.validationMaxError]));

if opt.SaveOutputs
    if exist(figuresDir,'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = sprintf('comp4_%s_cue1_DminusT_0_500ms_50ms',objectName);
    frameDir = fullfile(figuresDir,[stem '_frames']);
    if exist(frameDir,'dir') ~= 7
        mkdir(frameDir);
    end
    sheetPng = cell(3,1);
    sheetPdf = cell(3,1);
    for areaIndex = 1:3
        areaStem = sprintf('%s_%s_sheet',stem,areaNames(areaIndex));
        sheetPng{areaIndex} = fullfile(figuresDir, ...
            [areaStem '.png']);
        sheetPdf{areaIndex} = fullfile(figuresDir, ...
            [areaStem '.pdf']);
        print(sheetFigures(areaIndex),sheetPng{areaIndex}, ...
            '-dpng','-r180');
        set(sheetFigures(areaIndex),'PaperUnits','inches', ...
            'PaperSize',[25 9], ...
            'PaperPosition',[0 0 25 9]);
        print(sheetFigures(areaIndex),sheetPdf{areaIndex}, ...
            '-dpdf','-painters');
    end

    frameFiles = cell(nBins,1);
    gifFile = fullfile(figuresDir,[stem '.gif']);
    for bin = 1:nBins
        frameFigure = figure('Color','w','Visible',visibleState, ...
            'Name',sprintf('Comp4 cue-1 attention %g-%g ms', ...
            binEdgesMs(bin),binEdgesMs(bin+1)), ...
            'NumberTitle','off','Position',[60 60 1300 1500]);
        layout = tiledlayout(frameFigure,3,1, ...
            'Padding','loose','TileSpacing','loose');
        title(layout,sprintf('%g-%g ms from stimulus onset', ...
            binEdgesMs(bin),binEdgesMs(bin+1)), ...
            'FontSize',28,'FontWeight','bold');
        for areaIndex = 1:3
            ax = nexttile(layout,areaIndex);
            map = areaResults(areaIndex).maps{bin};
            drawMap(ax,object,map,effectColors,colorLimit,true);
            row = (areaIndex-1)*nBins+bin;
            title(ax,sprintf('%s | mean D - T %+.3f SD', ...
                areaNames(areaIndex),summary.meanSiteDMinusT(row)), ...
                'FontWeight','bold');
            if areaIndex == 2
                cb = colorbar(ax);
                cb.Label.String = 'D - T (SD)';
            end
        end
        xlabel(layout,sprintf(['Cue 1 | %s-only RFs | ' ...
            '%g-%g ms from stimulus onset | fixed +/- %.3f SD'], ...
            objectName,binEdgesMs(bin),binEdgesMs(bin+1),colorLimit));
        frameFiles{bin} = fullfile(frameDir,sprintf( ...
            '%s_%03g_%03gms.png',stem, ...
            binEdgesMs(bin),binEdgesMs(bin+1)));
        print(frameFigure,frameFiles{bin},'-dpng','-r100');
        close(frameFigure);
        rgb = imread(frameFiles{bin});
        [indexed,palette] = rgb2ind(rgb,256,'nodither');
        if bin == 1
            imwrite(indexed,palette,gifFile,'gif', ...
                'LoopCount',Inf, ...
                'DelayTime',opt.FrameDelaySeconds);
        else
            imwrite(indexed,palette,gifFile,'gif', ...
                'WriteMode','append', ...
                'DelayTime',opt.FrameDelaySeconds);
        end
        fprintf('Saved frame %d/%d: %s\n',bin,nBins,frameFiles{bin});
    end

    resultFile = fullfile(metadataDir,[stem '.mat']);
    summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
    resultToSave = rmfield(OUT,'sheetFigures');
    save(resultFile,'resultToSave','-v7.3');
    writetable(summary,summaryFile);
    OUT.sheetPng = sheetPng;
    OUT.sheetPdf = sheetPdf;
    OUT.frameFiles = frameFiles;
    OUT.gifFile = gifFile;
    OUT.resultFile = resultFile;
    OUT.summaryFile = summaryFile;
    fprintf('Saved %s\n',gifFile);
end
end


function spatial = prepareSpatial(samples,object,opt)
xGrid = floor(min(double(object.X)))-25 : ...
    ceil(max(double(object.X)))+25;
yGrid = floor(min(double(object.Y)))-25 : ...
    ceil(max(double(object.Y)))+25;
[X,Y] = meshgrid(xGrid,yGrid);
shapeMask = inpolygon(X,Y,double(object.X),double(object.Y));
heightPx = numel(yGrid);
widthPx = numel(xGrid);
xi = round(samples.x)-xGrid(1)+1;
yi = round(samples.y)-yGrid(1)+1;
assert(all(xi >= 1 & xi <= widthPx & ...
    yi >= 1 & yi <= heightPx), ...
    'Object RF sample falls outside the map frame.');
linearIndex = sub2ind([heightPx widthPx],yi,xi);
countsBySite = accumarray(samples.site,1,[1024 1],@sum,0);
siteWeight = 1 ./ countsBySite(samples.site);
weightedCount = reshape(accumarray(linearIndex,siteWeight, ...
    [heightPx*widthPx 1],@sum,0),heightPx,widthPx);
radius = max(1,ceil(3*opt.SmoothSigmaPx));
coordinate = -radius:radius;
kernel = exp(-0.5*(coordinate./opt.SmoothSigmaPx).^2);
kernel = kernel/sum(kernel);
blur = @(value) conv2(conv2(value,kernel,'same'),kernel','same');
weightDensity = blur(weightedCount);
support = shapeMask & weightDensity >= ...
    opt.SupportFraction*max(weightDensity(:));
effectAlpha = zeros(size(weightDensity));
effectAlpha(support) = 0.9*min(1, ...
    weightDensity(support) ./ (0.25*max(weightDensity(:))));
spatial = struct('xGrid',xGrid,'yGrid',yGrid, ...
    'shapeMask',shapeMask,'linearIndex',linearIndex, ...
    'siteWeight',siteWeight,'weightDensity',weightDensity, ...
    'support',support,'effectAlpha',effectAlpha, ...
    'kernel',kernel);
end


function map = spatialMap(spatial,effects)
heightPx = numel(spatial.yGrid);
widthPx = numel(spatial.xGrid);
weightedEffect = reshape(accumarray(spatial.linearIndex, ...
    spatial.siteWeight.*effects,[heightPx*widthPx 1], ...
    @sum,0),heightPx,widthPx);
kernel = spatial.kernel;
smoothedEffect = conv2(conv2(weightedEffect,kernel,'same'), ...
    kernel','same');
effect = smoothedEffect ./ max(spatial.weightDensity,eps);
effect(~spatial.support) = NaN;
map = struct('xGrid',spatial.xGrid,'yGrid',spatial.yGrid, ...
    'effect',effect,'effectAlpha',spatial.effectAlpha, ...
    'support',spatial.support);
end


function drawMap(ax,object,map,colors,colorLimit,markEndpoints)
hold(ax,'on');
patch(ax,double(object.X),double(object.Y), ...
    [0.91 0.91 0.91],'EdgeColor','none');
set(ax,'YDir','normal');
xlim(ax,[map.xGrid(1) map.xGrid(end)]);
ylim(ax,[map.yGrid(1) map.yGrid(end)]);
axis(ax,'image');
axis(ax,'off');
effectImage = imagesc(ax,map.xGrid,map.yGrid,map.effect);
set(effectImage,'AlphaData',map.effectAlpha);
plot(ax,object.X,object.Y,'-', ...
    'Color',[0.17 0.17 0.17],'LineWidth',1.15);
if markEndpoints
    plot(ax,object.cues(:,1),object.cues(:,2),'o', ...
        'MarkerFaceColor',[0.05 0.05 0.05], ...
        'MarkerEdgeColor','w','MarkerSize',23, ...
        'LineWidth',1.5);
    text(ax,object.cues(1,1),object.cues(1,2),'C', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'Color','w','FontSize',13,'FontWeight','bold');
    text(ax,object.cues(2,1),object.cues(2,2),'T', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'Color','w','FontSize',13,'FontWeight','bold');
else
    plot(ax,object.cues(1,1),object.cues(1,2),'p', ...
        'MarkerFaceColor',[0.05 0.05 0.05], ...
        'MarkerEdgeColor','w','MarkerSize',11, ...
        'LineWidth',1.0);
end
colormap(ax,colors);
caxis(ax,[-colorLimit colorLimit]);
end


function colors = divergingColors(n)
colors = interp1([0 0.5 1], ...
    [0.12 0.37 0.73; 1 1 1; 0.81 0.18 0.13], ...
    linspace(0,1,n),'linear');
end
