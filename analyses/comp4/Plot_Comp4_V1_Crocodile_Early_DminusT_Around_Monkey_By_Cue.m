function OUT = Plot_Comp4_V1_Crocodile_Early_DminusT_Around_Monkey_By_Cue(varargin)
%PLOT_COMP4_V1_CROCODILE_EARLY_DMINUST_AROUND_MONKEY_BY_CUE Map early D-T outside monkey.

p = inputParser;
p.addParameter('WindowMs', [60 120], @(x) isnumeric(x) && ...
    numel(x) == 2 && all(isfinite(x)) && x(1) < x(2));
p.addParameter('MinimumCueDistanceDeg', 1.5, @(x) isnumeric(x) && ...
    isscalar(x) && isfinite(x) && x >= 0);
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
addpath(fullfile(repoRoot, 'core', 'comp4'));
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
ringFile = fullfile(metadataDir, ...
    'comp4_V1_crocodile_RF_by_monkey_cue_distance_timecourses_min_1p5deg.mat');
assert(isfile(attentionFile) && isfile(selectionFile) && ...
    isfile(rfFile) && isfile(geometryFile) && isfile(trialFile), ...
    'Missing a required Comp4 source file.');

A = load(attentionFile, 'resultToSave');
S = load(selectionFile, 'resultToSave');
R = load(rfFile, 'OUT');
G = load(geometryFile, 'temp_figures');
source = A.resultToSave.area(1);
assert(source.area == "V1", 'Expected V1 attention results first.');
selection = S.resultToSave.siteTable;
Tall = R.OUT.Tall_Comp4;
pixelsPerDegree = double(R.OUT.pixelsPerDegree);
monkey = G.temp_figures.class2_complexity4;
assert(all(size(monkey.cues) == [2 2]) && ...
    isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'Invalid monkey cues or display calibration.');

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites, nTrials, nTimes] = size(m, 'ALLMUA');
assert(nAllSites == 1024 && size(ALLMAT,1) == nTrials && ...
    numel(timeMs) == nTimes && height(selection) == nAllSites && ...
    isequal(double(selection.site(:)), (1:nAllSites).'), ...
    'Raw data and selection metadata disagree.');
timeMask = timeMs >= opt.WindowMs(1) & timeMs < opt.WindowMs(2);
assert(any(timeMask), 'No samples lie in the early time window.');
stimulus = double(ALLMAT(:,1));
correct = ALLMAT(:,9) == 1;
assert(all(stimulus == floor(stimulus) & ...
    stimulus >= 1 & stimulus <= numel(Tall)), ...
    'Invalid stimulus indices.');

selected = source.siteTable.validSite & ...
    source.siteTable.pValue < opt.Alpha;
sourceRows = find(selected);
sites = double(source.siteTable.site(selected));
quartets = double(source.eligibleQuartets(:));
assert(~isempty(sites), 'No attention-significant V1 sites.');
nExpected = nnz(source.rfObjectByQuartet(sourceRows,:) == "crocodile");
sampleSite = nan(nExpected,1);
sampleQuartet = nan(nExpected,1);
sampleCue = nan(nExpected,1);
sampleX = nan(nExpected,1);
sampleY = nan(nExpected,1);
sampleCueDistance = nan(nExpected,1);
sampleEffect = nan(nExpected,1);
next = 0;
nExcluded = 0;

for siteIndex = 1:numel(sites)
    site = sites(siteIndex);
    raw = double(squeeze(m.ALLMUA(site,:,find(timeMask))));
    assert(isequal(size(raw), [nTrials nnz(timeMask)]), ...
        'Unexpected early-window trial slice for site %d.', site);
    trialMean = mean(raw,2,'omitnan');
    stimulusMean = accumarray(stimulus(correct),trialMean(correct), ...
        [numel(Tall) 1],@mean,NaN);
    sdSpont = double(selection.sdSpont(site));
    assert(isfinite(sdSpont) && sdSpont > 0, ...
        'Invalid spontaneous SD for site %d.', site);
    used = find(source.rfObjectByQuartet(sourceRows(siteIndex),:) ...
        == "crocodile");
    for useIndex = 1:numel(used)
        quartet = quartets(used(useIndex));
        stimuli = 4 * (quartet - 1) + (1:4);
        geometry = Tall(stimuli(1));
        T = geometry.T;
        cueIndex = double(geometry.monkeyCueIndex);
        xDisplay = double(T.xDisplay(site));
        yDisplay = double(T.yDisplay(site));
        assert(logical(T.onCrocodile(site)) && ...
            ~logical(T.onMonkey(site)) && ...
            logical(T.inBounds(site)) && ...
            ismember(cueIndex,[1 2]), ...
            'Invalid V1 crocodile-only RF geometry for site %d, quartet %d.', ...
            site, quartet);
        cueDisplay = apply_comp4_similarity( ...
            double(monkey.cues(cueIndex,:)), geometry.monkeyTransform);
        cueDistanceDeg = norm([xDisplay yDisplay] - cueDisplay) ...
            / pixelsPerDegree;
        if cueDistanceDeg < opt.MinimumCueDistanceDeg
            nExcluded = nExcluded + 1;
            continue;
        end
        x = double(T.monkeyCanonicalX(site));
        y = double(T.monkeyCanonicalY(site));
        assert(isfinite(x) && isfinite(y) && ...
            ~inpolygon(x,y,double(monkey.X),double(monkey.Y)), ...
            'Crocodile RF maps inside canonical monkey for site %d, quartet %d.', ...
            site, quartet);
        attended = string({Tall(stimuli).attendedObject});
        target = attended == "crocodile";
        monkeyColor = string({Tall(stimuli).monkeyColor});
        assert(nnz(target) == 2 && ...
            nnz(target & monkeyColor == "purple") == 1 && ...
            nnz(~target & monkeyColor == "purple") == 1 && ...
            nnz(target & monkeyColor == "yellow") == 1 && ...
            nnz(~target & monkeyColor == "yellow") == 1 && ...
            all(isfinite(stimulusMean(stimuli))), ...
            'Quartet %d has invalid or missing color-balanced responses.', ...
            quartet);

        next = next + 1;
        sampleSite(next) = site;
        sampleQuartet(next) = quartet;
        sampleCue(next) = cueIndex;
        sampleX(next) = x;
        sampleY(next) = y;
        sampleCueDistance(next) = cueDistanceDeg;
        sampleEffect(next) = ...
            (mean(stimulusMean(stimuli(~target))) - ...
            mean(stimulusMean(stimuli(target)))) / sdSpont;
    end
    if opt.Verbose && (siteIndex == 1 || mod(siteIndex,20) == 0 || ...
            siteIndex == numel(sites))
        fprintf('V1 crocodile RF early spatial map: site %d/%d\n', ...
            siteIndex,numel(sites));
    end
end
assert(next + nExcluded == nExpected && ...
    all(isfinite(sampleEffect(1:next))), ...
    'Crocodile sample count or early effect mismatch.');
samples = table(sampleSite(1:next),sampleQuartet(1:next), ...
    sampleCue(1:next),sampleX(1:next),sampleY(1:next), ...
    sampleCueDistance(1:next),sampleEffect(1:next), ...
    'VariableNames',{'site','quartet','cueIndex','x','y', ...
    'cueDistanceDeg','distractorMinusTarget'});

geometryValidation = NaN;
if isfile(ringFile) && opt.MinimumCueDistanceDeg == 1.5 && ...
        isequal(opt.WindowMs(:).',[60 120])
    Q = load(ringFile,'resultToSave');
    referenceSamples = Q.resultToSave.samples;
    assert(height(referenceSamples) == height(samples) && ...
        isequal(referenceSamples.site,samples.site) && ...
        isequal(referenceSamples.quartet,samples.quartet) && ...
        isequal(referenceSamples.monkeyCueIndex,samples.cueIndex), ...
        'Spatial samples do not match saved distance-ring selection.');
    geometryValidation = max(abs( ...
        referenceSamples.distanceDeg - samples.cueDistanceDeg));
    assert(geometryValidation < 1e-10, ...
        'Spatial and ring analyses disagree on cue distance.');
end

frame = sharedFrame(samples,monkey,opt.SmoothSigmaPx);
maps = struct([]);
summaryRows = cell(2,1);
for cueIndex = 1:2
    cueSamples = samples(samples.cueIndex == cueIndex,:);
    assert(~isempty(cueSamples), ...
        'No crocodile RF samples for monkey cue %d.',cueIndex);
    map = makeMap(cueSamples,frame,opt);
    if isempty(maps)
        maps = map;
    else
        maps(end+1,1) = map; %#ok<AGROW>
    end
    siteMeans = accumarray(cueSamples.site, ...
        cueSamples.distractorMinusTarget,[1024 1],@mean,NaN);
    siteMeans = siteMeans(isfinite(siteMeans));
    summaryRows{cueIndex} = table(cueIndex,height(cueSamples), ...
        numel(siteMeans),mean(siteMeans), ...
        std(siteMeans)/sqrt(numel(siteMeans)), ...
        mean(siteMeans > 0),'VariableNames', ...
        {'cueIndex','nSiteQuartets','nSites', ...
        'meanSiteDMinusT','semSiteDMinusT', ...
        'fractionSitesDGreaterThanT'});
end
summary = vertcat(summaryRows{:});
supportedEffects = [maps(1).effect(maps(1).support); ...
    maps(2).effect(maps(2).support)];
assert(~isempty(supportedEffects), 'No supported pixels in the spatial maps.');
colorLimit = max(0.05,prctile(abs(supportedEffects),95));

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color','w','Visible',visibleState, ...
    'Name','Comp4 V1 crocodile early D-T around canonical monkey', ...
    'NumberTitle','off','Position',[45 45 1660 1320]);
layout = tiledlayout(h,2,2,'Padding','loose', ...
    'TileSpacing','loose');
effectColors = divergingColors(256);
for cueIndex = 1:2
    ax = nexttile(layout,cueIndex);
    drawSilhouette(ax,monkey,frame);
    effectImage = imagesc(ax,frame.xGrid,frame.yGrid, ...
        maps(cueIndex).effect);
    set(effectImage,'AlphaData',maps(cueIndex).effectAlpha);
    plotOutlineAndCues(ax,monkey,cueIndex);
    colormap(ax,effectColors);
    caxis(ax,[-colorLimit colorLimit]);
    cb = colorbar(ax);
    cb.Label.String = 'D - T (spontaneous SD)';
    title(ax,sprintf('Cue %d | early D - T | %d site-quartets', ...
        cueIndex,summary.nSiteQuartets(cueIndex)), ...
        'FontWeight','bold');

    ax = nexttile(layout,2+cueIndex);
    drawSilhouette(ax,monkey,frame);
    coverageImage = imagesc(ax,frame.xGrid,frame.yGrid, ...
        maps(cueIndex).coverage);
    set(coverageImage,'AlphaData', ...
        0.85 * double(~frame.shapeMask & ...
        maps(cueIndex).coverage > ...
        0.01 * max(maps(cueIndex).coverage(:))));
    plotOutlineAndCues(ax,monkey,cueIndex);
    colormap(ax,flipud(gray(256)));
    caxis(ax,[0 max(maps(cueIndex).coverage(:))]);
    cb = colorbar(ax);
    cb.Label.String = 'Smoothed site-quartet coverage';
    title(ax,sprintf('Cue %d | sampling coverage | %d sites', ...
        cueIndex,summary.nSites(cueIndex)), ...
        'FontWeight','bold');
end
title(layout,sprintf(['V1 crocodile-only RFs around the canonical monkey | ' ...
    '%g-%g ms D - T'],opt.WindowMs(1),opt.WindowMs(2)), ...
    'FontWeight','bold');
xlabel(layout,sprintf(['Centers >= %g deg from monkey cue; ' ...
    'sites selected by pooled 300-500 ms attention (p<%.2f). ' ...
    'Red: D>T; blue: T>D; grey: monkey silhouette.'], ...
    opt.MinimumCueDistanceDeg,opt.Alpha));

OUT = struct();
OUT.description = ['Early distractor-minus-target response for ' ...
    'attention-significant V1 crocodile-only RF site-quartets, ' ...
    'projected into the canonical monkey frame and split by monkey ' ...
    'cue. RF centers inside the minimum cue distance are excluded. ' ...
    'Each quartet averages one purple and one yellow stimulus per ' ...
    'attention condition. Each site has equal total weight within ' ...
    'a cue in the spatial smoother. Maps are descriptive, not ' ...
    'pixelwise significance tests.'];
OUT.samples = samples;
OUT.maps = maps;
OUT.summary = summary;
OUT.windowMs = opt.WindowMs;
OUT.nExcludedSiteQuartets = nExcluded;
OUT.geometryValidationMaxErrorDeg = geometryValidation;
OUT.colorLimit = colorLimit;
OUT.options = opt;
OUT.sourceFiles = {attentionFile,selectionFile,rfFile, ...
    geometryFile,trialFile,ringFile};
OUT.figure = h;
fprintf('V1 crocodile RF early D-T around monkey\n');
fprintf('Excluded %d/%d site-quartets within %g deg of monkey cue\n', ...
    nExcluded,nExpected,opt.MinimumCueDistanceDeg);
disp(summary);
fprintf('Distance-validation maximum error: %.3g deg\n', ...
    geometryValidation);

if opt.SaveOutputs
    if exist(figuresDir,'dir') ~= 7
        mkdir(figuresDir);
    end
    suffix = strrep(num2str(opt.MinimumCueDistanceDeg),'.','p');
    stem = sprintf(['comp4_V1_crocodile_early_DminusT_around_monkey_' ...
        'by_cue_%g_%gms_min_%sdeg'], ...
        opt.WindowMs(1),opt.WindowMs(2),suffix);
    pngFile = fullfile(figuresDir,[stem '.png']);
    pdfFile = fullfile(figuresDir,[stem '.pdf']);
    figFile = fullfile(figuresDir,[stem '.fig']);
    resultFile = fullfile(metadataDir,[stem '.mat']);
    summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
    print(h,pngFile,'-dpng','-r220');
    set(h,'PaperUnits','inches','PaperSize',[16.6 13.2], ...
        'PaperPosition',[0 0 16.6 13.2]);
    print(h,pdfFile,'-dpdf','-painters');
    savefig(h,figFile);
    resultToSave = rmfield(OUT,'figure');
    save(resultFile,'resultToSave','-v7.3');
    writetable(summary,summaryFile);
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.resultFile = resultFile;
    OUT.summaryFile = summaryFile;
    fprintf('Saved %s\n',pngFile);
end
end


function frame = sharedFrame(samples,monkey,sigmaPx)
margin = max(25,ceil(3*sigmaPx));
xGrid = floor(min([double(monkey.X(:)); samples.x])) - margin : ...
    ceil(max([double(monkey.X(:)); samples.x])) + margin;
yGrid = floor(min([double(monkey.Y(:)); samples.y])) - margin : ...
    ceil(max([double(monkey.Y(:)); samples.y])) + margin;
[X,Y] = meshgrid(xGrid,yGrid);
frame = struct('xGrid',xGrid,'yGrid',yGrid, ...
    'shapeMask',inpolygon(X,Y,double(monkey.X),double(monkey.Y)));
end


function map = makeMap(samples,frame,opt)
heightPx = numel(frame.yGrid);
widthPx = numel(frame.xGrid);
xi = round(samples.x) - frame.xGrid(1) + 1;
yi = round(samples.y) - frame.yGrid(1) + 1;
assert(all(xi >= 1 & xi <= widthPx & ...
    yi >= 1 & yi <= heightPx), ...
    'A crocodile RF sample falls outside the map frame.');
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
support = ~frame.shapeMask & weightDensity >= ...
    opt.SupportFraction * max(weightDensity(:));
effect(~support) = NaN;
effectAlpha = zeros(size(effect));
effectAlpha(support) = 0.9 * min(1, ...
    weightDensity(support) ./ (0.25*max(weightDensity(:))));
map = struct('effect',effect,'coverage',coverage, ...
    'support',support,'effectAlpha',effectAlpha, ...
    'weightDensity',weightDensity);
end


function drawSilhouette(ax,monkey,frame)
hold(ax,'on');
patch(ax,double(monkey.X),double(monkey.Y), ...
    [0.91 0.91 0.91],'EdgeColor','none');
set(ax,'YDir','normal');
xlim(ax,[frame.xGrid(1) frame.xGrid(end)]);
ylim(ax,[frame.yGrid(1) frame.yGrid(end)]);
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
