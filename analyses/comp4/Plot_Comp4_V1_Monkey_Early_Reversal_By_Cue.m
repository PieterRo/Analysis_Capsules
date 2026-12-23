function OUT = Plot_Comp4_V1_Monkey_Early_Reversal_By_Cue(varargin)
%PLOT_COMP4_V1_MONKEY_EARLY_REVERSAL_BY_CUE Map early D-T on the monkey.

p = inputParser;
p.addParameter('WindowMs', [60 120], @(x) isnumeric(x) && ...
    numel(x) == 2 && all(isfinite(x)) && x(1) < x(2));
p.addParameter('Alpha', 0.05, @(x) isnumeric(x) && isscalar(x) && ...
    x > 0 && x < 1);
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
predictorFile = fullfile(metadataDir, 'comp4_growth_cone_predictors_N.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'temp_figs.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
referenceFile = fullfile(metadataDir, ...
    'comp4_attention_timecourses_significant_V1_V4_IT_by_rf_object.mat');
assert(isfile(attentionFile) && isfile(selectionFile) && ...
    isfile(rfFile) && isfile(predictorFile) && ...
    isfile(geometryFile) && isfile(trialFile), ...
    'Missing a required Comp4 source file.');

A = load(attentionFile, 'resultToSave');
S = load(selectionFile, 'resultToSave');
R = load(rfFile, 'OUT');
P = load(predictorFile, 'resultToSave');
G = load(geometryFile, 'temp_figures');
source = A.resultToSave.area(1);
assert(source.area == "V1", 'Expected V1 attention results first.');
selection = S.resultToSave.siteTable;
Tall = R.OUT.Tall_Comp4;
predictor = P.resultToSave;
monkey = G.temp_figures.class2_complexity4;
assert(height(selection) == 1024 && ...
    isequal(double(selection.site), (1:1024).'), ...
    'Spontaneous-normalization table is not in global site order.');

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites, nTrials, nTimes] = size(m, 'ALLMUA');
assert(nAllSites == 1024 && size(ALLMAT,1) == nTrials && ...
    numel(timeMs) == nTimes && predictor.nSites == nAllSites && ...
    predictor.nQuartets == numel(Tall)/4, ...
    'Raw data, RF metadata, and growth predictors disagree.');
timeMask = timeMs >= opt.WindowMs(1) & timeMs < opt.WindowMs(2);
assert(any(timeMask), 'No samples lie in the early time window.');
stimulus = double(ALLMAT(:,1));
correct = ALLMAT(:,9) == 1;
assert(all(stimulus >= 1 & stimulus <= numel(Tall) & ...
    stimulus == floor(stimulus)), 'Invalid stimulus indices.');

selected = source.siteTable.validSite & ...
    source.siteTable.pValue < opt.Alpha;
sourceRows = find(selected);
sites = double(source.siteTable.site(selected));
quartets = double(source.eligibleQuartets(:));
assert(numel(sites) > 0, 'No attention-significant V1 sites.');
nExpected = nnz(source.rfObjectByQuartet(sourceRows,:) == "monkey");
siteColumn = nan(nExpected,1);
quartetColumn = nan(nExpected,1);
cueColumn = nan(nExpected,1);
xColumn = nan(nExpected,1);
yColumn = nan(nExpected,1);
growthColumn = nan(nExpected,1);
effectColumn = nan(nExpected,1);
next = 0;
for siteIndex = 1:numel(sites)
    site = sites(siteIndex);
    raw = double(squeeze(m.ALLMUA(site,:,find(timeMask))));
    assert(isequal(size(raw), [nTrials nnz(timeMask)]), ...
        'Unexpected early-window data slice for site %d.', site);
    trialMean = mean(raw, 2, 'omitnan');
    stimulusMean = accumarray(stimulus(correct), trialMean(correct), ...
        [numel(Tall) 1], @mean, NaN);
    sdSpont = double(selection.sdSpont(site));
    assert(isfinite(sdSpont) && sdSpont > 0, ...
        'Invalid spontaneous SD for site %d.', site);
    firstRow = next + 1;
    for quartetIndex = 1:numel(quartets)
        if source.rfObjectByQuartet(sourceRows(siteIndex),quartetIndex) ...
                ~= "monkey"
            continue;
        end
        quartet = quartets(quartetIndex);
        stimuli = 4 * (quartet - 1) + (1:4);
        attended = string({Tall(stimuli).attendedObject});
        target = attended == "monkey";
        assert(nnz(target) == 2 && all(isfinite(stimulusMean(stimuli))), ...
            'Quartet %d has invalid or missing stimulus responses.', ...
            quartet);
        monkeyColor = string({Tall(stimuli).monkeyColor});
        assert(nnz(target & monkeyColor == "purple") == 1 && ...
            nnz(~target & monkeyColor == "purple") == 1 && ...
            nnz(target & monkeyColor == "yellow") == 1 && ...
            nnz(~target & monkeyColor == "yellow") == 1, ...
            'Quartet %d is not color-balanced.', quartet);

        T = Tall(stimuli(1)).T;
        cueIndex = double(predictor.activeCue(site,quartet));
        x = double(T.monkeyCanonicalX(site));
        y = double(T.monkeyCanonicalY(site));
        assert(logical(T.onMonkey(site)) && ...
            ~logical(T.onCrocodile(site)) && ...
            cueIndex == double(Tall(stimuli(1)).monkeyCueIndex) && ...
            ismember(cueIndex, [1 2]) && isfinite(x) && isfinite(y) && ...
            inpolygon(x, y, monkey.X, monkey.Y), ...
            'Invalid V1 monkey-RF geometry for site %d, quartet %d.', ...
            site, quartet);

        next = next + 1;
        siteColumn(next) = site;
        quartetColumn(next) = quartet;
        cueColumn(next) = cueIndex;
        xColumn(next) = x;
        yColumn(next) = y;
        growthColumn(next) = double(predictor.growthCone(site,quartet));
        effectColumn(next) = (mean(stimulusMean(stimuli(~target))) - ...
            mean(stimulusMean(stimuli(target)))) / sdSpont;
    end
    assert(next - firstRow + 1 == ...
        nnz(source.rfObjectByQuartet(sourceRows(siteIndex),:) == "monkey"), ...
        'Monkey quartet count mismatch for site %d.', site);
    if opt.Verbose && (siteIndex == 1 || mod(siteIndex,20) == 0 || ...
            siteIndex == numel(sites))
        fprintf('V1 monkey early spatial map: site %d/%d\n', ...
            siteIndex, numel(sites));
    end
end
assert(next == nExpected && all(isfinite(effectColumn)) && ...
    all(isfinite(growthColumn)), 'Missing early effects or predictors.');
samples = table(siteColumn, quartetColumn, cueColumn, xColumn, ...
    yColumn, growthColumn, effectColumn, ...
    'VariableNames', {'site', 'quartet', 'cueIndex', 'x', 'y', ...
    'growthCone', 'distractorMinusTarget'});

reconstructionMaxError = NaN;
if isfile(referenceFile) && isequal(opt.WindowMs(:).', [60 120])
    C = load(referenceFile, 'resultToSave');
    reference = C.resultToSave;
    assert(isequal(double(reference.area(1).sites(:)), sites(:)) && ...
        reference.area(1).rfObject == "monkey", ...
        'Saved time-course population differs from this selection.');
    referenceWindow = reference.timeMs >= 60 & reference.timeMs < 120;
    errorBySite = nan(numel(sites),1);
    for siteIndex = 1:numel(sites)
        rows = samples.site == sites(siteIndex);
        measured = mean(samples.distractorMinusTarget(rows));
        expected = mean(reference.area(1).distractorBySite( ...
            siteIndex,referenceWindow) - ...
            reference.area(1).targetBySite( ...
            siteIndex,referenceWindow));
        errorBySite(siteIndex) = abs(measured - expected);
    end
    reconstructionMaxError = max(errorBySite);
    assert(reconstructionMaxError < 1e-5, ...
        'Early sample effects do not reproduce saved monkey time courses.');
end

maps = struct([]);
summaryRows = cell(2,1);
for cueIndex = 1:2
    cueSamples = samples(samples.cueIndex == cueIndex,:);
    assert(~isempty(cueSamples), 'No monkey RF samples for cue %d.', ...
        cueIndex);
    map = makeMap(cueSamples, monkey, opt);
    if isempty(maps)
        maps = map;
    else
        maps(end+1,1) = map; %#ok<AGROW>
    end
    siteMeans = accumarray(cueSamples.site, ...
        cueSamples.distractorMinusTarget, [1024 1], @mean, NaN);
    siteMeans = siteMeans(isfinite(siteMeans));
    summaryRows{cueIndex} = table(cueIndex, height(cueSamples), ...
        numel(siteMeans), mean(siteMeans), ...
        std(siteMeans)/sqrt(numel(siteMeans)), ...
        mean(siteMeans > 0), ...
        'VariableNames', {'cueIndex', 'nSiteQuartets', 'nSites', ...
        'meanSiteDMinusT', 'semSiteDMinusT', ...
        'fractionSitesDGreaterThanT'});
end
summary = vertcat(summaryRows{:});
finiteFields = [maps(1).effect(maps(1).support); ...
    maps(2).effect(maps(2).support)];
colorLimit = max(0.05, prctile(abs(finiteFields), 95));
coverageLimit = max([maps(1).coverage(:); maps(2).coverage(:)]);

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 V1 monkey early D-T spatial profile by cue', ...
    'NumberTitle', 'off', 'Position', [60 60 1700 990]);
layout = tiledlayout(h, 2, 2, 'Padding', 'loose', ...
    'TileSpacing', 'loose');
effectColors = divergingColors(256);
for cueIndex = 1:2
    ax = nexttile(layout, cueIndex);
    drawSilhouette(ax, monkey, maps(cueIndex));
    imageHandle = imagesc(ax, maps(cueIndex).xGrid, ...
        maps(cueIndex).yGrid, maps(cueIndex).effect);
    set(imageHandle, 'AlphaData', maps(cueIndex).effectAlpha);
    plotOutlineAndCues(ax, monkey, cueIndex);
    colormap(ax, effectColors);
    caxis(ax, [-colorLimit colorLimit]);
    cb = colorbar(ax);
    cb.Label.String = 'Early D - T (spontaneous SD)';
    title(ax, sprintf('Cue %d | early D - T', cueIndex), ...
        'FontWeight', 'bold');

    ax = nexttile(layout, 2 + cueIndex);
    drawSilhouette(ax, monkey, maps(cueIndex));
    coverageImage = imagesc(ax, maps(cueIndex).xGrid, ...
        maps(cueIndex).yGrid, maps(cueIndex).coverage);
    set(coverageImage, 'AlphaData', ...
        0.85 * double(maps(cueIndex).shapeMask));
    plotOutlineAndCues(ax, monkey, cueIndex);
    colormap(ax, flipud(gray(256)));
    caxis(ax, [0 coverageLimit]);
    cb = colorbar(ax);
    cb.Label.String = 'Smoothed site-quartet coverage';
    title(ax, sprintf('Cue %d | sampling coverage', cueIndex), ...
        'FontWeight', 'bold');
end
title(layout, sprintf('V1 monkey RFs | early D - T, %g-%g ms', ...
    opt.WindowMs(1), opt.WindowMs(2)), 'FontWeight', 'bold');
xlabel(layout, sprintf(['%d sites selected by pooled 300-500 ms ' ...
    'attention (p<%.2f). Red: D>T; blue: T>D; grey: low support.'], ...
    numel(sites), opt.Alpha));

OUT = struct();
OUT.description = ['Early distractor-minus-target response for ' ...
    'attention-significant V1 monkey-only RF site-quartets, separately ' ...
    'for monkey cue 1 and cue 2. Each quartet averages one purple and ' ...
    'one yellow stimulus per attention condition. Each site has equal ' ...
    'total weight within a cue in the spatial smoother. These maps ' ...
    'are descriptive, not pixelwise significance tests.'];
OUT.samples = samples;
OUT.maps = maps;
OUT.summary = summary;
OUT.windowMs = opt.WindowMs;
OUT.reconstructionMaxError = reconstructionMaxError;
OUT.colorLimit = colorLimit;
OUT.options = opt;
OUT.sourceFiles = {attentionFile, selectionFile, rfFile, ...
    predictorFile, geometryFile, trialFile, referenceFile};
OUT.figure = h;
disp(summary);
fprintf('Maximum saved time-course reconstruction error: %.3g SD\n', ...
    reconstructionMaxError);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = sprintf('comp4_V1_monkey_early_DminusT_by_cue_%g_%gms', ...
        opt.WindowMs(1), opt.WindowMs(2));
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultFile = fullfile(metadataDir, [stem '.mat']);
    summaryFile = fullfile(metadataDir, [stem '_summary.csv']);
    print(h, pngFile, '-dpng', '-r220');
    set(h, 'PaperUnits', 'inches', 'PaperSize', [17 9.9], ...
        'PaperPosition', [0 0 17 9.9]);
    print(h, pdfFile, '-dpdf', '-painters');
    savefig(h, figFile);
    resultToSave = rmfield(OUT, 'figure');
    save(resultFile, 'resultToSave', '-v7.3');
    writetable(summary, summaryFile);
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.resultFile = resultFile;
    OUT.summaryFile = summaryFile;
    fprintf('Saved %s\n', pngFile);
end
end


function map = makeMap(samples, monkey, opt)
xGrid = floor(min(double(monkey.X))) - 25 : ...
    ceil(max(double(monkey.X))) + 25;
yGrid = floor(min(double(monkey.Y))) - 25 : ...
    ceil(max(double(monkey.Y))) + 25;
[X, Y] = meshgrid(xGrid, yGrid);
shapeMask = inpolygon(X, Y, double(monkey.X), double(monkey.Y));
height = numel(yGrid);
width = numel(xGrid);
xi = round(samples.x) - xGrid(1) + 1;
yi = round(samples.y) - yGrid(1) + 1;
assert(all(xi >= 1 & xi <= width & yi >= 1 & yi <= height), ...
    'A monkey RF sample falls outside the map frame.');
linearIndex = sub2ind([height width], yi, xi);
countsBySite = accumarray(samples.site, 1, [1024 1], @sum, 0);
siteWeight = 1 ./ countsBySite(samples.site);
weightedCount = reshape(accumarray(linearIndex, siteWeight, ...
    [height * width 1], @sum, 0), height, width);
weightedEffect = reshape(accumarray(linearIndex, ...
    siteWeight .* samples.distractorMinusTarget, ...
    [height * width 1], @sum, 0), height, width);
rawCount = reshape(accumarray(linearIndex, 1, ...
    [height * width 1], @sum, 0), height, width);

radius = max(1, ceil(3 * opt.SmoothSigmaPx));
coordinate = -radius:radius;
kernel = exp(-0.5 * (coordinate ./ opt.SmoothSigmaPx).^2);
kernel = kernel / sum(kernel);
blur = @(value) conv2(conv2(value, kernel, 'same'), kernel', 'same');
weightDensity = blur(weightedCount);
effect = blur(weightedEffect) ./ max(weightDensity, eps);
coverage = blur(rawCount);
support = shapeMask & weightDensity >= ...
    opt.SupportFraction * max(weightDensity(:));
effect(~support) = NaN;
effectAlpha = zeros(size(effect));
effectAlpha(support) = 0.9 * min(1, ...
    weightDensity(support) ./ (0.25 * max(weightDensity(:))));
map = struct('xGrid', xGrid, 'yGrid', yGrid, ...
    'shapeMask', shapeMask, 'effect', effect, ...
    'coverage', coverage, 'support', support, ...
    'effectAlpha', effectAlpha, 'weightDensity', weightDensity);
end


function drawSilhouette(ax, monkey, map)
hold(ax, 'on');
patch(ax, double(monkey.X), double(monkey.Y), [0.91 0.91 0.91], ...
    'EdgeColor', 'none');
set(ax, 'YDir', 'normal');
xlim(ax, [map.xGrid(1) map.xGrid(end)]);
ylim(ax, [map.yGrid(1) map.yGrid(end)]);
axis(ax, 'image');
axis(ax, 'off');
end


function plotOutlineAndCues(ax, monkey, cueIndex)
plot(ax, monkey.X, monkey.Y, '-', 'Color', [0.17 0.17 0.17], ...
    'LineWidth', 1.25);
inactive = 3 - cueIndex;
plot(ax, monkey.cues(inactive,1), monkey.cues(inactive,2), 'o', ...
    'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.35 0.35 0.35], ...
    'MarkerSize', 7, 'LineWidth', 1.1);
plot(ax, monkey.cues(cueIndex,1), monkey.cues(cueIndex,2), 'p', ...
    'MarkerFaceColor', [0.05 0.05 0.05], 'MarkerEdgeColor', 'w', ...
    'MarkerSize', 13, 'LineWidth', 1.2);
end


function colors = divergingColors(n)
colors = interp1([0 0.5 1], ...
    [0.12 0.37 0.73; 1 1 1; 0.81 0.18 0.13], ...
    linspace(0, 1, n), 'linear');
end
