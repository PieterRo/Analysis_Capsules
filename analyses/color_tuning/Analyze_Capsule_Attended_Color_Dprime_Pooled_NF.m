function OUT = Analyze_Capsule_Attended_Color_Dprime_Pooled_NF(varargin)
%ANALYZE_CAPSULE_ATTENDED_COLOR_DPRIME_POOLED_NF Global target-color contrast.
% Complementary stimuli also change overlap color, so this is not an
% isolated measure of attention to a color.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('ITSiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('ExcludeOverlapQuartets', false, ...
    @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    if opt.ExcludeOverlapQuartets
        outputDir = fullfile(cfg.resultsDir, ...
            'Capsule_attended_color_dprime_pooled_NF_no_overlap');
    else
        outputDir = fullfile(cfg.resultsDir, ...
            'Capsule_attended_color_dprime_pooled_NF');
    end
end
itPath = char(opt.ITSiteTable);
if isempty(itPath)
    if opt.ExcludeOverlapQuartets
        itFolder = 'IT_attended_color_dprime_NF_no_overlap';
    else
        itFolder = 'IT_attended_color_dprime_NF';
    end
    itPath = fullfile(cfg.resultsDir, itFolder, ...
        'IT_attended_color_condition_dprime_sites_NF.csv');
end
assert(isfile(itPath), 'Run the established IT d-prime analysis first: %s', ...
    itPath);
itRows = readtable(itPath);
assert(all(ismember({'Monkey', 'SiteGlobal', ...
    'YellowTargetMinusPurpleTargetDprime', 'PairedP', ...
    'NMatchedConfigurations', 'NBalancedTrialsPerCondition', ...
    'PairedMeanDifference'}, itRows.Properties.VariableNames)), ...
    'The IT site table has unexpected columns.');
itRows.Monkey = string(itRows.Monkey);
itRows.Area = repmat("IT", height(itRows), 1);
itRows = itRows(:, {'Monkey', 'Area', 'SiteGlobal', ...
    'YellowTargetMinusPurpleTargetDprime', 'PairedP', ...
    'NMatchedConfigurations', 'NBalancedTrialsPerCondition', ...
    'PairedMeanDifference'});

rows = table();
selectionSummary = table();
overlapAudits = struct([]);
for iMonkey = 1:2
    if iMonkey == 1
        suffix = 'N';
        monkeyName = 'Nilson';
        threshold = 0.7;
        nStim = 384;
        nDays = 2;
        dayColumn = 11;
        dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
        geometryDir = cfg.matDir;
        responsePath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
        response = load_capsules_struct_exclusion_aware( ...
            responsePath, suffix, 'cfg', cfg);
    else
        suffix = 'F';
        monkeyName = 'Figaro';
        threshold = 0.5;
        nStim = 216;
        nDays = 3;
        dayColumn = 10;
        dataDir = fullfile(cfg.dataRoot, 'Figaro');
        geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
        responsePath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
        response = load_capsules_struct_exclusion_aware( ...
            responsePath, suffix, 'cfg', cfg, 'sessions', [1 2 3], ...
            'dayCol', 10, 'expectedMaxStim', 216);
    end
    for iArea = 1:2
        area = {'V1', 'V4'};
        area = area{iArea};
        geometry = load(fullfile(geometryDir, ...
            sprintf('Tall_%s_lines_%s.mat', area, suffix)));
        tall = geometry.(sprintf('Tall_%s', area));
        if isfield(geometry, 'RFrange')
            globalSites = double(geometry.RFrange(:));
        else
            assert(strcmp(area, 'V1'), ...
                'Only V1 geometry may omit RFrange.');
            globalSites = (1:height(tall(1).T))';
        end
        assert(numel(tall) == nStim && ...
            height(tall(1).T) == numel(globalSites) && ...
            all(globalSites >= 1 & globalSites <= ...
            size(response.meanAct, 1)), ...
            '%s %s geometry and response dimensions differ.', ...
            monkeyName, area);
        localResponse = response;
        localResponse.meanAct = response.meanAct(globalSites, :, :);
        localResponse.meanSqAct = response.meanSqAct(globalSites, :, :);
        if ~isvector(response.nTrials)
            localResponse.nTrials = response.nTrials(globalSites, :);
        end
        snr = compute_snr_per_color_sites( ...
            localResponse, tall, (1:numel(globalSites))', ...
            'Verbose', false);
        bestSNR = max([snr.yellowEarly(:), snr.yellowLate(:), ...
            snr.purpleEarly(:), snr.purpleLate(:)], [], 2, 'omitnan');
        keep = isfinite(bestSNR) & bestSNR > threshold;
        sites = globalSites(keep);
        assert(~isempty(sites), '%s %s has no visually responsive sites.', ...
            monkeyName, area);
        [trialResponse, stimulus, day] = readTrials( ...
            dataDir, sites, nStim, nDays, dayColumn, suffix);
        if opt.ExcludeOverlapQuartets
            [drop, overlapAudit] = capsule_overlap_quartet_exclusion( ...
                tall, globalSites, sites, stimulus);
            trialResponse(drop) = NaN;
            overlapAudit.monkey = monkeyName;
            overlapAudit.area = area;
            overlapAudits = [overlapAudits; overlapAudit]; %#ok<AGROW>
        end
        [configuration, targetYellow] = trialConditions( ...
            stimulus, suffix, geometryDir);
        [dprime, pairedP, nPairs, nBalanced, pairedMean] = ...
            matchedDprime(trialResponse, configuration, day, ...
            targetYellow, nStim / 2, nDays);
        valid = isfinite(dprime) & isfinite(pairedP) & nPairs >= 2;
        assert(all(valid), ...
            '%s %s has included sites without valid matched d-prime.', ...
            monkeyName, area);
        areaRows = table(repmat(string(monkeyName), numel(sites), 1), ...
            repmat(string(area), numel(sites), 1), sites(:), ...
            dprime(:), pairedP(:), nPairs(:), nBalanced(:), ...
            pairedMean(:), ...
            'VariableNames', itRows.Properties.VariableNames);
        rows = [rows; areaRows]; %#ok<AGROW>
        selectionSummary = [selectionSummary; ...
            table(string(monkeyName), string(area), threshold, ...
            numel(globalSites), numel(sites), ...
            nnz(pairedP < 0.05 & dprime > 0), ...
            nnz(pairedP < 0.05 & dprime < 0), ...
            'VariableNames', {'Monkey', 'Area', 'SNRThreshold', ...
            'NRecordedSites', 'NIncludedSites', ...
            'NYellowSignificant', 'NPurpleSignificant'})]; %#ok<AGROW>
        fprintf('%s %s: %d included; %d yellow, %d purple p<0.05.\n', ...
            monkeyName, area, numel(sites), ...
            nnz(pairedP < 0.05 & dprime > 0), ...
            nnz(pairedP < 0.05 & dprime < 0));
    end
end
rows = [rows; itRows];
assert(height(rows) == numel(unique(rows.Monkey + "_" + ...
    rows.Area + "_" + string(rows.SiteGlobal))), ...
    'Duplicate monkey-area-site combinations.');

OUT = struct();
OUT.siteTable = rows;
OUT.selectionSummary = selectionSummary;
OUT.excludeOverlapQuartets = opt.ExcludeOverlapQuartets;
OUT.overlapAudits = overlapAudits;
OUT.windowMs = [300 500];
OUT.definition = ['Balanced yellow-target minus purple-target late ' ...
    'response, divided by pooled Bessel-corrected late trial-response SD.'];
OUT.balance = ['Both target-color conditions required within each ' ...
    'configuration and recording day; moments weighted by the smaller ' ...
    'condition trial count.'];
OUT.siteSelection = ['V1/V4: best early/late yellow/purple visual SNR ' ...
    '>0.7 Nilson or >0.5 Figaro. IT: established functional inclusion.'];
if opt.ExcludeOverlapQuartets
    OUT.siteSelection = [OUT.siteSelection ...
        ' Site-quartets with an RF center in the capsule overlap are ' ...
        'excluded; sites without a mapped RF center retain all quartets.'];
else
    OUT.siteSelection = [OUT.siteSelection ...
        ' No additional RF-location restriction in the target-color contrast.'];
end
OUT.significance = ['Uncorrected paired-configuration p<0.05; ' ...
    'not a d-prime threshold.'];
OUT.caveat = ['Complementary stimuli also differ in overlap color; ' ...
    'this is target-color condition preference, not isolated ' ...
    'attention-to-color tuning.'];
fig = makeFigure(rows);
if opt.SaveOutputs
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    save(fullfile(outputDir, ...
        'Capsule_attended_color_dprime_pooled_NF.mat'), 'OUT', '-v7.3');
    writetable(rows, fullfile(outputDir, ...
        'Capsule_attended_color_dprime_sites_NF.csv'));
    writetable(selectionSummary, fullfile(outputDir, ...
        'Capsule_attended_color_dprime_selection_NF.csv'));
    print(fig, fullfile(outputDir, ...
        'Capsule_attended_color_dprime_pooled_NF.svg'), '-dsvg');
    print(fig, fullfile(outputDir, ...
        'Capsule_attended_color_dprime_pooled_NF.png'), '-dpng', '-r180');
end
close(fig);
end

function [response, stimulus, day] = readTrials( ...
        dataDir, sites, nStim, nDays, dayColumn, suffix)
trialMat = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
responseMat = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
ALLMAT = double(trialMat.ALLMAT);
tb = double(trialMat.tb);
tb = tb(:);
stimulusAll = ALLMAT(:, 1);
valid = ALLMAT(:, 9) == 1 & ...
    ismember(ALLMAT(:, dayColumn), 1:nDays) & ...
    isfinite(stimulusAll) & stimulusAll == floor(stimulusAll) & ...
    stimulusAll >= 1 & stimulusAll <= nStim;
trialIndex = find(valid);
stimulus = stimulusAll(trialIndex);
day = ALLMAT(trialIndex, dayColumn);
preSamples = find(tb >= -200 & tb < 0);
if nStim == 384
    lateSamples = find(tb >= 300 & tb <= 500);
else
    lateSamples = find(tb >= 300 & tb < 500);
end
assert(numel(preSamples) == 200 && numel(lateSamples) == 200, ...
    'Unexpected spontaneous or late time-window sampling.');
response = nan(numel(trialIndex), numel(sites));
pre = nan(size(response));
siteRange = min(sites):max(sites);
siteRows = sites - min(sites) + 1;
trialRow = zeros(size(valid));
trialRow(trialIndex) = 1:numel(trialIndex);
for firstTrial = 1:50:numel(valid)
    range = firstTrial:min(firstTrial + 49, numel(valid));
    kept = valid(range);
    if ~any(kept)
        continue;
    end
    preChunk = double(responseMat.normMUA( ...
        siteRange, range, preSamples));
    lateChunk = double(responseMat.normMUA( ...
        siteRange, range, lateSamples));
    preChunk = preChunk(siteRows, :, :);
    lateChunk = lateChunk(siteRows, :, :);
    rows = trialRow(range(kept));
    pre(rows, :) = squeeze(mean(preChunk(:, kept, :), 3, ...
        'omitnan'))';
    response(rows, :) = squeeze(mean(lateChunk(:, kept, :), 3, ...
        'omitnan'))';
end
exclusions = site_session_exclusions(suffix);
for iExclusion = 1:height(exclusions)
    column = find(sites == double(exclusions.siteGlobal(iExclusion)), 1);
    if ~isempty(column)
        rows = day == double(exclusions.day(iExclusion));
        pre(rows, column) = NaN;
        response(rows, column) = NaN;
    end
end
for recordingDay = 1:nDays
    rows = day == recordingDay;
    baseline = mean(pre(rows, :), 1, 'omitnan');
    response(rows, :) = response(rows, :) - baseline;
end
end

function [configuration, targetYellow] = trialConditions( ...
        stimulus, suffix, geometryDir)
if strcmp(suffix, 'N')
    position = mod(stimulus - 1, 8) + 1;
    targetYellow = position >= 5;
    pairWithinBlock = [1 2 3 4 2 1 4 3];
    withinBlock = pairWithinBlock(position(:));
    configuration = 4 * floor((stimulus - 1) / 8) + ...
        withinBlock(:);
else
    G = load(fullfile(geometryDir, 'Tall_IT_lines_F.mat'), 'ALLTAB');
    stimulusTable = double(G.ALLTAB);
    assert(size(stimulusTable, 1) == 216 && ...
        all(stimulusTable(:, 8) == ...
        repmat([ones(4, 1); 2 * ones(4, 1)], 27, 1)), ...
        'Unexpected Figaro target-color ordering.');
    targetYellow = stimulusTable(stimulus, 8) == 2;
    configuration = 4 * floor((stimulus - 1) / 8) + ...
        mod(stimulus - 1, 4) + 1;
end
end

function [dprime, pairedP, nPairs, nBalanced, pairedMean] = ...
        matchedDprime(response, configuration, day, targetYellow, ...
        nConfiguration, nDays)
nSites = size(response, 2);
yellowRows = cell(nConfiguration, nDays);
purpleRows = cell(nConfiguration, nDays);
for q = 1:nConfiguration
    for d = 1:nDays
        yellowRows{q, d} = find(configuration == q & day == d & ...
            targetYellow);
        purpleRows{q, d} = find(configuration == q & day == d & ...
            ~targetYellow);
    end
end
sumY = zeros(nSites, 1);
sumY2 = zeros(nSites, 1);
sumP = zeros(nSites, 1);
sumP2 = zeros(nSites, 1);
nBalanced = zeros(nSites, 1);
paired = nan(nConfiguration, nSites);
for iSite = 1:nSites
    dayDifferences = nan(nConfiguration, nDays);
    for q = 1:nConfiguration
        for d = 1:nDays
            yellow = response(yellowRows{q, d}, iSite);
            purple = response(purpleRows{q, d}, iSite);
            yellow = yellow(isfinite(yellow));
            purple = purple(isfinite(purple));
            nEff = min(numel(yellow), numel(purple));
            if nEff == 0
                continue;
            end
            muY = mean(yellow);
            muP = mean(purple);
            sumY(iSite) = sumY(iSite) + nEff * muY;
            sumY2(iSite) = sumY2(iSite) + nEff * mean(yellow .^ 2);
            sumP(iSite) = sumP(iSite) + nEff * muP;
            sumP2(iSite) = sumP2(iSite) + nEff * mean(purple .^ 2);
            nBalanced(iSite) = nBalanced(iSite) + nEff;
            dayDifferences(q, d) = muY - muP;
        end
    end
    paired(:, iSite) = mean(dayDifferences, 2, 'omitnan');
end
muY = sumY ./ nBalanced;
muP = sumP ./ nBalanced;
varY = max(0, sumY2 ./ nBalanced - muY .^ 2) .* ...
    nBalanced ./ (nBalanced - 1);
varP = max(0, sumP2 ./ nBalanced - muP .^ 2) .* ...
    nBalanced ./ (nBalanced - 1);
pooledSD = sqrt(0.5 * (varY + varP));
dprime = (muY - muP) ./ pooledSD;
nPairs = sum(isfinite(paired), 1)';
[~, pairedP] = ttest(paired, 0, 'Dim', 1);
pairedP = pairedP(:);
pairedMean = mean(paired, 1, 'omitnan')';
end

function fig = makeFigure(T)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [80 80 700 560]);
ax = axes(fig, 'Position', [0.20 0.25 0.72 0.66]);
hold(ax, 'on');
xline(ax, 0, 'Color', [0.5 0.5 0.5], 'LineWidth', 0.8);
values = double(T.YellowTargetMinusPurpleTargetDprime);
areas = string(T.Area);
areaNames = {'V1', 'V4', 'IT'};
cutoff = 0.5;
densities = cell(3, 1);
for iArea = 1:3
    x = max(-cutoff, min(cutoff, values(areas == areaNames{iArea})));
    densities{iArea} = sum(exp(-0.5 * ((x - x') / 0.035).^2), 2);
end
maxDensity = max(cellfun(@max, densities));
labels = cell(3, 1);
for iArea = 1:3
    use = areas == areaNames{iArea};
    x = values(use);
    significant = double(T.PairedP(use)) < 0.05;
    yBase = 4 - iArea;
    [xDisplay, yOffset] = displayPositions( ...
        x, densities{iArea}, maxDensity, 20261017 + iArea, cutoff);
    y = yBase + yOffset;
    plot(ax, [-0.6 0.6], [yBase yBase], '-', ...
        'Color', [0.82 0.82 0.82], 'LineWidth', 0.6);
    scatter(ax, xDisplay(~significant), y(~significant), 21 * 1.3^2, ...
        [0.72 0.74 0.76], 'filled');
    scatter(ax, xDisplay(significant & x < 0), y(significant & x < 0), ...
        21 * 1.3^2, [0.45 0.26 0.62], 'filled');
    scatter(ax, xDisplay(significant & x > 0), y(significant & x > 0), ...
        21 * 1.3^2, [0.74 0.53 0.02], 'filled');
    quartiles = prctile(x, [25 50 75]);
    plot(ax, quartiles([1 3]), [yBase - 0.13 yBase - 0.13], ...
        'Color', [0.16 0.16 0.16], 'LineWidth', 2.2);
    plot(ax, quartiles(2), yBase - 0.13, 'd', ...
        'MarkerSize', 5, 'MarkerFaceColor', [0.16 0.16 0.16], ...
        'MarkerEdgeColor', [0.16 0.16 0.16]);
    for side = [-1 1]
        capped = side * x > cutoff;
        if any(capped)
            text(ax, side * cutoff, yBase + max(yOffset(capped)) + 0.07, ...
                sprintf('n=%d', nnz(capped)), ...
                'HorizontalAlignment', 'center', 'FontSize', 8, ...
                'Color', [0.3 0.3 0.3]);
        end
    end
    labels{iArea} = sprintf('%s   n = %d', areaNames{iArea}, nnz(use));
end
set(ax, 'YTick', 1:3, 'YTickLabel', flipud(labels), ...
    'FontName', 'Arial', 'FontSize', 11, 'TickDir', 'out', 'Box', 'off');
set(ax, 'XTick', [-0.5 -0.25 0 0.25 0.5], ...
    'XTickLabel', {'< -0.5', '-0.25', '0', '0.25', '> 0.5'});
xlim(ax, [-0.6 0.6]);
ylim(ax, [0.75 3.98]);
xlabel(ax, 'Yellow-target - purple-target d''');
title(ax, 'Target-color condition preference | Nilson + Figaro | 300-500 ms', ...
    'FontWeight', 'normal');
h = gobjects(1, 4);
h(1) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.72 0.74 0.76], ...
    'MarkerEdgeColor', 'none');
h(2) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.45 0.26 0.62], ...
    'MarkerEdgeColor', 'none');
h(3) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [0.74 0.53 0.02], ...
    'MarkerEdgeColor', 'none');
h(4) = plot(ax, nan, nan, '-d', 'Color', [0.16 0.16 0.16], ...
    'MarkerFaceColor', [0.16 0.16 0.16]);
legend(ax, h, {'Not significant', 'Purple, p < 0.05', ...
    'Yellow, p < 0.05', 'Median and middle 50%'}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontSize', 8);
annotation(fig, 'textbox', [0.16 0.01 0.78 0.04], ...
    'String', 'Complementary conditions also differ in overlap color.', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 8, 'Color', [0.4 0.4 0.4]);
end

function [xDisplay, yOffset] = displayPositions( ...
        x, density, maxDensity, seed, cutoff)
x = x(:);
stream = RandStream('mt19937ar', 'Seed', seed);
u = rand(stream, numel(x), 1);
v = rand(stream, numel(x), 1);
height = 0.75 * ((density - 1) / (maxDensity - 1)) .^ 0.58;
yOffset = height .* (0.05 + 0.95 * u);
xDisplay = x + 0.012 * (v - 0.5);
middle = x >= -cutoff & x <= cutoff;
xDisplay(middle) = max(-cutoff + 0.012, ...
    min(cutoff - 0.012, xDisplay(middle)));
for side = [-1 1]
    capped = side * x > cutoff;
    xDisplay(capped) = side * cutoff;
    spacing = min(0.07, 0.75 / max(1, nnz(capped) - 1));
    yOffset(capped) = 0.05 + (0:nnz(capped)-1)' * spacing;
end
end
