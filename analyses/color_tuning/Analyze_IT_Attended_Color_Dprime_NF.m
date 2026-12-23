function OUT = Analyze_IT_Attended_Color_Dprime_NF(varargin)
%ANALYZE_IT_ATTENDED_COLOR_DPRIME_NF Late IT target-color condition d-prime.
% Complementary conditions also change the overlap color; this is not an
% isolated measure of attention directed to yellow or purple.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('ExcludeOverlapQuartets', false, ...
    @(x) islogical(x) && isscalar(x));
p.addParameter('UseAbsPeakCorrection', false, ...
    @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    if opt.ExcludeOverlapQuartets
        stem = 'IT_attended_color_dprime_NF_no_overlap';
    else
        stem = 'IT_attended_color_dprime_NF';
    end
    if opt.UseAbsPeakCorrection
        stem = [stem '_abspeak'];
    end
    outputDir = fullfile(cfg.resultsDir, stem);
end

rows = table();
audits = struct([]);
for iMonkey = 1:2
    if iMonkey == 1
        suffix = 'N';
        monkeyName = 'Nilson';
        nStim = 384;
        nDays = 2;
        dayColumn = 11;
        threshold = 0.7;
        dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
        savedPath = fullfile(cfg.resultsDir, ...
            'Nilson_IT_attended_color_global', ...
            'Nilson_IT_attended_color_global.mat');
    else
        suffix = 'F';
        monkeyName = 'Figaro';
        nStim = 216;
        nDays = 3;
        dayColumn = 10;
        threshold = 0.5;
        dataDir = fullfile(cfg.dataRoot, 'Figaro');
        savedPath = fullfile(cfg.resultsDir, ...
            'Figaro_IT_attended_color_global', ...
            'Figaro_IT_attended_color_timecourses.mat');
    end
    assert(isfile(savedPath), 'Missing established IT analysis: %s', savedPath);
    saved = load(savedPath, 'OUT');
    selection = IT_functional_inclusion_N( ...
        'Monkey', suffix, 'VisualSNRThreshold', threshold);
    allSites = double(selection.siteIndexGlobal(:));
    sites = allSites(selection.included);
    assert(isequal(sites(:), double(saved.OUT.siteIndexGlobal(:))) && ...
        all(diff(allSites) == 1), ...
        '%s current IT inclusion differs from the established analysis.', ...
        monkeyName);

    [trialResponse, stimulus, day, trialIndex] = readTrials( ...
        dataDir, selection, nStim, nDays, dayColumn);
    assert(isequal(trialIndex(:), double(saved.OUT.trialIndex(:))), ...
        '%s correct-trial set differs from the established analysis.', ...
        monkeyName);
    if iMonkey == 1
        position = mod(stimulus - 1, 8) + 1;
        targetYellow = position >= 5;
        pairWithinBlock = [1 2 3 4 2 1 4 3];
        withinBlock = pairWithinBlock(position(:));
        configuration = 4 * floor((stimulus - 1) / 8) + ...
            withinBlock(:);
    else
        geometryPath = fullfile(fileparts(cfg.resultsRoot), ...
            'Figaro files', 'Tall_IT_lines_F.mat');
        G = load(geometryPath, 'ALLTAB');
        stimulusTable = double(G.ALLTAB);
        assert(size(stimulusTable, 1) == nStim && ...
            all(stimulusTable(:, 8) == ...
            repmat([ones(4, 1); 2 * ones(4, 1)], nStim / 8, 1)), ...
            'Unexpected Figaro target-color ordering.');
        targetYellow = stimulusTable(stimulus, 8) == 2;
        configuration = 4 * floor((stimulus - 1) / 8) + ...
            mod(stimulus - 1, 4) + 1;
    end
    nConfiguration = nStim / 2;
    exclusions = site_session_exclusions(suffix);
    for iExclusion = 1:height(exclusions)
        column = find(sites == double(exclusions.siteGlobal(iExclusion)), 1);
        if ~isempty(column)
            trialResponse(day == double(exclusions.day(iExclusion)), ...
                column) = NaN;
        end
    end
    overlapAudit = struct();
    if opt.ExcludeOverlapQuartets
        if iMonkey == 1
            geometryDir = cfg.matDir;
        else
            geometryDir = fullfile(fileparts(cfg.resultsRoot), ...
                'Figaro files');
        end
        geometry = load(fullfile(geometryDir, ...
            sprintf('Tall_IT_lines_%s.mat', suffix)), 'Tall_IT', 'RFrange');
        [drop, overlapAudit] = capsule_overlap_quartet_exclusion( ...
            geometry.Tall_IT, double(geometry.RFrange(:)), ...
            sites, stimulus);
        trialResponse(drop) = NaN;
    end
    if opt.UseAbsPeakCorrection
        correctionPath = fullfile(cfg.resultsDir, ...
            'Capsule_abspeak_normalization', ...
            ['ObjAtt_lines_abspeak_factors_' monkeyName '.mat']);
        correction = load(correctionPath, 'C');
        assert(all(ismember(1:nDays, double(correction.C.dayIds(:)))) && ...
            size(correction.C.factor, 1) >= max(sites), ...
            '%s absolute-peak correction does not match these sites/days.', ...
            monkeyName);
        for recordingDay = 1:nDays
            dayRows = day == recordingDay;
            dayColumn = find(correction.C.dayIds == recordingDay, 1);
            trialResponse(dayRows, :) = bsxfun(@times, ...
                trialResponse(dayRows, :), ...
                double(correction.C.factor(sites, dayColumn))');
        end
    end

    [dprime, nBalanced, nPairs, pairedP, pairedMean] = ...
        matchedDprime(trialResponse, configuration, day, targetYellow, ...
        nConfiguration, nDays);
    if ~opt.ExcludeOverlapQuartets && ~opt.UseAbsPeakCorrection
        assert(isequal(nPairs(:), ...
            double(saved.OUT.nPairedConfigurations(:))), ...
            '%s matched-configuration counts changed.', monkeyName);
    end
    savedP = double(saved.OUT.pLate(:));
    savedDifference = double(saved.OUT.lateDifference(:));
    significant = savedP < 0.05;
    localSignificant = pairedP < 0.05;
    audit = struct('monkey', monkeyName, 'nSites', numel(sites), ...
        'nTrials', numel(trialIndex), ...
        'overlapExclusion', overlapAudit, ...
        'nPairedTestDisagreements', nnz(significant ~= localSignificant), ...
        'nPairedSignDisagreements', ...
        nnz(sign(pairedMean) ~= sign(savedDifference)), ...
        'nDprimeSignDisagreements', ...
        nnz(sign(dprime(significant)) ~= ...
        sign(savedDifference(significant))), ...
        'maxPairedPDifference', max(abs(pairedP - savedP)));
    if opt.ExcludeOverlapQuartets || opt.UseAbsPeakCorrection
        assert(all(isfinite(dprime)) && all(isfinite(pairedP)) && ...
            all(nPairs >= 2), ...
            '%s has too few matched configurations after overlap exclusion.', ...
            monkeyName);
    else
        assert(all(isfinite(dprime)) && all(isfinite(pairedP)) && ...
            audit.nPairedTestDisagreements == 0 && ...
            audit.nPairedSignDisagreements == 0, ...
            '%s new response estimates disagree with established paired results.', ...
            monkeyName);
    end
    audits = [audits; audit]; %#ok<AGROW>
    reportedP = savedP;
    if opt.ExcludeOverlapQuartets || opt.UseAbsPeakCorrection
        reportedP = pairedP;
    end
    monkeyRows = table(repmat(string(monkeyName), numel(sites), 1), ...
        sites(:), dprime(:), reportedP, nPairs(:), nBalanced(:), ...
        pairedMean(:), ...
        'VariableNames', {'Monkey', 'SiteGlobal', ...
        'YellowTargetMinusPurpleTargetDprime', 'PairedP', ...
        'NMatchedConfigurations', 'NBalancedTrialsPerCondition', ...
        'PairedMeanDifference'});
    rows = [rows; monkeyRows]; %#ok<AGROW>
    if opt.ExcludeOverlapQuartets
        fprintf(['%s IT: %d sites; %d yellow and %d purple at paired ' ...
            'p<0.05 after removing %d overlapping site-quartets; ' ...
            '%d sites have no mapped RF.\n'], ...
            monkeyName, numel(sites), ...
            nnz(localSignificant & dprime > 0), ...
            nnz(localSignificant & dprime < 0), ...
            overlapAudit.nSiteQuartetsExcluded, ...
            overlapAudit.nSitesWithoutRF);
    else
        fprintf(['%s IT: %d sites; %d yellow and %d purple at paired ' ...
            'p<0.05; %d significant d-prime sign changes; max p delta %.3g.\n'], ...
            monkeyName, numel(sites), nnz(significant & dprime > 0), ...
            nnz(significant & dprime < 0), ...
            audit.nDprimeSignDisagreements, audit.maxPairedPDifference);
    end
end

OUT = struct();
OUT.siteTable = rows;
OUT.audit = audits;
OUT.excludeOverlapQuartets = opt.ExcludeOverlapQuartets;
OUT.useAbsPeakCorrection = opt.UseAbsPeakCorrection;
OUT.windowMs = [300 500];
OUT.definition = ['Balanced mean yellow-target minus purple-target ' ...
    'late trial response, divided by the square root of the mean of ' ...
    'the two Bessel-corrected late trial-response variances.'];
OUT.balance = ['Only configuration/day strata containing both conditions; ' ...
    'each contributes min(nYellow,nPurple) trials per condition ' ...
    'to the first and second moments.'];
OUT.baseline = ['The site/day prestimulus mean is subtracted from both ' ...
    'conditions before pooling moments. The paired contrast is unchanged.'];
if opt.ExcludeOverlapQuartets
    OUT.significance = ['Uncorrected paired-configuration t-test ' ...
        'recomputed after overlap exclusion at p<0.05.'];
else
    OUT.significance = ['Established uncorrected paired-configuration ' ...
        't-test at p<0.05, not a d-prime threshold.'];
end
OUT.caveat = ['Complementary stimuli also change the overlap color; ' ...
    'this is target-color condition preference, not isolated ' ...
    'attention-to-color tuning.'];
fig = makeFigure(rows);
if opt.SaveOutputs
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    save(fullfile(outputDir, 'IT_attended_color_condition_dprime_NF.mat'), ...
        'OUT', '-v7.3');
    writetable(rows, fullfile(outputDir, ...
        'IT_attended_color_condition_dprime_sites_NF.csv'));
    print(fig, fullfile(outputDir, ...
        'IT_attended_color_condition_dprime_NF.svg'), '-dsvg');
    print(fig, fullfile(outputDir, ...
        'IT_attended_color_condition_dprime_NF.png'), '-dpng', '-r180');
end
close(fig);
end

function [response, stimulus, day, trialIndex] = readTrials( ...
        dataDir, selection, nStim, nDays, dayColumn)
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
    'Unexpected time sampling in spontaneous or late response window.');
nTrials = numel(trialIndex);
nSites = nnz(selection.included);
pre = nan(nTrials, nSites);
response = nan(nTrials, nSites);
trialRow = zeros(size(valid));
trialRow(trialIndex) = 1:nTrials;
allSites = double(selection.siteIndexGlobal(:));
for firstTrial = 1:50:numel(valid)
    range = firstTrial:min(firstTrial + 49, numel(valid));
    kept = valid(range);
    if ~any(kept)
        continue;
    end
    preChunk = double(responseMat.normMUA( ...
        allSites, range, preSamples));
    lateChunk = double(responseMat.normMUA( ...
        allSites, range, lateSamples));
    preChunk = preChunk(selection.included, kept, :);
    lateChunk = lateChunk(selection.included, kept, :);
    rows = trialRow(range(kept));
    pre(rows, :) = squeeze(mean(preChunk, 3, 'omitnan'))';
    response(rows, :) = squeeze(mean(lateChunk, 3, 'omitnan'))';
end
for recordingDay = 1:nDays
    rows = day == recordingDay;
    baseline = mean(pre(rows, :), 1, 'omitnan');
    response(rows, :) = response(rows, :) - baseline;
end
end

function [dprime, nBalanced, nPairs, pairedP, pairedMean] = ...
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
assert(all(nBalanced > 1), 'Too few balanced trials for d-prime.');
muY = sumY ./ nBalanced;
muP = sumP ./ nBalanced;
varY = max(0, sumY2 ./ nBalanced - muY .^ 2) .* ...
    nBalanced ./ (nBalanced - 1);
varP = max(0, sumP2 ./ nBalanced - muP .^ 2) .* ...
    nBalanced ./ (nBalanced - 1);
pooledSD = sqrt(0.5 * (varY + varP));
assert(all(isfinite(pooledSD) & pooledSD > 0), ...
    'A site has no valid pooled late response variability.');
dprime = (muY - muP) ./ pooledSD;
nPairs = sum(isfinite(paired), 1)';
[~, pairedP] = ttest(paired, 0, 'Dim', 1);
pairedP = pairedP(:);
pairedMean = mean(paired, 1, 'omitnan')';
end

function fig = makeFigure(T)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [80 80 700 440]);
ax = axes(fig, 'Position', [0.21 0.26 0.71 0.60]);
hold(ax, 'on');
xline(ax, 0, 'Color', [0.5 0.5 0.5], 'LineWidth', 0.8);
values = double(T.YellowTargetMinusPurpleTargetDprime);
monkeys = string(T.Monkey);
groups = {'Nilson', 'Figaro'};
cutoff = 0.5;
densities = cell(2, 1);
for iGroup = 1:2
    x = max(-cutoff, min(cutoff, values(monkeys == groups{iGroup})));
    densities{iGroup} = sum(exp(-0.5 * ((x - x') / 0.035).^2), 2);
end
maxDensity = max(cellfun(@max, densities));
for iGroup = 1:2
    use = monkeys == groups{iGroup};
    x = values(use);
    pValue = double(T.PairedP(use));
    significant = pValue < 0.05;
    yBase = 3 - iGroup;
    [xDisplay, yOffset] = displayPositions( ...
        x, densities{iGroup}, maxDensity, 20261016 + iGroup, cutoff);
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
    plot(ax, quartiles([1 3]), [yBase - 0.12 yBase - 0.12], ...
        'Color', [0.16 0.16 0.16], 'LineWidth', 2.2);
    plot(ax, quartiles(2), yBase - 0.12, 'd', ...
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
end
set(ax, 'YTick', [1 2], 'YTickLabel', ...
    {sprintf('Figaro   n = %d', nnz(monkeys == "Figaro")), ...
    sprintf('Nilson   n = %d', nnz(monkeys == "Nilson"))}, ...
    'FontName', 'Arial', 'FontSize', 11, 'TickDir', 'out', 'Box', 'off');
set(ax, 'XTick', [-0.5 -0.25 0 0.25 0.5], ...
    'XTickLabel', {'< -0.5', '-0.25', '0', '0.25', '> 0.5'});
xlim(ax, [-0.6 0.6]);
ylim(ax, [0.75 2.98]);
xlabel(ax, 'Yellow-target - purple-target d''');
title(ax, 'IT target-color condition preference | 300-500 ms', ...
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
height = 0.72 * ((density - 1) / (maxDensity - 1)) .^ 0.58;
yOffset = height .* (0.05 + 0.95 * u);
xDisplay = x + 0.012 * (v - 0.5);
middle = x >= -cutoff & x <= cutoff;
xDisplay(middle) = max(-cutoff + 0.012, ...
    min(cutoff - 0.012, xDisplay(middle)));
for side = [-1 1]
    capped = side * x > cutoff;
    xDisplay(capped) = side * cutoff;
    spacing = min(0.07, 0.72 / max(1, nnz(capped) - 1));
    yOffset(capped) = 0.05 + (0:nnz(capped)-1)' * spacing;
end
end
