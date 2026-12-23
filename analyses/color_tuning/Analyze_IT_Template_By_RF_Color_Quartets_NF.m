function OUT = Analyze_IT_Template_By_RF_Color_Quartets_NF(varargin)
%ANALYZE_IT_TEMPLATE_BY_RF_COLOR_QUARTETS_NF Color-attention by RF stratum.
% Defaults to IT; the Area option also supports V1 and V4.
% Each complete quartet contributes once. RF-overlap site-quartets are omitted.

p = inputParser;
p.addParameter('Area', 'IT', ...
    @(x) any(strcmpi(string(x), ["IT", "V1", "V4"])));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('ColorSiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('LateSiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('Selection', 'early-color', ...
    @(x) any(strcmpi(string(x), ["early-color", "late-attended-color"])));
p.addParameter('SmoothMs', 50, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.parse(varargin{:});
opt = p.Results;
area = upper(char(opt.Area));
selectionMode = lower(char(opt.Selection));
cfg = config();
colorPath = char(opt.ColorSiteTable);
if isempty(colorPath)
    colorPath = fullfile(cfg.resultsDir, 'Capsule_RF_color_dprime_early', ...
        'Capsule_RF_color_dprime_early_sites_NF.csv');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, sprintf( ...
        '%s_template_by_RF_color_quartets_NF', area));
end
assert(isfile(colorPath), 'Missing early RF-color site table: %s', colorPath);
colorSites = readtable(colorPath);
assert(all(ismember({'Monkey','Area','SiteGlobal', ...
    'YellowMinusPurpleDprime','PairedP'}, colorSites.Properties.VariableNames)), ...
    'Unexpected RF-color site table.');
lateSites = table();
if strcmp(selectionMode, 'late-attended-color')
    latePath = char(opt.LateSiteTable);
    if isempty(latePath)
        if strcmp(area, 'IT')
            latePath = fullfile(cfg.resultsDir, ...
                'IT_attended_color_dprime_NF_no_overlap', ...
                'IT_attended_color_condition_dprime_sites_NF.csv');
        else
            latePath = fullfile(cfg.resultsDir, ...
                'Capsule_attended_color_dprime_pooled_NF_no_overlap', ...
                'Capsule_attended_color_dprime_sites_NF.csv');
        end
    end
    assert(isfile(latePath), ...
        'Missing overlap-excluded late attended-color table: %s', latePath);
    lateSites = readtable(latePath);
    assert(all(ismember({'Monkey','SiteGlobal','PairedP', ...
        'PairedMeanDifference'}, lateSites.Properties.VariableNames)), ...
        'Unexpected late attended-color site table.');
end

names = {'Nilson', 'Figaro'};
groups = cell(2, 1);
for m = 1:2
    groups{m} = analyzeMonkey(cfg, names{m}, area, colorSites, ...
        lateSites, selectionMode, opt.SmoothMs);
end
commonTimeMs = (-185:10:485)';
for m = 1:2
    nativeTimeMs = groups{m}.timeMs;
    groups{m}.nativeTimeMs = nativeTimeMs;
    fields = {'curves', 'preferred', 'other'};
    for f = 1:numel(fields)
        field = fields{f};
        nativeCurves = groups{m}.(field);
        interpolated = nan(size(nativeCurves, 1), ...
            numel(commonTimeMs), 3);
        for c = 1:3
            interpolated(:, :, c) = interp1(nativeTimeMs, ...
                nativeCurves(:, :, c)', commonTimeMs, 'linear')';
        end
        groups{m}.(field) = interpolated;
    end
    groups{m}.timeMs = commonTimeMs;
end
OUT = struct();
OUT.area = area;
OUT.Nilson = groups{1};
OUT.Figaro = groups{2};
OUT.timeMs = groups{1}.timeMs;
if strcmp(selectionMode, 'late-attended-color')
    OUT.strata = {'RF higher early color','RF lower early color', ...
        'RF background'};
    if strcmp(area, 'IT')
        inclusionText = 'Current IT functional inclusion';
    else
        inclusionText = [area ' visual-SNR inclusion'];
    end
    OUT.selection = [inclusionText ', a defined RF center, and late ' ...
        'attended-color paired p<0.05 (uncorrected) after RF-overlap ' ...
        'site-quartet exclusion. Early RF-color significance is not required.'];
    OUT.contrast = ['Preferred attended color minus other attended ' ...
        'color; preference is defined by the overlap-excluded ' ...
        '300-500 ms paired attended-color effect. Early RF-color ' ...
        'd-prime supplies the RF-color ordering only.'];
else
    OUT.strata = {'RF preferred color','RF nonpreferred color', ...
        'RF background'};
    OUT.selection = [area ' inclusion, a defined RF center, and early ' ...
        'RF-color paired p<0.05 (uncorrected).'];
    OUT.contrast = ['Site-preferred attended color minus other ' ...
        'attended color. The preferred attended color is estimated ' ...
        'from all complete, non-overlap quartets for that site.'];
end
OUT.averaging = ['Equal weight per complete quartet within each RF stratum; ' ...
    'equal weight per recording site in group curves. Every quartet ' ...
    'must have all four responses and no RF-center overlap.'];
if strcmp(selectionMode, 'late-attended-color')
    OUT.normalization = ['Each site is divided by the largest absolute ' ...
        '0-500 ms response among the six quartet-mean condition curves ' ...
        '(three RF strata by two attended colors), after spontaneous ' ...
        'subtraction and 50-ms smoothing. The same scale is used for ' ...
        'all strata.'];
else
    OUT.normalization = ['Each site is divided by the largest absolute ' ...
        'poststimulus response among non-overlap individual stimuli ' ...
        'after spontaneous subtraction and 50-ms smoothing; the ' ...
        'same scale is used for all three strata.'];
end
OUT.uncertainty = ['Only difference curves have shaded bands: ' ...
    'plus/minus one standard error across recording sites, computed ' ...
    'on three-bin-smoothed site differences.'];
OUT.caveat = ['Within an RF-on-capsule stratum, attended color also ' ...
    'changes whether the RF capsule is target or distractor. ' ...
    'The two capsule strata and background must be read together. ' ...
    'Attended-color preference is oriented using these same quartets, ' ...
    'so these curves are descriptive rather than an independent test.'];
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
stem = sprintf('%s_template_by_RF_color_quartets_NF', area);
save(fullfile(outputDir, [stem '.mat']), 'OUT', '-v7.3');
figureHandle = plotGroup(OUT, 'Pooled');
print(figureHandle, fullfile(outputDir, ...
    [stem '.png']), '-dpng', '-r200');
print(figureHandle, fullfile(outputDir, ...
    [stem '.svg']), '-dsvg');
close(figureHandle);
for m = 1:2
    figureHandle = plotGroup(OUT, names{m});
    monkeyStem = sprintf('%s_template_by_RF_color_quartets_%s', ...
        area, names{m});
    print(figureHandle, fullfile(outputDir, [monkeyStem '.png']), ...
        '-dpng', '-r200');
    print(figureHandle, fullfile(outputDir, [monkeyStem '.svg']), '-dsvg');
    close(figureHandle);
end
fprintf('Saved %s RF-stratified attended-color analysis to %s\n', ...
    area, outputDir);
end

function result = analyzeMonkey( ...
        cfg, monkey, area, colorSites, lateSites, selectionMode, smoothMs)
if strcmp(monkey, 'Nilson')
    suffix = 'N';
    geometryDir = cfg.matDir;
    responsePath = fullfile(cfg.matDir, 'Resp_capsules_N_d20.mat');
    snrPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
    loadArgs = {'cfg', cfg};
    threshold = 0.7;
    expectedStim = 384;
else
    suffix = 'F';
    geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
    responsePath = fullfile(cfg.resultsDir, 'Resp_capsules_F_d12.mat');
    snrPath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
    loadArgs = {'cfg', cfg, 'sessions', [1 2 3], ...
        'dayCol', 10, 'expectedMaxStim', 216};
    threshold = 0.5;
    expectedStim = 216;
end
geometry = load(fullfile(geometryDir, ...
    sprintf('Tall_%s_lines_%s.mat', area, suffix)));
tall = geometry.(sprintf('Tall_%s', area));
[stimulusNumbers, order] = sort([tall.stimNum]);
assert(isequal(stimulusNumbers(:), (1:expectedStim)'), ...
    '%s geometry does not cover all stimuli.', monkey);
tall = tall(order);
if isfield(geometry, 'RFrange')
    globalSites = double(geometry.RFrange(:));
else
    assert(strcmp(area, 'V1'), 'Only V1 may omit RFrange.');
    globalSites = (1:height(tall(1).T))';
end
if strcmp(area, 'IT')
    selection = IT_functional_inclusion_N( ...
        'Monkey', suffix, 'VisualSNRThreshold', threshold);
    assert(isequal(double(selection.siteIndexGlobal(:)), globalSites), ...
        '%s inclusion and geometry site order differ.', monkey);
end
rows = colorSites(strcmp(string(colorSites.Monkey), monkey) & ...
    strcmp(string(colorSites.Area), area), :);
if strcmp(selectionMode, 'late-attended-color')
    lateMask = strcmp(string(lateSites.Monkey), monkey) & ...
        lateSites.PairedP < 0.05;
    if ismember('Area', lateSites.Properties.VariableNames)
        lateMask = lateMask & strcmp(string(lateSites.Area), area);
    else
        assert(strcmp(area, 'IT'), ...
            'The late site table lacks an area column.');
    end
    late = lateSites(lateMask, :);
    [hasLate, lateIndex] = ismember(double(rows.SiteGlobal), ...
        double(late.SiteGlobal));
    rows = rows(hasLate, :);
    lateP = double(late.PairedP(lateIndex(hasLate)));
    lateDifference = double(late.PairedMeanDifference(lateIndex(hasLate)));
    assert(all(lateDifference ~= 0), ...
        '%s has an unsigned late attended-color effect.', monkey);
else
    rows = rows(rows.PairedP < 0.05, :);
    lateP = nan(height(rows), 1);
    lateDifference = nan(height(rows), 1);
end
assert(~isempty(rows), '%s has no sites for this selection.', monkey);
[found, localSites] = ismember(double(rows.SiteGlobal), globalSites);
assert(all(found), '%s %s selected sites differ from geometry.', ...
    monkey, area);
if strcmp(area, 'IT')
    assert(all(selection.included(localSites)), ...
        '%s selected sites differ from current IT inclusion.', monkey);
end
response = load_capsules_struct_exclusion_aware( ...
    responsePath, suffix, loadArgs{:});
snrResponse = load_capsules_struct_exclusion_aware( ...
    snrPath, suffix, loadArgs{:});
assert(size(response.meanAct, 2) == expectedStim, ...
    '%s response stimulus count differs.', monkey);
localSNR = snrResponse;
localSNR.meanAct = snrResponse.meanAct(globalSites, :, :);
localSNR.meanSqAct = snrResponse.meanSqAct(globalSites, :, :);
if ~isvector(snrResponse.nTrials)
    localSNR.nTrials = snrResponse.nTrials(globalSites, :);
end
snr = compute_snr_per_color_sites(localSNR, tall, ...
    (1:numel(globalSites))', 'Verbose', false);
timeMs = mean(double(response.timeWindows), 2);
stepMs = median(diff(timeMs));
smoothBins = max(1, round(smoothMs / stepMs));
postBins = timeMs >= 0 & timeMs < 500;
lateBins = timeMs >= 300 & timeMs < 500;
assert(any(postBins) && any(lateBins), 'Unexpected response time windows.');
nSites = height(rows);
nTime = numel(timeMs);
curves = nan(nSites, nTime, 3);
preferred = nan(nSites, nTime, 3);
other = nan(nSites, nTime, 3);
counts = zeros(nSites, 3);
preferredYellow = false(nSites, 1);
scales = nan(nSites, 1);
nOverlapExcluded = zeros(nSites, 1);
quartetMembers = zeros(expectedStim / 4, 4);
for q = 1:size(quartetMembers, 1)
    block = floor((q - 1) / 2);
    if mod(q, 2) == 1
        quartetMembers(q, :) = block * 8 + [1 2 5 6];
    else
        quartetMembers(q, :) = block * 8 + [3 4 7 8];
    end
end
for k = 1:nSites
    local = localSites(k);
    site = globalSites(local);
    assert(isfinite(tall(1).T.x_px(local)) && ...
        isfinite(tall(1).T.y_px(local)), ...
        'Selected IT site %d has no RF center.', site);
    activity = squeeze(double(response.meanAct(site, :, :)));
    assert(isequal(size(activity), [expectedStim nTime]), ...
        'Unexpected response size for site %d.', site);
    if isvector(response.nTrials)
        trials = double(response.nTrials(:));
    else
        trials = double(response.nTrials(site, :))';
    end
    baseline = double(snr.muSpont(local));
    if strcmp(selectionMode, 'early-color')
        smoothedActivity = movmean(activity - baseline, smoothBins, 2, ...
            'omitnan');
        overlapStimulus = false(expectedStim, 1);
        for s = 1:expectedStim
            overlapStimulus(s) = logical(tall(s).T.overlap(local));
        end
        earlyScale = max(abs(smoothedActivity(~overlapStimulus, postBins)), ...
            [], 'all', 'omitnan');
        scales(k) = earlyScale;
        if ~(isfinite(earlyScale) && earlyScale > 0)
            continue;
        end
    end
    quartetYellow = nan(size(quartetMembers, 1), nTime, 3);
    quartetPurple = nan(size(quartetMembers, 1), nTime, 3);
    for q = 1:size(quartetMembers, 1)
        members = quartetMembers(q, :);
        overlap = false(4, 1);
        assignment = strings(4, 1);
        rfColor = strings(4, 1);
        for j = 1:4
            T = tall(members(j)).T;
            overlap(j) = logical(T.overlap(local));
            assignment(j) = string(T.assignment(local));
            rfColor(j) = lower(string(T.center_color(local)));
        end
        assert(all(overlap == overlap(1)), ...
            'Overlap differs within quartet %d.', q);
        if any(overlap)
            nOverlapExcluded(k) = nOverlapExcluded(k) + 1;
            continue;
        end
        if any(~isfinite(trials(members)) | trials(members) < 1) || ...
                any(any(~isfinite(activity(members, :))))
            continue;
        end
        targetYellow = mod(members(:) - 1, 8) >= 4;
        if all(assignment == "background")
            stratum = 3;
            yellow = mean(activity(members(targetYellow), :), 1);
            purple = mean(activity(members(~targetYellow), :), 1);
        elseif all(assignment == "target" | assignment == "distractor")
            rfYellow = contains(rfColor, 'yellow');
            rfPurple = contains(rfColor, 'purple');
            assert(all(rfYellow | rfPurple) && nnz(rfYellow) == 2 && ...
                nnz(rfPurple) == 2, ...
                'Unexpected RF-color assignment in quartet %d.', q);
            if rows.YellowMinusPurpleDprime(k) > 0
                stratum = 1;
                chosen = rfYellow;
            else
                stratum = 1;
                chosen = rfPurple;
            end
            assert(nnz(chosen & targetYellow) == 1 && ...
                nnz(chosen & ~targetYellow) == 1, ...
                'Unbalanced RF-color x target-color quartet %d.', q);
            yellow = activity(members(chosen & targetYellow), :);
            purple = activity(members(chosen & ~targetYellow), :);
            quartetYellow(q, :, stratum) = yellow - baseline;
            quartetPurple(q, :, stratum) = purple - baseline;
            stratum = 2;
            chosen = ~chosen;
            yellow = activity(members(chosen & targetYellow), :);
            purple = activity(members(chosen & ~targetYellow), :);
        else
            continue;
        end
        quartetYellow(q, :, stratum) = yellow - baseline;
        quartetPurple(q, :, stratum) = purple - baseline;
    end
    quartetTrace = quartetYellow - quartetPurple;
    pooled = mean(quartetTrace(:, :, 1:3), 3, 'omitnan');
    valid = all(isfinite(pooled), 2);
    assert(any(valid), 'No complete non-overlap quartets at site %d.', site);
    if strcmp(selectionMode, 'late-attended-color')
        preferredYellow(k) = lateDifference(k) > 0;
    else
        preferredYellow(k) = mean(pooled(valid, lateBins), 'all') > 0;
    end
    if ~preferredYellow(k)
        swap = quartetYellow;
        quartetYellow = quartetPurple;
        quartetPurple = swap;
        quartetTrace = -quartetTrace;
    end
    for c = 1:3
        usable = all(isfinite(quartetTrace(:, :, c)), 2);
        counts(k, c) = nnz(usable);
        if counts(k, c) > 0
            preferred(k, :, c) = mean(quartetYellow(usable, :, c), 1);
            other(k, :, c) = mean(quartetPurple(usable, :, c), 1);
        end
    end
    if strcmp(selectionMode, 'late-attended-color')
        conditionMeans = [reshape(preferred(k, :, :), nTime, 3)'; ...
            reshape(other(k, :, :), nTime, 3)'];
        smoothed = movmean(conditionMeans, smoothBins, 2, 'omitnan');
        scale = max(abs(smoothed(:, postBins)), [], 'all', 'omitnan');
        scales(k) = scale;
    else
        scale = earlyScale;
    end
    if ~(isfinite(scale) && scale > 0)
        preferred(k, :, :) = nan;
        other(k, :, :) = nan;
        continue;
    end
    preferred(k, :, :) = preferred(k, :, :) / scale;
    other(k, :, :) = other(k, :, :) / scale;
    curves(k, :, :) = preferred(k, :, :) - other(k, :, :);
end
assert(all(counts(:, 1) == counts(:, 2)), ...
    'Preferred and nonpreferred RF-color coverage differs.');
result = struct('monkey', monkey, 'area', area, 'timeMs', timeMs, ...
    'siteGlobal', double(rows.SiteGlobal), 'earlyColorP', rows.PairedP, ...
    'earlyColorDprime', rows.YellowMinusPurpleDprime, ...
    'nEarlyColorSignificant', nnz(rows.PairedP < 0.05), ...
    'lateAttentionP', lateP, 'lateAttentionDifference', lateDifference, ...
    'attendYellowPreferred', preferredYellow, 'curves', curves, ...
    'preferred', preferred, 'other', other, ...
    'nQuartets', counts, 'nOverlapQuartetsExcluded', nOverlapExcluded, ...
    'scale', scales, 'nSites', nSites);
fprintf(['%s %s: %d selected RF sites; quartet coverage [%d %d %d]; ' ...
    '%d overlap site-quartets removed.\n'], monkey, area, nSites, ...
    sum(counts > 0, 1), sum(nOverlapExcluded));
end

function fig = plotGroup(OUT, name)
if strcmp(name, 'Pooled')
    preferred = cat(1, OUT.Nilson.preferred, OUT.Figaro.preferred);
    other = cat(1, OUT.Nilson.other, OUT.Figaro.other);
else
    preferred = OUT.(name).preferred;
    other = OUT.(name).other;
end
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1200 760]);
top = axes(fig, 'Position', [0.10 0.55 0.63 0.35]);
bottom = axes(fig, 'Position', [0.10 0.13 0.63 0.31]);
hold(top, 'on');
hold(bottom, 'on');
colors = [0.10 0.40 0.75; 0.90 0.35 0.17; 0.25 0.53 0.30];
time = OUT.timeMs(:)';
topLines = gobjects(6, 1);
bottomLines = gobjects(3, 1);
topLabels = cell(6, 1);
bottomLabels = cell(3, 1);
bottomMeans = nan(3, numel(time));
for c = 1:3
    sitePreferred = preferred(:, :, c);
    siteOther = other(:, :, c);
    usable = all(isfinite(sitePreferred), 2) & ...
        all(isfinite(siteOther), 2);
    sitePreferred = movmean(sitePreferred(usable, :), 3, 2);
    siteOther = movmean(siteOther(usable, :), 3, 2);
    nSites = size(sitePreferred, 1);
    assert(nSites > 0, '%s has no sites in RF stratum %d.', name, c);
    topLines(2*c-1) = plot(top, time, mean(sitePreferred, 1), ...
        'Color', colors(c, :), 'LineWidth', 1.8);
    topLines(2*c) = plot(top, time, mean(siteOther, 1), '--', ...
        'Color', colors(c, :), 'LineWidth', 1.3);
    topLabels{2*c-1} = sprintf('%s | preferred attended', OUT.strata{c});
    topLabels{2*c} = sprintf('%s | other attended', OUT.strata{c});
    difference = sitePreferred - siteOther;
    bottomMeans(c, :) = mean(difference, 1);
    sem = std(difference, 0, 1) / sqrt(nSites);
    bandColor = 0.72 * ones(1, 3) + 0.28 * colors(c, :);
    fill(bottom, [time fliplr(time)], ...
        [bottomMeans(c, :) - sem fliplr(bottomMeans(c, :) + sem)], ...
        bandColor, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    bottomLabels{c} = sprintf('%s (n=%d)', OUT.strata{c}, nSites);
end
for c = 1:3
    bottomLines(c) = plot(bottom, time, bottomMeans(c, :), ...
        'Color', colors(c, :), 'LineWidth', 1.8);
end
for ax = [top bottom]
    onset = xline(ax, 0, ':', 'Color', [0.45 0.45 0.45]);
    zero = yline(ax, 0, '-', 'Color', [0.7 0.7 0.7]);
    set([onset zero], 'HandleVisibility', 'off');
    xlim(ax, [-200 500]);
    set(ax, 'FontName', 'Calibri', 'FontSize', 11, 'Box', 'off');
end
title(top, sprintf('%s | %s (N=%d)', ...
    OUT.area, name, size(preferred, 1)));
ylabel(top, 'Response / site peak');
ylabel(bottom, 'Preferred - other / site peak');
xlabel(bottom, 'Time from stimulus onset (ms)');
legend(top, topLines, topLabels, 'Position', [0.75 0.56 0.23 0.32], ...
    'FontName', 'Calibri', 'FontSize', 9, 'Box', 'off');
legend(bottom, bottomLines, bottomLabels, ...
    'Position', [0.75 0.21 0.23 0.18], ...
    'FontName', 'Calibri', 'FontSize', 9, 'Box', 'off');
annotation(fig, 'textbox', [0.75 0.15 0.23 0.04], ...
    'String', 'Bands: +/- 1 SEM across sites', ...
    'FontName', 'Calibri', 'FontSize', 9, 'EdgeColor', 'none');
end
