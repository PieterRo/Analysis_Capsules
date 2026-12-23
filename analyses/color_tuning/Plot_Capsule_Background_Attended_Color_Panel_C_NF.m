function OUT = Plot_Capsule_Background_Attended_Color_Panel_C_NF(varargin)
% Background-only attended-color contrast for Supp Fig 3a, panel c.
% Site preference and inclusion come from disjoint on-capsule quartets.

p = inputParser;
p.addParameter('SourceDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
opt = p.Results;
cfg = config();
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
addpath(fullfile(cfg.repoRoot, 'core', 'snr'));
sourceDir = char(opt.SourceDir);
if isempty(sourceDir)
    sourceDir = fullfile(cfg.resultsDir, ...
        'Capsule_attended_color_background_modulation_IT_abspeak_NF', ...
        'buffer_1deg');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, ...
        'Capsule_attended_color_background_modulation_IT_abspeak_NF', ...
        'suppfig3a_panel_c');
end
sites = readtable(fullfile(sourceDir, ...
    'attended_color_transfer_sites_NF.csv'));
sourceAnalysis = load(fullfile(sourceDir, ...
    'attended_color_transfer_NF.mat'), 'OUT');
overlapMinDistanceDeg = 0;
if isfield(sourceAnalysis.OUT, 'overlapMinDistanceDeg')
    overlapMinDistanceDeg = sourceAnalysis.OUT.overlapMinDistanceDeg;
end
summary = readtable(fullfile(sourceDir, ...
    'attended_color_background_modulation_summary_NF.csv'));
earlyColor = readtable(fullfile(cfg.resultsDir, ...
    'Capsule_RF_color_dprime_early', ...
    'Capsule_RF_color_dprime_early_sites_NF.csv'));
areas = {'V1','V4','IT'};
monkeys = {'Nilson','Figaro'};
commonTimeMs = (-185:10:485)';
OUT = struct('timeMs', commonTimeMs, 'areas', {areas}, ...
    'backgroundMinDistanceDeg', 1, ...
    'overlapMinDistanceDeg', overlapMinDistanceDeg, ...
    'selection', ['At least three complete on-capsule and three ' ...
    'all-background quartets, on-capsule attended-color paired ' ...
    't-test p<0.05, and a defined RF. Preference sign is fixed ' ...
    'only by on-capsule quartets.']);
tableOut = table();
topTable = table();
for a = 1:numel(areas)
    area = areas{a};
    pooled = [];
    pooledTopPreferred = [];
    pooledTopOther = [];
    pooledSites = table();
    for m = 1:numel(monkeys)
        monkey = monkeys{m};
        use = string(sites.Area) == area & ...
            string(sites.Monkey) == monkey & ...
            sites.NOnQuartets >= 3 & sites.NBackgroundQuartets >= 3 & ...
            isfinite(sites.OnPairedP) & sites.OnPairedP < 0.05 & ...
            isfinite(sites.OnYellowMinusPurple) & ...
            sites.OnYellowMinusPurple ~= 0 & ...
            isfinite(sites.BackgroundYellowMinusPurple);
        selected = sites(use, :);
        earlyRows = earlyColor(string(earlyColor.Area) == area & ...
            string(earlyColor.Monkey) == monkey, :);
        [foundEarly, earlyIndex] = ismember(selected.SiteGlobal, ...
            earlyRows.SiteGlobal);
        assert(all(foundEarly), '%s %s early color ordering is missing.', ...
            monkey, area);
        earlyDprime = earlyRows.YellowMinusPurpleDprime(earlyIndex);
        selectedOverlapDistance = [];
        if overlapMinDistanceDeg > 0
            geometry = sourceAnalysis.OUT.overlapDistance.(area).(monkey);
            [foundOverlap, overlapIndex] = ismember( ...
                selected.SiteGlobal, geometry.siteGlobal);
            assert(all(foundOverlap));
            selectedOverlapDistance = ...
                geometry.distanceDeg(overlapIndex, :);
        end
        [nativeTimeMs, nativeCurves, lateContrast, ...
            nativeTopPreferred, nativeTopOther] = ...
            backgroundCurves(cfg, monkey, area, selected, ...
            earlyDprime, selectedOverlapDistance, overlapMinDistanceDeg);
        curves = interp1(nativeTimeMs, nativeCurves', ...
            commonTimeMs, 'linear')';
        curves = movmean(curves, 3, 2, 'omitnan');
        topPreferred = nan(height(selected), numel(commonTimeMs), 3);
        topOther = topPreferred;
        for c = 1:3
            topPreferred(:, :, c) = movmean(interp1(nativeTimeMs, ...
                nativeTopPreferred(:, :, c)', commonTimeMs, 'linear')', ...
                3, 2, 'omitnan');
            topOther(:, :, c) = movmean(interp1(nativeTimeMs, ...
                nativeTopOther(:, :, c)', commonTimeMs, 'linear')', ...
                3, 2, 'omitnan');
        end
        assert(size(curves, 1) == height(selected));
        assert(max(abs(curves - ...
            (topPreferred(:, :, 3) - topOther(:, :, 3))), ...
            [], 'all') < 1e-9, ...
            '%s %s upper and lower background curves differ.', ...
            monkey, area);
        assert(max(abs(lateContrast - ...
            sign(selected.OnYellowMinusPurple) .* ...
            selected.BackgroundYellowMinusPurple)) < 0.02, ...
            '%s %s time course differs from late-window site table.', ...
            monkey, area);
        pooled = [pooled; curves]; %#ok<AGROW>
        pooledTopPreferred = cat(1, pooledTopPreferred, topPreferred);
        pooledTopOther = cat(1, pooledTopOther, topOther);
        pooledSites = [pooledSites; selected]; %#ok<AGROW>
        OUT.(area).(monkey).siteGlobal = selected.SiteGlobal;
        OUT.(area).(monkey).curves = curves;
        OUT.(area).(monkey).topPreferred = topPreferred;
        OUT.(area).(monkey).topOther = topOther;
        fprintf('%s %s: %d background-tested sites.\n', ...
            monkey, area, height(selected));
    end
    signedLate = sign(pooledSites.OnYellowMinusPurple) .* ...
        pooledSites.BackgroundYellowMinusPurple;
    pValue = signrank(signedLate, 0);
    expected = summary(string(summary.Monkey) == 'Pooled' & ...
        string(summary.Area) == area & ...
        summary.MinQuartetsEach == 3, :);
    assert(height(expected) == 1 && ...
        expected.NSelectedSites == size(pooled, 1) && ...
        abs(expected.BackgroundSignedRankP - pValue) < 1e-12, ...
        '%s pooled test does not match the source analysis.', area);
    OUT.(area).pooled.curves = pooled;
    OUT.(area).pooled.mean = mean(pooled, 1, 'omitnan')';
    OUT.(area).pooled.sem = ...
        (std(pooled, 0, 1, 'omitnan') ./ sqrt(size(pooled, 1)))';
    OUT.(area).pooled.siteGlobal = pooledSites.SiteGlobal;
    OUT.(area).pooled.monkey = pooledSites.Monkey;
    OUT.(area).pooled.n = size(pooled, 1);
    OUT.(area).pooled.p = pValue;
    OUT.(area).pooled.topPreferred = pooledTopPreferred;
    OUT.(area).pooled.topOther = pooledTopOther;
    OUT.(area).pooled.topPreferredMean = ...
        squeeze(mean(pooledTopPreferred, 1, 'omitnan'));
    OUT.(area).pooled.topOtherMean = ...
        squeeze(mean(pooledTopOther, 1, 'omitnan'));
    assert(all(isfinite(OUT.(area).pooled.topPreferredMean), 'all') && ...
        all(isfinite(OUT.(area).pooled.topOtherMean), 'all'));
    for c = 1:3
        topRows = table(repmat(string(area), numel(commonTimeMs), 1), ...
            repmat(c, numel(commonTimeMs), 1), commonTimeMs, ...
            OUT.(area).pooled.topPreferredMean(:, c), ...
            OUT.(area).pooled.topOtherMean(:, c), ...
            repmat(size(pooled, 1), numel(commonTimeMs), 1), ...
            'VariableNames', {'Area','RFStratum','TimeMs', ...
            'PreferredAttended','OtherAttended','NSites'});
        topTable = [topTable; topRows]; %#ok<AGROW>
    end
    rows = table(repmat(string(area), numel(commonTimeMs), 1), ...
        commonTimeMs, OUT.(area).pooled.mean, ...
        OUT.(area).pooled.sem, ...
        repmat(size(pooled, 1), numel(commonTimeMs), 1), ...
        repmat(pValue, numel(commonTimeMs), 1), ...
        'VariableNames', {'Area','TimeMs','Mean','SEM','NSites','PValue'});
    tableOut = [tableOut; rows]; %#ok<AGROW>
    fprintf('%s pooled: N=%d, signed-rank p=%.9g.\n', ...
        area, size(pooled, 1), pValue);
end
if ~exist(outputDir, 'dir'); mkdir(outputDir); end
writetable(tableOut, fullfile(outputDir, 'panel_c_background_curves.csv'));
writetable(topTable, fullfile(outputDir, 'panel_c_top_curves.csv'));
save(fullfile(outputDir, 'panel_c_background_curves.mat'), 'OUT');
end

function [timeMs, curves, lateContrast, topPreferred, topOther] = ...
        backgroundCurves(cfg, monkey, area, selected, earlyDprime, ...
        overlapDistanceDeg, overlapMinDistanceDeg)
if strcmp(monkey, 'Nilson')
    suffix = 'N';
    geometryDir = cfg.matDir;
    responsePath = fullfile(cfg.matDir, 'Resp_capsules_N_d20.mat');
    snrPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
    calibrationPath = fullfile(cfg.extrasRoot, 'monkeyN', ...
        'RFs', 'BarMap_Nilson.mat');
    loadArgs = {'cfg', cfg};
    expectedStim = 384;
else
    suffix = 'F';
    geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
    responsePath = fullfile(cfg.resultsDir, 'Resp_capsules_F_d12.mat');
    snrPath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
    calibrationPath = fullfile(cfg.dataRoot, 'Figaro', ...
        'metadata', 'RFs.mat');
    loadArgs = {'cfg', cfg, 'sessions', [1 2 3], ...
        'dayCol', 10, 'expectedMaxStim', 216};
    expectedStim = 216;
end
if strcmp(area, 'IT')
    correction = load(fullfile(cfg.resultsDir, ...
        'Capsule_abspeak_normalization', ...
        ['ObjAtt_lines_abspeak_factors_' monkey '.mat']), 'C');
    loadArgs = [loadArgs {'AbsPeakCorrection', correction.C}];
end
geometry = load(fullfile(geometryDir, ...
    sprintf('Tall_%s_lines_%s.mat', area, suffix)));
tall = geometry.(sprintf('Tall_%s', area));
[numbers, order] = sort([tall.stimNum]);
assert(isequal(numbers(:), (1:expectedStim)'));
tall = tall(order);
if isfield(geometry, 'RFrange')
    globalSites = double(geometry.RFrange(:));
else
    assert(strcmp(area, 'V1'));
    globalSites = (1:height(tall(1).T))';
end
[found, localSites] = ismember(double(selected.SiteGlobal), globalSites);
assert(all(found));
response = load_capsules_struct_exclusion_aware( ...
    responsePath, suffix, loadArgs{:});
snrResponse = load_capsules_struct_exclusion_aware( ...
    snrPath, suffix, loadArgs{:});
localSNR = snrResponse;
localSNR.meanAct = snrResponse.meanAct(globalSites, :, :);
localSNR.meanSqAct = snrResponse.meanSqAct(globalSites, :, :);
if ~isvector(snrResponse.nTrials)
    localSNR.nTrials = snrResponse.nTrials(globalSites, :);
end
snr = compute_snr_per_color_sites(localSNR, tall, ...
    (1:numel(globalSites))', 'Verbose', false);
timeMs = mean(double(response.timeWindows), 2);
late = timeMs >= 300 & timeMs < 500;
assert(any(late));
nTime = numel(timeMs);
curves = nan(height(selected), nTime);
lateContrast = nan(height(selected), 1);
topPreferred = nan(height(selected), nTime, 3);
topOther = topPreferred;
calibration = load(calibrationPath, 'pixperdeg');
pixelsPerDegree = double(calibration.pixperdeg);
assert(isscalar(pixelsPerDegree) && pixelsPerDegree > 0);
for k = 1:height(selected)
    local = localSites(k);
    site = double(selected.SiteGlobal(k));
    activity = squeeze(double(response.meanAct(site, :, :)));
    assert(isequal(size(activity), [expectedStim nTime]));
    if isvector(response.nTrials)
        trials = double(response.nTrials(:));
    else
        trials = double(response.nTrials(site, :))';
    end
    quartetCurves = nan(expectedStim / 4, nTime);
    quartetPreferred = nan(expectedStim / 4, nTime, 3);
    quartetOther = quartetPreferred;
    baseline = double(snr.muSpont(local));
    assert(isfinite(baseline));
    for q = 1:expectedStim / 4
        if overlapMinDistanceDeg > 0 && ...
                (~isfinite(overlapDistanceDeg(k, q)) || ...
                overlapDistanceDeg(k, q) < overlapMinDistanceDeg)
            continue;
        end
        block = floor((q - 1) / 2);
        if mod(q, 2) == 1
            members = block * 8 + [1 2 5 6];
        else
            members = block * 8 + [3 4 7 8];
        end
        if any(~isfinite(trials(members)) | trials(members) < 1) || ...
                any(any(~isfinite(activity(members, :))))
            continue;
        end
        inBounds = false(4, 1);
        overlap = false(4, 1);
        assignment = strings(4, 1);
        rfYellow = false(4, 1);
        distance = nan(4, 1);
        for j = 1:4
            T = tall(members(j)).T;
            inBounds(j) = logical(T.inBounds(local));
            overlap(j) = logical(T.overlap(local));
            assignment(j) = string(T.assignment(local));
            rfYellow(j) = contains(lower(string(T.center_color(local))), ...
                'yellow');
            distance(j) = double(T.dist_to_nearest_color_px(local)) / ...
                pixelsPerDegree;
        end
        if ~all(inBounds) || any(overlap); continue; end
        yellow = mod(members(:) - 1, 8) >= 4;
        if all(assignment == "background") && ...
                all(isfinite(distance)) && min(distance) >= 1
            yellowResponse = mean(activity(members(yellow), :), 1);
            purpleResponse = mean(activity(members(~yellow), :), 1);
            quartetCurves(q, :) = yellowResponse - purpleResponse;
            if selected.OnYellowMinusPurple(k) > 0
                quartetPreferred(q, :, 3) = yellowResponse - baseline;
                quartetOther(q, :, 3) = purpleResponse - baseline;
            else
                quartetPreferred(q, :, 3) = purpleResponse - baseline;
                quartetOther(q, :, 3) = yellowResponse - baseline;
            end
        elseif all(assignment == "target" | assignment == "distractor")
            assert(nnz(rfYellow) == 2 && ...
                nnz(rfYellow & yellow) == 1 && ...
                nnz(rfYellow & ~yellow) == 1);
            if earlyDprime(k) > 0
                preferredRF = rfYellow;
            else
                preferredRF = ~rfYellow;
            end
            for c = 1:2
                if c == 1
                    rfColor = preferredRF;
                else
                    rfColor = ~preferredRF;
                end
                yellowResponse = activity(members(rfColor & yellow), :);
                purpleResponse = activity(members(rfColor & ~yellow), :);
                if selected.OnYellowMinusPurple(k) > 0
                    quartetPreferred(q, :, c) = yellowResponse - baseline;
                    quartetOther(q, :, c) = purpleResponse - baseline;
                else
                    quartetPreferred(q, :, c) = purpleResponse - baseline;
                    quartetOther(q, :, c) = yellowResponse - baseline;
                end
            end
        end
    end
    valid = all(isfinite(quartetCurves), 2);
    assert(nnz(valid) == selected.NBackgroundQuartets(k), ...
        '%s %s site %d background-quartet count changed.', ...
        monkey, area, site);
    curves(k, :) = sign(selected.OnYellowMinusPurple(k)) .* ...
        mean(quartetCurves(valid, :), 1);
    lateContrast(k) = mean(curves(k, late));
    for c = 1:3
        validTop = all(isfinite(quartetPreferred(:, :, c)), 2) & ...
            all(isfinite(quartetOther(:, :, c)), 2);
        if c == 3
            assert(nnz(validTop) == selected.NBackgroundQuartets(k));
        else
            assert(nnz(validTop) >= selected.NOnQuartets(k));
        end
        topPreferred(k, :, c) = ...
            mean(quartetPreferred(validTop, :, c), 1);
        topOther(k, :, c) = ...
            mean(quartetOther(validTop, :, c), 1);
    end
end
end
