function OUT = Analyze_Capsule_Attended_Color_RF_Background_Transfer_NF(varargin)
% Test whether attended-color preferences transfer from capsule to background RFs.
% Preference is defined only with complete on-capsule quartets; background
% quartets are disjoint and never used for site selection or sign alignment.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('BackgroundMinDistanceDeg', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('OverlapMinDistanceDeg', 0, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('NPermutations', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
p.addParameter('UseAbsPeakCorrection', true, ...
    @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
cfg = config();
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
if opt.OverlapMinDistanceDeg > 0
    addpath(fullfile(cfg.repoRoot, 'core', 'render'));
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    if opt.UseAbsPeakCorrection
        folder = 'Capsule_attended_color_RF_background_transfer_IT_abspeak_NF';
    else
        folder = 'Capsule_attended_color_RF_background_transfer_legacy_NF';
    end
    outputDir = fullfile(cfg.resultsDir, folder);
end
source = fullfile(cfg.resultsDir, 'Capsule_RF_color_dprime_early', ...
    'Capsule_RF_color_dprime_early_sites_NF.csv');
assert(isfile(source), 'Missing established RF-defined inclusion table.');
eligible = readtable(source);
assert(all(ismember({'Monkey','Area','SiteGlobal'}, ...
    eligible.Properties.VariableNames)), 'Unexpected inclusion table.');

areas = {'V1','V4','IT'};
monkeys = {'Nilson','Figaro'};
siteTables = cell(2, 3);
overlapDistances = cell(2, 3);
for m = 1:2
    for a = 1:3
        [siteTables{m,a}, overlapDistances{m,a}] = ...
            analyzeGroup(cfg, eligible, ...
            monkeys{m}, areas{a}, opt.BackgroundMinDistanceDeg, ...
            opt.OverlapMinDistanceDeg, opt.UseAbsPeakCorrection);
    end
end
sites = vertcat(siteTables{:});
minimumQuartets = [1 3 5];
priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng));
rng(20261018, 'twister');
summary = table();
modulationSummary = table();
for a = 1:3
    for m = 1:3
        if m <= 2
            group = monkeys{m};
        else
            group = 'Pooled';
        end
        for minimum = minimumQuartets
            keep = sites.Area == areas{a} & ...
                sites.NOnQuartets >= minimum & ...
                sites.NBackgroundQuartets >= minimum & ...
                isfinite(sites.OnYellowMinusPurple) & ...
                isfinite(sites.BackgroundYellowMinusPurple) & ...
                sites.OnYellowMinusPurple ~= 0;
            if m <= 2
                keep = keep & sites.Monkey == group;
            end
            subset = sites(keep, :);
            [rho, permutationP] = pairedSitePermutation( ...
                subset.OnYellowMinusPurple, ...
                subset.BackgroundYellowMinusPurple, ...
                subset.Monkey, opt.NPermutations);
            signedBackground = sign(subset.OnYellowMinusPurple) .* ...
                subset.BackgroundYellowMinusPurple;
            if numel(signedBackground) >= 2
                signedRankP = signrank(signedBackground, 0);
                medianSigned = median(signedBackground);
                nAgree = nnz(signedBackground > 0);
            else
                signedRankP = NaN;
                medianSigned = NaN;
                nAgree = NaN;
            end
            row = table(string(group), string(areas{a}), minimum, ...
                height(subset), nAgree, medianSigned, signedRankP, ...
                rho, permutationP, 'VariableNames', ...
                {'Monkey','Area','MinQuartetsEach','NSites', ...
                'NMatchingSign','MedianSignedBackground', ...
                'SignedBackgroundSignedRankP','SiteSpearmanRho', ...
                'SitePermutationP'});
            summary = [summary; row]; %#ok<AGROW>

            selected = subset(isfinite(subset.OnPairedP) & ...
                subset.OnPairedP < 0.05, :);
            signedBackground = sign(selected.OnYellowMinusPurple) .* ...
                selected.BackgroundYellowMinusPurple;
            if numel(signedBackground) >= 2
                [~, meanP] = ttest(signedBackground, 0);
                medianP = signrank(signedBackground, 0);
                meanSigned = mean(signedBackground);
                medianSigned = median(signedBackground);
                semSigned = std(signedBackground) / ...
                    sqrt(numel(signedBackground));
            else
                meanP = NaN;
                medianP = NaN;
                meanSigned = NaN;
                medianSigned = NaN;
                semSigned = NaN;
            end
            modulationRow = table(string(group), string(areas{a}), ...
                minimum, height(selected), nnz(signedBackground > 0), ...
                nnz(selected.BackgroundPairedP < 0.05 & ...
                    signedBackground > 0), meanSigned, semSigned, ...
                medianSigned, meanP, medianP, 'VariableNames', ...
                {'Monkey','Area','MinQuartetsEach','NSelectedSites', ...
                'NPositiveBackground','NBackgroundSignificantSameSign', ...
                'MeanSignedBackground','SEMSignedBackground', ...
                'MedianSignedBackground','BackgroundMeanP', ...
                'BackgroundSignedRankP'});
            modulationSummary = [modulationSummary; modulationRow]; %#ok<AGROW>
        end
    end
end
OUT = struct('sites', sites, 'summary', summary, ...
    'modulationSummary', modulationSummary, ...
    'windowMs', [300 500], ...
    'backgroundMinDistanceDeg', opt.BackgroundMinDistanceDeg, ...
    'overlapMinDistanceDeg', opt.OverlapMinDistanceDeg, ...
    'useITAbsPeakCorrection', opt.UseAbsPeakCorrection, ...
    'nPermutations', opt.NPermutations, ...
    'selection', ['Established RF-defined color-dprime site table: ' ...
        'V1/V4 visual-SNR and IT functional inclusion; no color or ' ...
        'attended-color significance filter for the all-site summary. ' ...
        'The direct background-modulation summary selects sites with ' ...
        'an uncorrected on-capsule paired-quartet t-test p<0.05.'], ...
    'training', ['Within each complete RF-on-capsule quartet, mean ' ...
        'attend-yellow minus mean attend-purple in 300-500 ms, with ' ...
        'one target and one distractor RF condition per color.'], ...
    'test', ['The same quartet contrast in separate all-background ' ...
        'quartets with RF center in bounds and at least the stated ' ...
        'distance from either capsule in all four stimuli.'], ...
    'inference', ['Site preference is signed only by on-capsule data. ' ...
        'The direct background test uses a one-sample across-site ' ...
        'test of preferred-minus-other background modulation. ' ...
        'The Spearman site-pairing permutation shuffles background ' ...
        'contrasts within each monkey; pooled ranks are centered ' ...
        'within monkey. The signed-rank test does not remove a ' ...
        'population-wide color bias. Raw contrasts remain in the ' ...
        'site table for artifact auditing.']);
if opt.OverlapMinDistanceDeg > 0
    for m = 1:2
        for a = 1:3
            OUT.overlapDistance.(areas{a}).(monkeys{m}) = struct( ...
                'siteGlobal', siteTables{m,a}.SiteGlobal, ...
                'distanceDeg', overlapDistances{m,a});
        end
    end
end
if ~exist(outputDir, 'dir'); mkdir(outputDir); end
writetable(sites, fullfile(outputDir, 'attended_color_transfer_sites_NF.csv'));
writetable(summary, fullfile(outputDir, 'attended_color_transfer_summary_NF.csv'));
writetable(modulationSummary, fullfile(outputDir, ...
    'attended_color_background_modulation_summary_NF.csv'));
save(fullfile(outputDir, 'attended_color_transfer_NF.mat'), 'OUT');
fprintf('Saved attended-color transfer analysis to %s\n', outputDir);
disp(modulationSummary(modulationSummary.MinQuartetsEach == 3, :));
end

function [sites, overlapDistanceDeg] = analyzeGroup(cfg, eligible, ...
        monkey, area, minDistanceDeg, overlapMinDistanceDeg, ...
        useAbsPeakCorrection)
if strcmp(monkey, 'Nilson')
    suffix = 'N';
    geometryDir = cfg.matDir;
    responsePath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
    calibrationPath = fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
        'BarMap_Nilson.mat');
    responseArgs = {'cfg', cfg};
    expectedStim = 384;
else
    suffix = 'F';
    geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
    responsePath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
    calibrationPath = fullfile(cfg.dataRoot, 'Figaro', ...
        'metadata', 'RFs.mat');
    responseArgs = {'cfg', cfg, 'sessions', [1 2 3], ...
        'dayCol', 10, 'expectedMaxStim', 216};
    expectedStim = 216;
end
if strcmp(area, 'IT') && useAbsPeakCorrection
    correctionPath = fullfile(cfg.resultsDir, ...
        'Capsule_abspeak_normalization', ...
        ['ObjAtt_lines_abspeak_factors_' monkey '.mat']);
    assert(isfile(correctionPath), 'Missing IT normalization correction: %s', ...
        correctionPath);
    correction = load(correctionPath, 'C');
    responseArgs = [responseArgs {'AbsPeakCorrection', correction.C}];
end
geometry = load(fullfile(geometryDir, ...
    sprintf('Tall_%s_lines_%s.mat', area, suffix)));
tall = geometry.(sprintf('Tall_%s', area));
[stimulusNumbers, order] = sort([tall.stimNum]);
assert(isequal(stimulusNumbers(:), (1:expectedStim)'), ...
    '%s %s geometry differs from stimulus order.', monkey, area);
tall = tall(order);
if isfield(geometry, 'RFrange')
    globalSites = double(geometry.RFrange(:));
else
    assert(strcmp(area, 'V1'));
    globalSites = (1:height(tall(1).T))';
end
rows = eligible(string(eligible.Monkey) == monkey & ...
    string(eligible.Area) == area, :);
[found, localSites] = ismember(double(rows.SiteGlobal), globalSites);
assert(all(found) && numel(unique(localSites)) == height(rows), ...
    '%s %s inclusion sites differ from geometry.', monkey, area);
response = load_capsules_struct_exclusion_aware( ...
    responsePath, suffix, responseArgs{:});
assert(isequal(double(response.timeWindows(3, :)), [300 500]) && ...
    size(response.meanAct, 2) == expectedStim, ...
    '%s %s late response window or stimulus count changed.', monkey, area);
calibration = load(calibrationPath, 'pixperdeg');
pixelsPerDegree = double(calibration.pixperdeg);
assert(isscalar(pixelsPerDegree) && pixelsPerDegree > 0);
quartetMembers = zeros(expectedStim / 4, 4);
for q = 1:size(quartetMembers, 1)
    block = floor((q - 1) / 2);
    if mod(q, 2) == 1
        quartetMembers(q, :) = block * 8 + [1 2 5 6];
    else
        quartetMembers(q, :) = block * 8 + [3 4 7 8];
    end
end
overlapDistanceDeg = [];
if overlapMinDistanceDeg > 0
    if strcmp(monkey, 'Nilson')
        maskGeometry = load(fullfile(cfg.matDir, ...
            'Tall_IT_lines_N.mat'), 'ALLCOORDS', 'RTAB384');
        stimulusTable = maskGeometry.RTAB384;
    else
        maskGeometry = load(fullfile(geometryDir, ...
            'Tall_IT_lines_F.mat'), 'ALLCOORDS', 'ALLTAB');
        stimulusTable = maskGeometry.ALLTAB;
    end
    overlapDistanceDeg = nan(height(rows), size(quartetMembers, 1));
    for q = 1:size(quartetMembers, 1)
        [~, masks] = render_stim_with_masks2( ...
            maskGeometry.ALLCOORDS, stimulusTable, ...
            quartetMembers(q, 1), 'DrawDots', false);
        overlapMask = masks.figArm & masks.backArm;
        assert(any(overlapMask(:)));
        distanceMap = bwdist(overlapMask);
        T = tall(quartetMembers(q, 1)).T;
        x = round(double(T.x_px(localSites)));
        y = round(double(T.y_px(localSites)));
        inBounds = x >= 1 & x <= size(distanceMap, 2) & ...
            y >= 1 & y <= size(distanceMap, 1);
        if any(inBounds)
            pixels = sub2ind(size(distanceMap), ...
                y(inBounds), x(inBounds));
            overlapDistanceDeg(inBounds, q) = ...
                distanceMap(pixels) / pixelsPerDegree;
        end
    end
end
onMean = nan(height(rows), 1);
backgroundMean = onMean;
onP = onMean;
backgroundP = onMean;
onCount = zeros(height(rows), 1);
backgroundCount = onCount;
for k = 1:height(rows)
    local = localSites(k);
    globalSite = globalSites(local);
    activity = double(response.meanAct(globalSite, :, 3));
    if isvector(response.nTrials)
        trials = double(response.nTrials(:));
    else
        trials = double(response.nTrials(globalSite, :))';
    end
    onDelta = nan(size(quartetMembers, 1), 1);
    backgroundDelta = onDelta;
    for q = 1:size(quartetMembers, 1)
        members = quartetMembers(q, :);
        if overlapMinDistanceDeg > 0 && ...
                (~isfinite(overlapDistanceDeg(k, q)) || ...
                overlapDistanceDeg(k, q) < overlapMinDistanceDeg)
            continue;
        end
        if any(~isfinite(activity(members))) || ...
                any(~isfinite(trials(members)) | trials(members) < 1)
            continue;
        end
        assignment = strings(4, 1);
        rfYellow = false(4, 1);
        inBounds = false(4, 1);
        distancePx = nan(4, 1);
        overlap = false(4, 1);
        for j = 1:4
            T = tall(members(j)).T;
            assignment(j) = string(T.assignment(local));
            rfYellow(j) = contains(lower(string(T.center_color(local))), ...
                'yellow');
            inBounds(j) = logical(T.inBounds(local));
            distancePx(j) = double(T.dist_to_nearest_color_px(local));
            overlap(j) = logical(T.overlap(local));
        end
        if any(overlap) || ~all(inBounds)
            continue;
        end
        targetYellow = mod(members(:) - 1, 8) >= 4;
        assert(nnz(targetYellow) == 2, 'Quartet has unequal target colors.');
        contrast = mean(activity(members(targetYellow))) - ...
            mean(activity(members(~targetYellow)));
        if all(assignment == "target" | assignment == "distractor")
            assert(nnz(rfYellow) == 2 && ...
                nnz(rfYellow & targetYellow) == 1 && ...
                all((assignment == "target") == ...
                    (rfYellow == targetYellow)), ...
                'RF color, target status, and attended color are not balanced.');
            onDelta(q) = contrast;
        elseif all(assignment == "background") && ...
                all(isfinite(distancePx)) && ...
                min(distancePx) / pixelsPerDegree >= minDistanceDeg
            backgroundDelta(q) = contrast;
        end
    end
    onCount(k) = nnz(isfinite(onDelta));
    backgroundCount(k) = nnz(isfinite(backgroundDelta));
    onMean(k) = mean(onDelta, 'omitnan');
    backgroundMean(k) = mean(backgroundDelta, 'omitnan');
    if onCount(k) >= 3
        [~, onP(k)] = ttest(onDelta(isfinite(onDelta)), 0);
    end
    if backgroundCount(k) >= 3
        [~, backgroundP(k)] = ttest( ...
            backgroundDelta(isfinite(backgroundDelta)), 0);
    end
end
sites = table(repmat(string(monkey), height(rows), 1), ...
    repmat(string(area), height(rows), 1), double(rows.SiteGlobal), ...
    onCount, backgroundCount, onMean, backgroundMean, onP, backgroundP, ...
    'VariableNames', {'Monkey','Area','SiteGlobal','NOnQuartets', ...
    'NBackgroundQuartets','OnYellowMinusPurple', ...
    'BackgroundYellowMinusPurple','OnPairedP','BackgroundPairedP'});
fprintf('%s %s: %d included RF sites; %d with on-capsule and %d with background quartets.\n', ...
    monkey, area, height(sites), nnz(onCount > 0), ...
    nnz(backgroundCount > 0));
end

function [r, p] = pairedSitePermutation(x, y, monkey, nPermutations)
x = double(x(:));
y = double(y(:));
monkey = string(monkey(:));
if numel(x) < 3 || numel(unique(x)) < 2 || ...
        numel(unique(y)) < 2
    r = NaN;
    p = NaN;
    return;
end
groups = unique(monkey);
for g = 1:numel(groups)
    use = monkey == groups(g);
    x(use) = (tiedrank(x(use)) - 0.5) / nnz(use);
    y(use) = (tiedrank(y(use)) - 0.5) / nnz(use);
    x(use) = x(use) - mean(x(use));
    y(use) = y(use) - mean(y(use));
end
r = pearsonR(x, y);
if nPermutations == 0
    p = NaN;
    return;
end
extreme = 0;
for iteration = 1:nPermutations
    permuted = y;
    for g = 1:numel(groups)
        use = find(monkey == groups(g));
        permuted(use) = y(use(randperm(numel(use))));
    end
    extreme = extreme + (abs(pearsonR(x, permuted)) >= abs(r));
end
p = (extreme + 1) / (nPermutations + 1);
end

function r = pearsonR(x, y)
denominator = sqrt(sum(x.^2) * sum(y.^2));
if denominator == 0
    r = NaN;
else
    r = sum(x .* y) / denominator;
end
end
