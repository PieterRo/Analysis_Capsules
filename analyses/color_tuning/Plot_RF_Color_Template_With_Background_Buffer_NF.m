function OUT = Plot_RF_Color_Template_With_Background_Buffer_NF(varargin)
% Replace only background curves in the pooled attended-color template analysis.

p = inputParser;
p.addParameter('Area', 'V1', ...
    @(x) any(strcmpi(string(x), ["V1", "V4", "IT"])));
p.addParameter('BackgroundMinDistanceDeg', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.parse(varargin{:});
area = upper(char(p.Results.Area));
minDistanceDeg = p.Results.BackgroundMinDistanceDeg;
cfg = config();
repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
sourcePath = fullfile(repoRoot, 'results', ...
    [area '_template_by_RF_color_quartets_condition_norm_NF'], ...
    [area '_template_by_RF_color_quartets_NF.mat']);
loaded = load(sourcePath, 'OUT');
OUT = loaded.OUT;
monkeys = {'Nilson', 'Figaro'};
for m = 1:2
    monkey = monkeys{m};
    saved = OUT.(monkey);
    if m == 1
        suffix = 'N';
        geometryDir = cfg.matDir;
        responsePath = fullfile(cfg.matDir, 'Resp_capsules_N_d20.mat');
        snrPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
        calibrationPath = fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
            'BarMap_Nilson.mat');
        loadArgs = {'cfg', cfg};
    else
        suffix = 'F';
        geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
        responsePath = fullfile(cfg.resultsDir, 'Resp_capsules_F_d12.mat');
        snrPath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
        calibrationPath = fullfile(cfg.dataRoot, 'Figaro', ...
            'metadata', 'RFs.mat');
        loadArgs = {'cfg', cfg, 'sessions', [1 2 3], ...
            'dayCol', 10, 'expectedMaxStim', 216};
    end
    geometry = load(fullfile(geometryDir, ...
        sprintf('Tall_%s_lines_%s.mat', area, suffix)));
    tall = geometry.(sprintf('Tall_%s', area));
    [~, order] = sort([tall.stimNum]);
    tall = tall(order);
    if isfield(geometry, 'RFrange')
        globalSites = double(geometry.RFrange(:));
    else
        assert(strcmp(area, 'V1'));
        globalSites = (1:height(tall(1).T))';
    end
    [found, localSites] = ismember(saved.siteGlobal(:), globalSites);
    assert(all(found), 'Selected %s sites differ from geometry.', area);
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
    calibration = load(calibrationPath, 'pixperdeg');
    pixelsPerDegree = double(calibration.pixperdeg);
    nativeTime = mean(double(response.timeWindows), 2);
    nTime = numel(nativeTime);
    nQuartets = numel(tall) / 4;
    backgroundPreferred = nan(numel(localSites), numel(OUT.timeMs));
    backgroundOther = backgroundPreferred;
    counts = zeros(numel(localSites), 1);
    for k = 1:numel(localSites)
        local = localSites(k);
        site = saved.siteGlobal(k);
        activity = squeeze(double(response.meanAct(site, :, :)));
        baseline = double(snr.muSpont(local));
        if isvector(response.nTrials)
            trials = double(response.nTrials(:));
        else
            trials = double(response.nTrials(site, :))';
        end
        yellow = nan(nQuartets, nTime);
        purple = yellow;
        for q = 1:nQuartets
            block = floor((q - 1) / 2);
            if mod(q, 2) == 1
                members = block * 8 + [1 2 5 6];
            else
                members = block * 8 + [3 4 7 8];
            end
            assignment = strings(4, 1);
            overlap = false(4, 1);
            inBounds = false(4, 1);
            distancePx = nan(4, 1);
            for j = 1:4
                T = tall(members(j)).T;
                assignment(j) = string(T.assignment(local));
                overlap(j) = logical(T.overlap(local));
                inBounds(j) = logical(T.inBounds(local));
                distancePx(j) = double(T.dist_to_nearest_color_px(local));
            end
            if ~all(assignment == "background") || any(overlap) || ...
                    ~all(inBounds) || ~all(isfinite(distancePx)) || ...
                    min(distancePx) / pixelsPerDegree < minDistanceDeg || ...
                    any(~isfinite(trials(members)) | trials(members) < 1) || ...
                    any(~isfinite(activity(members, :)), 'all')
                continue;
            end
            targetYellow = mod(members(:) - 1, 8) >= 4;
            yellow(q, :) = mean(activity(members(targetYellow), :), 1) ...
                - baseline;
            purple(q, :) = mean(activity(members(~targetYellow), :), 1) ...
                - baseline;
        end
        usable = all(isfinite(yellow), 2) & ...
            all(isfinite(purple), 2);
        counts(k) = nnz(usable);
        if counts(k) == 0
            continue;
        end
        if saved.attendYellowPreferred(k)
            preferred = mean(yellow(usable, :), 1);
            other = mean(purple(usable, :), 1);
        else
            preferred = mean(purple(usable, :), 1);
            other = mean(yellow(usable, :), 1);
        end
        backgroundPreferred(k, :) = interp1(nativeTime, preferred, ...
            OUT.timeMs(:)', 'linear') / saved.scale(k);
        backgroundOther(k, :) = interp1(nativeTime, other, ...
            OUT.timeMs(:)', 'linear') / saved.scale(k);
    end
    assert(all(counts <= saved.nQuartets(:, 3)), ...
        'Buffered background has more quartets than the original.');
    OUT.(monkey).preferred(:, :, 3) = backgroundPreferred;
    OUT.(monkey).other(:, :, 3) = backgroundOther;
    OUT.(monkey).curves(:, :, 3) = ...
        backgroundPreferred - backgroundOther;
    OUT.(monkey).nQuartets(:, 3) = counts;
    OUT.(monkey).nBackgroundBufferedSites = nnz(counts > 0);
    fprintf('%s %s: background >=%.2f deg, %d/%d sites, %d site-quartets.\n', ...
        monkey, area, minDistanceDeg, nnz(counts > 0), ...
        numel(counts), sum(counts));
end
OUT.backgroundMinDistanceDeg = minDistanceDeg;
OUT.backgroundDistanceDefinition = ['RF center to nearest colored ' ...
    'capsule pixel, requiring all four quartet stimuli to pass.'];
OUT.backgroundCaveat = ['Only background curves were refiltered. ' ...
    'Colored curves and per-site scales are unchanged; each background ' ...
    'curve averages only sites with at least one eligible quartet.'];
outputDir = fullfile(repoRoot, 'results', ...
    sprintf('%s_template_by_RF_color_background_buffer%gdeg_NF', ...
    area, minDistanceDeg));
if ~exist(outputDir, 'dir'); mkdir(outputDir); end
save(fullfile(outputDir, sprintf('%s_template_background_buffer.mat', ...
    area)), 'OUT', '-v7.3');
end
