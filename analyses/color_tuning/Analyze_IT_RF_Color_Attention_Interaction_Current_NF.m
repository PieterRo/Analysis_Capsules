function OUT = Analyze_IT_RF_Color_Attention_Interaction_Current_NF(varargin)
%ANALYZE_IT_RF_COLOR_ATTENTION_INTERACTION_CURRENT_NF Revisit four RF conditions.
% Uses the selected RF-color d-prime to orient each site's
% preferred color. The response contrast matches the earlier RF.m analysis:
% (preferred attended - preferred unattended) minus
% (nonpreferred attended - nonpreferred unattended).

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('ColorWindow', 'early', @(x) any(strcmpi(string(x), ["early", "late"])));
p.addParameter('ColorSiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('Normalization', 'signed-window-max', ...
    @(x) any(strcmpi(string(x), ["signed-window-max", "smoothed-abs-peak"])));
p.addParameter('SmoothMs', 50, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.parse(varargin{:});
opt = p.Results;
colorWindow = lower(char(opt.ColorWindow));
normalization = lower(char(opt.Normalization));
colorWindowName = [upper(colorWindow(1)) colorWindow(2:end)];
colorDprimeColumn = [colorWindowName 'ColorDprime'];
colorPColumn = [colorWindowName 'ColorP'];
colorSignificantColumn = [colorWindowName 'ColorSignificantOnly'];

cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    if strcmp(normalization, 'smoothed-abs-peak')
        outputDir = fullfile(cfg.resultsDir, sprintf( ...
            'IT_RF_color_attention_interaction_%s_abs_peak_NF', colorWindow));
    elseif strcmp(colorWindow, 'early')
        outputDir = fullfile(cfg.resultsDir, ...
            'IT_RF_color_attention_interaction_current_NF');
    else
        outputDir = fullfile(cfg.resultsDir, ...
            'IT_RF_color_attention_interaction_late_RF_color_NF');
    end
end
colorPath = char(opt.ColorSiteTable);
if isempty(colorPath)
    stem = sprintf('Capsule_RF_color_dprime_%s', colorWindow);
    colorPath = fullfile(cfg.resultsDir, stem, [stem '_sites_NF.csv']);
end
assert(isfile(colorPath), 'Missing selected RF-color site table.');
colorSites = readtable(colorPath);
assert(all(ismember({'Monkey','Area','SiteGlobal', ...
    'YellowMinusPurpleDprime','PairedP'}, colorSites.Properties.VariableNames)), ...
    'Unexpected RF-color site table.');

names = {'Nilson', 'Figaro'};
suffixes = {'N', 'F'};
results = cell(2, 1);
siteTables = cell(2, 1);
for iMonkey = 1:2
    name = names{iMonkey};
    suffix = suffixes{iMonkey};
    if iMonkey == 1
        geomDir = cfg.matDir;
        respPath = fullfile(cfg.matDir, 'Resp_capsules_N_d20.mat');
        snrPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
        threshold = 0.7;
        loadArgs = {'cfg', cfg};
        expectedStim = 384;
    else
        geomDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
        respPath = fullfile(cfg.resultsDir, 'Resp_capsules_F_d12.mat');
        snrPath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
        threshold = 0.5;
        loadArgs = {'cfg', cfg, 'sessions', [1 2 3], ...
            'dayCol', 10, 'expectedMaxStim', 216};
        expectedStim = 216;
    end
    geom = load(fullfile(geomDir, ['Tall_IT_lines_' suffix '.mat']), ...
        'Tall_IT', 'RFrange');
    [stimNums, order] = sort([geom.Tall_IT.stimNum]);
    assert(isequal(stimNums(:), (1:expectedStim)'), ...
        '%s stimulus geometry is incomplete.', name);
    tall = geom.Tall_IT(order);
    globalSites = double(geom.RFrange(:));
    selection = IT_functional_inclusion_N( ...
        'Monkey', suffix, 'VisualSNRThreshold', threshold);
    assert(isequal(double(selection.siteIndexGlobal(:)), globalSites), ...
        '%s functional inclusion and geometry site order differ.', name);
    selected = colorSites(strcmp(string(colorSites.Monkey), name) & ...
        strcmp(string(colorSites.Area), 'IT'), :);
    [found, localSites] = ismember(double(selected.SiteGlobal), globalSites);
    assert(all(found) && all(selection.included(localSites)) && ...
        numel(unique(localSites)) == height(selected), ...
        '%s RF-color table differs from current IT inclusion.', name);

    response = load_capsules_struct_exclusion_aware( ...
        respPath, suffix, loadArgs{:});
    snrResponse = load_capsules_struct_exclusion_aware( ...
        snrPath, suffix, loadArgs{:});
    assert(size(response.meanAct, 2) == expectedStim && ...
        size(response.meanAct, 1) >= max(globalSites), ...
        '%s response dimensions do not match geometry.', name);
    localSNR = snrResponse;
    localSNR.meanAct = snrResponse.meanAct(globalSites, :, :);
    localSNR.meanSqAct = snrResponse.meanSqAct(globalSites, :, :);
    if ~isvector(snrResponse.nTrials)
        localSNR.nTrials = snrResponse.nTrials(globalSites, :);
    end
    snr = compute_snr_per_color_sites(localSNR, tall, ...
        (1:numel(globalSites))', 'Verbose', false);
    attentionOpts = struct('v1Sites', (1:numel(globalSites))', ...
        'timeIdx', 3, 'excludeOverlap', true, 'verbose', false, ...
        'epsDen', 1e-6);
    attention = attention_modulation_V1_3bin( ...
        localSNR, tall, snr, attentionOpts);
    assert(isequal(double(localSNR.timeWindows(3, :)), [300 500]), ...
        '%s RF-attention selection window changed.', name);
    attentionP = double(attention.pValueTD(localSites));
    baseline = double(snr.muSpont(:));
    scale = max([double(snr.muYellowEarly(:)), ...
        double(snr.muYellowLate(:)), double(snr.muPurpleEarly(:)), ...
        double(snr.muPurpleLate(:))], [], 2) - baseline;

    nBins = size(response.meanAct, 3);
    timeMs = mean(double(response.timeWindows), 2);
    stepMs = median(diff(timeMs));
    smoothBins = max(1, round(opt.SmoothMs / stepMs));
    postBins = timeMs >= 0 & timeMs < 500;
    lateBins = timeMs >= 300 & timeMs < 500;
    assert(any(lateBins), '%s has no late response bins.', name);
    nSites = height(selected);
    curves = nan(nSites, nBins, 4);
    nStim = zeros(nSites, 4);
    nTrials = zeros(nSites, 4);
    normalizationScales = nan(nSites, 1);
    for k = 1:nSites
        local = localSites(k);
        globalSite = globalSites(local);
        prefYellow = selected.YellowMinusPurpleDprime(k) > 0;
        assignment = strings(expectedStim, 1);
        color = strings(expectedStim, 1);
        overlap = false(expectedStim, 1);
        for s = 1:expectedStim
            T = tall(s).T;
            assignment(s) = string(T.assignment(local));
            color(s) = string(T.center_color(local));
            overlap(s) = logical(T.overlap(local));
        end
        onCapsule = ~overlap & ...
            (assignment == "target" | assignment == "distractor") & ...
            (contains(lower(color), 'yellow') | ...
            contains(lower(color), 'purple'));
        preferred = contains(lower(color), 'yellow');
        if ~prefYellow
            preferred = contains(lower(color), 'purple');
        end
        masks = [onCapsule & assignment == "target" & preferred, ...
            onCapsule & assignment == "distractor" & preferred, ...
            onCapsule & assignment == "target" & ~preferred, ...
            onCapsule & assignment == "distractor" & ~preferred];
        if isvector(response.nTrials)
            counts = double(response.nTrials(:));
        else
            counts = double(response.nTrials(globalSite, :))';
        end
        activity = squeeze(double(response.meanAct(globalSite, :, :)));
        siteTrace = nan(4, nBins);
        assert(isequal(size(activity), [expectedStim nBins]), ...
            '%s site %d response shape differs.', name, globalSite);
        for c = 1:4
            usable = masks(:, c) & isfinite(counts) & counts > 0;
            usable = usable & all(isfinite(activity(:, lateBins)), 2);
            nStim(k, c) = nnz(usable);
            nTrials(k, c) = sum(counts(usable));
            if ~any(usable)
                continue;
            end
            values = activity(usable, :);
            weights = counts(usable);
            good = isfinite(values);
            values(~good) = 0;
            numerator = sum(bsxfun(@times, values, weights), 1);
            denominator = sum(bsxfun(@times, double(good), weights), 1);
            tc = numerator ./ denominator;
            siteTrace(c, :) = tc - baseline(local);
        end
        if strcmp(normalization, 'smoothed-abs-peak')
            smoothed = movmean(siteTrace, smoothBins, 2, 'omitnan');
            siteScale = max(abs(smoothed(:, postBins)), [], 'all', 'omitnan');
        else
            siteScale = scale(local);
        end
        normalizationScales(k) = siteScale;
        if isfinite(siteScale) && siteScale > 0
            for c = 1:4
                curves(k, :, c) = siteTrace(c, :) / siteScale;
            end
        end
    end
    valid = all(nTrials >= 1, 2) & isfinite(normalizationScales) & ...
        normalizationScales > 0;
    curves = curves(valid, :, :);
    nStim = nStim(valid, :);
    nTrials = nTrials(valid, :);
    normalizationScales = normalizationScales(valid);
    selected = selected(valid, :);
    attentionP = attentionP(valid);
    bestEffect = curves(:, :, 1) - curves(:, :, 2);
    otherEffect = curves(:, :, 3) - curves(:, :, 4);
    interaction = bestEffect - otherEffect;
    siteLate = mean(interaction(:, lateBins), 2, 'omitnan');
    siteBest = mean(bestEffect(:, lateBins), 2, 'omitnan');
    siteOther = mean(otherEffect(:, lateBins), 2, 'omitnan');
    siteTables{iMonkey} = table( ...
        repmat(string(name), height(selected), 1), ...
        double(selected.SiteGlobal), ...
        double(selected.YellowMinusPurpleDprime), ...
        double(selected.PairedP), attentionP, ...
        siteBest, siteOther, siteLate, normalizationScales, ...
        nStim(:, 1), nStim(:, 2), nStim(:, 3), nStim(:, 4), ...
        nTrials(:, 1), nTrials(:, 2), nTrials(:, 3), nTrials(:, 4), ...
        'VariableNames', {'Monkey','SiteGlobal',colorDprimeColumn, ...
        colorPColumn,'RFAttentionP', ...
        'PreferredAttentionEffect','OtherAttentionEffect', ...
        'Interaction','NormalizationScale','NStimPrefAtt','NStimPrefUnatt', ...
        'NStimOtherAtt','NStimOtherUnatt','NTrialsPrefAtt', ...
        'NTrialsPrefUnatt','NTrialsOtherAtt','NTrialsOtherUnatt'});
    results{iMonkey} = struct('monkey', name, 'timeMs', timeMs, ...
        'siteGlobal', double(selected.SiteGlobal), ...
        'colorP', double(selected.PairedP), ...
        'rfAttentionP', attentionP, ...
        'curves', curves, 'preferredAttentionEffect', bestEffect, ...
        'otherAttentionEffect', otherEffect, ...
        'interaction', interaction, 'lateBins', lateBins, ...
        'nEligibleRF', nnz(found), 'nAllFour', nnz(valid), ...
        'smoothBinsForScale', smoothBins);
    fprintf('%s: %d current RF-defined IT sites, %d with all four conditions.\n', ...
        name, nnz(found), nnz(valid));
end

siteTable = vertcat(siteTables{:});
summary = table();
groups = {'Nilson', 'Figaro', 'Pooled'};
for g = 1:3
    if g == 3
        T = siteTable;
    else
        T = siteTable(siteTable.Monkey == groups{g}, :);
    end
    summary = [summary; summarize(T, groups{g}, false, false, ...
        colorPColumn, colorSignificantColumn)]; %#ok<AGROW>
    summary = [summary; summarize(T, groups{g}, true, false, ...
        colorPColumn, colorSignificantColumn)]; %#ok<AGROW>
    summary = [summary; summarize(T, groups{g}, true, true, ...
        colorPColumn, colorSignificantColumn)]; %#ok<AGROW>
end
OUT = struct();
OUT.Nilson = results{1};
OUT.Figaro = results{2};
OUT.siteTable = siteTable;
OUT.summary = summary;
OUT.colorWindow = colorWindow;
OUT.normalizationMode = normalization;
OUT.colorSiteTablePath = colorPath;
OUT.selection = sprintf(['Current functional IT inclusion; defined RF, finite ' ...
    '%s RF-color d-prime, and all four RF-color x attention cells.'], ...
    colorWindow);
if strcmp(colorWindow, 'early')
    colorWindowMs = '40-240';
else
    colorWindowMs = '300-500';
end
OUT.preference = sprintf(['%s %s ms yellow-minus-purple RF d-prime; ' ...
    'overlapping complementary pairs excluded.'], ...
    colorWindowName, colorWindowMs);
OUT.interaction = ['(preferred attended - preferred unattended) - ' ...
    '(other attended - other unattended), 300-500 ms.'];
OUT.conditionWeighting = ['Stimulus responses pooled by trial count, ' ...
    'as in the earlier RF.m four-condition analysis; not ' ...
    'configuration-matched across all four cells.'];
if strcmp(normalization, 'smoothed-abs-peak')
    OUT.normalization = sprintf(['Site response minus spontaneous, divided ' ...
        'by the maximum absolute 0-500 ms response across four conditions ' ...
        'after an approximately %g-ms boxcar; plotted traces are unsmoothed.'], ...
        opt.SmoothMs);
else
    OUT.normalization = ['Site response minus spontaneous, divided by ' ...
        'maximum early/late color response minus spontaneous.'];
end
OUT.overlap = 'RF-overlap site-stimuli excluded from every condition.';
OUT.attentionSelection = ['RF target-versus-distractor attention test ' ...
    'at 300-500 ms, color balanced; uncorrected p<0.05. This ' ...
    'selection and the color selection are exploratory.'];
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
save(fullfile(outputDir, ...
    'IT_RF_color_attention_interaction_current_NF.mat'), 'OUT', '-v7.3');
writetable(siteTable, fullfile(outputDir, ...
    'IT_RF_color_attention_interaction_current_sites_NF.csv'));
writetable(summary, fullfile(outputDir, ...
    'IT_RF_color_attention_interaction_current_summary_NF.csv'));
fig = makeFigure(results, false, false, colorWindow, normalization);
print(fig, fullfile(outputDir, ...
    'IT_RF_color_attention_interaction_current_NF.svg'), '-dsvg');
print(fig, fullfile(outputDir, ...
    'IT_RF_color_attention_interaction_current_NF.png'), '-dpng', '-r180');
close(fig);
fig = makeFigure(results, true, false, colorWindow, normalization);
if strcmp(colorWindow, 'early')
    significanceLabel = 'early';
else
    significanceLabel = 'late';
end
print(fig, fullfile(outputDir, ...
    ['IT_RF_color_attention_interaction_' significanceLabel '_significant_NF.svg']), '-dsvg');
print(fig, fullfile(outputDir, ...
    ['IT_RF_color_attention_interaction_' significanceLabel '_significant_NF.png']), ...
    '-dpng', '-r180');
close(fig);
fig = makeFigure(results, true, true, colorWindow, normalization);
print(fig, fullfile(outputDir, ...
    'IT_RF_color_attention_interaction_both_significant_NF.svg'), '-dsvg');
print(fig, fullfile(outputDir, ...
    'IT_RF_color_attention_interaction_both_significant_NF.png'), ...
    '-dpng', '-r180');
close(fig);
disp(summary);
end

function row = summarize(T, label, colorSignificantOnly, attentionSignificantOnly, ...
        colorPColumn, colorSignificantColumn)
if colorSignificantOnly
    T = T(isfinite(T.(colorPColumn)) & T.(colorPColumn) < 0.05, :);
end
if attentionSignificantOnly
    T = T(isfinite(T.RFAttentionP) & T.RFAttentionP < 0.05, :);
end
x = double(T.Interaction);
x = x(isfinite(x));
n = numel(x);
meanEffect = mean(x);
medianEffect = median(x);
semEffect = std(x) / sqrt(n);
nPositive = nnz(x > 0);
pT = NaN;
pSignedRank = NaN;
pSign = NaN;
if n >= 3
    [~, pT] = ttest(x, 0);
    pSignedRank = signrank(x, 0);
    pSign = min(1, 2 * binocdf(min(nPositive, n - nPositive), n, 0.5));
end
row = table(string(label), logical(colorSignificantOnly), ...
    logical(attentionSignificantOnly), n, ...
    nPositive, meanEffect, medianEffect, semEffect, pT, pSignedRank, ...
    pSign, ...
    'VariableNames', {'Monkey',colorSignificantColumn, ...
    'RFAttentionSignificantOnly','NSites', ...
    'NPositive','MeanInteraction','MedianInteraction','SEM', ...
    'TTestP','SignedRankP','SignTestP'});
end

function fig = makeFigure(results, colorSignificantOnly, attentionSignificantOnly, ...
        colorWindow, normalization)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1050 650]);
set(fig, 'DefaultAxesFontName', 'Calibri', ...
    'DefaultTextFontName', 'Calibri');
if strcmp(normalization, 'smoothed-abs-peak')
    sgtitle(sprintf('RF color preference: %s | smoothed absolute-peak scale', ...
        colorWindow));
elseif strcmp(colorWindow, 'late')
    sgtitle('RF color preference and significance: 300-500 ms');
end
colors = [0.10 0.45 0.85; 0.42 0.70 0.91; ...
    0.72 0.27 0.38; 0.90 0.59 0.65];
for i = 1:2
    result = results{i};
    if colorSignificantOnly || attentionSignificantOnly
        keep = true(size(result.colorP));
        if colorSignificantOnly
            keep = keep & isfinite(result.colorP) & ...
                result.colorP < 0.05;
        end
        if attentionSignificantOnly
            keep = keep & isfinite(result.rfAttentionP) & ...
                result.rfAttentionP < 0.05;
        end
        result.curves = result.curves(keep, :, :);
        result.preferredAttentionEffect = ...
            result.preferredAttentionEffect(keep, :);
        result.otherAttentionEffect = result.otherAttentionEffect(keep, :);
        result.nAllFour = nnz(keep);
    end
    ax = subplot(2, 2, i, 'Parent', fig);
    hold(ax, 'on');
    for c = 1:4
        plot(ax, result.timeMs, ...
            mean(result.curves(:, :, c), 1, 'omitnan'), ...
            'Color', colors(c, :), 'LineWidth', 1.8);
    end
    xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
    title(ax, sprintf('%s | N=%d', result.monkey, result.nAllFour));
    ylabel(ax, 'Normalized response');
    if i == 2
        legend(ax, {'Preferred attended','Preferred unattended', ...
            'Other attended','Other unattended'}, ...
            'Location', 'best', 'Box', 'off');
    end
    ax = subplot(2, 2, i + 2, 'Parent', fig);
    hold(ax, 'on');
    plot(ax, result.timeMs, ...
        mean(result.preferredAttentionEffect, 1, 'omitnan'), ...
        'Color', colors(1, :), 'LineWidth', 2);
    plot(ax, result.timeMs, ...
        mean(result.otherAttentionEffect, 1, 'omitnan'), ...
        'Color', colors(3, :), 'LineWidth', 2);
    yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
    xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
    xlabel(ax, 'Time from stimulus onset (ms)');
    ylabel(ax, 'Attention effect');
    if i == 2
        legend(ax, {'RF-preferred color','Other RF color'}, ...
            'Location', 'best', 'Box', 'off');
    end
end
end
