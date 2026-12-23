function OUT = Analyze_V1_V4_RF_Color_Attention_Interaction_Current_NF(varargin)
%ANALYZE_V1_V4_RF_COLOR_ATTENTION_INTERACTION_CURRENT_NF Four RF conditions.
% Select sites with RF-color tuning and late RF attention
% modulation; test whether attention acts more strongly on the RF-preferred
% color. RF-overlap site-stimuli do not enter any condition.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('ColorWindow', 'early', @(x) any(strcmpi(string(x), ["early", "late"])));
p.addParameter('ColorSiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('Normalization', 'signed-window-max', ...
    @(x) any(strcmpi(string(x), ["signed-window-max", "smoothed-abs-peak"])));
p.addParameter('SmoothMs', 50, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.parse(varargin{:});
cfg = config();
colorWindow = lower(char(p.Results.ColorWindow));
normalization = lower(char(p.Results.Normalization));
colorWindowName = [upper(colorWindow(1)) colorWindow(2:end)];
colorDprimeColumn = [colorWindowName 'ColorDprime'];
colorPColumn = [colorWindowName 'ColorP'];
outputDir = char(p.Results.OutputDir);
if isempty(outputDir)
    if strcmp(normalization, 'smoothed-abs-peak')
        outputDir = fullfile(cfg.resultsDir, sprintf( ...
            'V1_V4_RF_color_attention_interaction_%s_abs_peak_NF', colorWindow));
    elseif strcmp(colorWindow, 'early')
        outputDir = fullfile(cfg.resultsDir, ...
            'V1_V4_RF_color_attention_interaction_current_NF');
    else
        outputDir = fullfile(cfg.resultsDir, ...
            'V1_V4_RF_color_attention_interaction_late_RF_color_NF');
    end
end
colorPath = char(p.Results.ColorSiteTable);
if isempty(colorPath)
    stem = sprintf('Capsule_RF_color_dprime_%s', colorWindow);
    colorPath = fullfile(cfg.resultsDir, stem, [stem '_sites_NF.csv']);
end
assert(isfile(colorPath), 'Missing selected RF-color site table.');
colorSites = readtable(colorPath);

areas = {'V1', 'V4'};
monkeys = {'Nilson', 'Figaro'};
suffixes = {'N', 'F'};
groups = cell(2, 2);
siteTables = cell(4, 1);
summaryRows = cell(4, 1);
for iArea = 1:2
    area = areas{iArea};
    for iMonkey = 1:2
        monkey = monkeys{iMonkey};
        suffix = suffixes{iMonkey};
        if iMonkey == 1
            geometryDir = cfg.matDir;
            responsePath = fullfile(cfg.matDir, ...
                'Resp_capsules_N_d20.mat');
            snrPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
            threshold = 0.7;
            loadArgs = {'cfg', cfg};
            expectedStim = 384;
        else
            geometryDir = fullfile(fileparts(cfg.resultsRoot), ...
                'Figaro files');
            responsePath = fullfile(cfg.resultsDir, ...
                'Resp_capsules_F_d12.mat');
            snrPath = fullfile(cfg.resultsDir, ...
                'SNR_capsules_F_d12.mat');
            threshold = 0.5;
            loadArgs = {'cfg', cfg, 'sessions', [1 2 3], ...
                'dayCol', 10, 'expectedMaxStim', 216};
            expectedStim = 216;
        end

        geometry = load(fullfile(geometryDir, ...
            sprintf('Tall_%s_lines_%s.mat', area, suffix)));
        tall = geometry.(sprintf('Tall_%s', area));
        [stimNums, order] = sort([tall.stimNum]);
        assert(isequal(stimNums(:), (1:expectedStim)'), ...
            '%s %s stimulus geometry differs.', monkey, area);
        tall = tall(order);
        if isfield(geometry, 'RFrange')
            globalSites = double(geometry.RFrange(:));
        else
            assert(strcmp(area, 'V1'), ...
                'Only V1 geometry may omit RFrange.');
            globalSites = (1:height(tall(1).T))';
        end
        eligible = colorSites(strcmp(string(colorSites.Monkey), monkey) & ...
            strcmp(string(colorSites.Area), area), :);
        [found, localSites] = ismember( ...
            double(eligible.SiteGlobal), globalSites);
        assert(all(found) && ...
            numel(unique(localSites)) == height(eligible), ...
            '%s %s RF-color site indices differ.', monkey, area);

        response = load_capsules_struct_exclusion_aware( ...
            responsePath, suffix, loadArgs{:});
        snrResponse = load_capsules_struct_exclusion_aware( ...
            snrPath, suffix, loadArgs{:});
        assert(size(response.meanAct, 2) == expectedStim && ...
            size(response.meanAct, 1) >= max(globalSites), ...
            '%s %s response dimensions differ.', monkey, area);
        localSNR = snrResponse;
        localSNR.meanAct = snrResponse.meanAct(globalSites, :, :);
        localSNR.meanSqAct = snrResponse.meanSqAct(globalSites, :, :);
        if ~isvector(snrResponse.nTrials)
            localSNR.nTrials = snrResponse.nTrials(globalSites, :);
        end
        snr = compute_snr_per_color_sites(localSNR, tall, ...
            (1:numel(globalSites))', 'Verbose', false);
        snrFour = [snr.yellowEarly(:), snr.yellowLate(:), ...
            snr.purpleEarly(:), snr.purpleLate(:)];
        bestSNR = max(snrFour, [], 2, 'omitnan');
        assert(all(bestSNR(localSites) > threshold), ...
            '%s %s eligible RF-color sites differ from current SNR mask.', ...
            monkey, area);
        attentionOpts = struct('v1Sites', (1:numel(globalSites))', ...
            'timeIdx', 3, 'excludeOverlap', true, 'verbose', false, ...
            'epsDen', 1e-6);
        attention = attention_modulation_V1_3bin( ...
            localSNR, tall, snr, attentionOpts);
        assert(isequal(double(localSNR.timeWindows(3, :)), ...
            [300 500]), '%s %s attention window differs.', monkey, area);
        attentionP = double(attention.pValueTD(localSites));
        colorSig = isfinite(eligible.PairedP) & eligible.PairedP < 0.05;
        attentionSig = isfinite(attentionP) & attentionP < 0.05;
        both = colorSig & attentionSig & ...
            isfinite(eligible.YellowMinusPurpleDprime) & ...
            eligible.YellowMinusPurpleDprime ~= 0;
        nEligible = height(eligible);
        nColor = nnz(colorSig);
        nAttention = nnz(attentionSig);
        nBoth = nnz(both);
        selected = eligible(both, :);
        selectedLocal = localSites(both);
        selectedAttentionP = attentionP(both);

        nBins = size(response.meanAct, 3);
        timeMs = mean(double(response.timeWindows), 2);
        stepMs = median(diff(timeMs));
        smoothBins = max(1, round(p.Results.SmoothMs / stepMs));
        postBins = timeMs >= 0 & timeMs < 500;
        lateBins = timeMs >= 300 & timeMs < 500;
        assert(any(lateBins), '%s %s lacks late bins.', monkey, area);
        curves = nan(height(selected), nBins, 4);
        nStim = zeros(height(selected), 4);
        nTrials = zeros(height(selected), 4);
        normalizationScales = nan(height(selected), 1);
        baseline = double(snr.muSpont(:));
        scale = max([double(snr.muYellowEarly(:)), ...
            double(snr.muYellowLate(:)), ...
            double(snr.muPurpleEarly(:)), ...
            double(snr.muPurpleLate(:))], [], 2) - baseline;
        for k = 1:height(selected)
            local = selectedLocal(k);
            globalSite = globalSites(local);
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
            if selected.YellowMinusPurpleDprime(k) < 0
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
                '%s %s site %d response shape differs.', ...
                monkey, area, globalSite);
            for c = 1:4
                usable = masks(:, c) & isfinite(counts) & counts > 0 & ...
                    all(isfinite(activity(:, lateBins)), 2);
                nStim(k, c) = nnz(usable);
                nTrials(k, c) = sum(counts(usable));
                if any(usable)
                    siteTrace(c, :) = weightedCurve( ...
                        activity(usable, :), counts(usable)) - baseline(local);
                end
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
        complete = all(nTrials >= 1, 2) & ...
            isfinite(normalizationScales) & normalizationScales > 0;
        curves = curves(complete, :, :);
        nStim = nStim(complete, :);
        nTrials = nTrials(complete, :);
        normalizationScales = normalizationScales(complete);
        selected = selected(complete, :);
        selectedAttentionP = selectedAttentionP(complete);
        prefEffect = curves(:, :, 1) - curves(:, :, 2);
        otherEffect = curves(:, :, 3) - curves(:, :, 4);
        interaction = prefEffect - otherEffect;
        sitePref = mean(prefEffect(:, lateBins), 2, 'omitnan');
        siteOther = mean(otherEffect(:, lateBins), 2, 'omitnan');
        siteInteraction = mean(interaction(:, lateBins), 2, 'omitnan');
        row = (iArea - 1) * 2 + iMonkey;
        siteTables{row} = table( ...
            repmat(string(monkey), height(selected), 1), ...
            repmat(string(area), height(selected), 1), ...
            double(selected.SiteGlobal), ...
            double(selected.YellowMinusPurpleDprime), ...
            double(selected.PairedP), selectedAttentionP, ...
            sitePref, siteOther, siteInteraction, normalizationScales, ...
            nStim(:, 1), nStim(:, 2), nStim(:, 3), nStim(:, 4), ...
            nTrials(:, 1), nTrials(:, 2), nTrials(:, 3), nTrials(:, 4), ...
            'VariableNames', {'Monkey','Area','SiteGlobal', ...
            colorDprimeColumn,colorPColumn,'RFAttentionP', ...
            'PreferredAttentionEffect','OtherAttentionEffect', ...
            'Interaction','NormalizationScale','NStimPrefAtt','NStimPrefUnatt', ...
            'NStimOtherAtt','NStimOtherUnatt','NTrialsPrefAtt', ...
            'NTrialsPrefUnatt','NTrialsOtherAtt','NTrialsOtherUnatt'});
        groups{iArea, iMonkey} = struct('area', area, ...
            'monkey', monkey, 'timeMs', timeMs, 'curves', curves, ...
            'preferredAttentionEffect', prefEffect, ...
            'otherAttentionEffect', otherEffect, ...
            'interaction', interaction, 'nEligible', nEligible, ...
            'nColorSignificant', nColor, ...
            'nAttentionSignificant', nAttention, ...
            'nBothSignificant', nBoth, 'nComplete', nnz(complete));
        groups{iArea, iMonkey}.smoothBinsForScale = smoothBins;
        summaryRows{row} = summarize( ...
            monkey, area, nEligible, nColor, nAttention, nBoth, ...
            siteInteraction);
        fprintf(['%s %s: eligible %d, color %d, attention %d, ' ...
            'both %d, complete %d.\n'], monkey, area, nEligible, ...
            nColor, nAttention, nBoth, nnz(complete));
    end
end
OUT = struct();
OUT.groups = groups;
OUT.siteTable = vertcat(siteTables{:});
OUT.summary = vertcat(summaryRows{:});
OUT.colorWindow = colorWindow;
OUT.normalizationMode = normalization;
OUT.colorSiteTablePath = colorPath;
OUT.selection = sprintf(['Current V1/V4 visual SNR inclusion and defined RF; ' ...
    '%s RF-color paired p<0.05 and 300-500 ms RF target-versus-' ...
    'distractor p<0.05, both uncorrected; all four conditions required.'], ...
    colorWindow);
OUT.interaction = ['(preferred attended - preferred unattended) - ' ...
    '(other attended - other unattended), 300-500 ms.'];
OUT.conditionWeighting = ['Stimulus responses pooled by trial count, ' ...
    'matching the earlier four-condition analysis; conditions are ' ...
    'not quartet-matched across all four cells.'];
if strcmp(normalization, 'smoothed-abs-peak')
    OUT.normalization = sprintf(['Response minus spontaneous, divided by ' ...
        'the maximum absolute 0-500 ms response across four conditions ' ...
        'after an approximately %g-ms boxcar; plotted traces are unsmoothed.'], ...
        p.Results.SmoothMs);
else
    OUT.normalization = ['Response minus spontaneous, divided by ' ...
        'maximum early/late color response minus spontaneous.'];
end
OUT.overlap = 'RF-overlap site-stimuli excluded from every condition.';
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
save(fullfile(outputDir, ...
    'V1_V4_RF_color_attention_interaction_current_NF.mat'), ...
    'OUT', '-v7.3');
writetable(OUT.siteTable, fullfile(outputDir, ...
    'V1_V4_RF_color_attention_interaction_sites_NF.csv'));
writetable(OUT.summary, fullfile(outputDir, ...
    'V1_V4_RF_color_attention_interaction_summary_NF.csv'));
fig = plotGroups(groups, false, colorWindow, normalization);
saveFigure(fig, outputDir, 'V1_V4_RF_color_attention_four_conditions_NF');
fig = plotGroups(groups, true, colorWindow, normalization);
saveFigure(fig, outputDir, 'V1_V4_RF_color_attention_effects_NF');
disp(OUT.summary);
end

function tc = weightedCurve(values, counts)
good = isfinite(values);
values(~good) = 0;
numerator = sum(bsxfun(@times, values, counts(:)), 1);
denominator = sum(bsxfun(@times, double(good), counts(:)), 1);
tc = numerator ./ denominator;
end

function row = summarize(monkey, area, nEligible, nColor, nAttention, ...
        nBoth, x)
x = x(isfinite(x));
n = numel(x);
nPositive = nnz(x > 0);
meanEffect = mean(x);
medianEffect = median(x);
semEffect = std(x) / sqrt(n);
pT = NaN;
pSignedRank = NaN;
pSign = NaN;
if n >= 3
    [~, pT] = ttest(x, 0);
    pSignedRank = signrank(x, 0);
    pSign = min(1, 2 * binocdf(min(nPositive, n-nPositive), n, 0.5));
end
row = table(string(monkey), string(area), nEligible, nColor, ...
    nAttention, nBoth, n, nPositive, meanEffect, medianEffect, ...
    semEffect, pT, pSignedRank, pSign, 'VariableNames', ...
    {'Monkey','Area','NEligibleRF','NColorSignificant', ...
    'NAttentionSignificant','NBothSignificant','NComplete', ...
    'NPositive','MeanInteraction','MedianInteraction','SEM', ...
    'TTestP','SignedRankP','SignTestP'});
end

function fig = plotGroups(groups, effectsOnly, colorWindow, normalization)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1120 700]);
set(fig, 'DefaultAxesFontName', 'Calibri', ...
    'DefaultTextFontName', 'Calibri');
if strcmp(normalization, 'smoothed-abs-peak')
    sgtitle(sprintf('RF color preference: %s | smoothed absolute-peak scale', ...
        colorWindow));
elseif strcmp(colorWindow, 'late')
    sgtitle('RF color preference and significance: 300-500 ms');
end
colors = [0.05 0.47 0.78; 0.46 0.70 0.88; ...
    0.65 0.19 0.42; 0.85 0.54 0.66];
for iArea = 1:2
    for iMonkey = 1:2
        group = groups{iArea, iMonkey};
        ax = subplot(2, 2, (iArea - 1) * 2 + iMonkey, ...
            'Parent', fig);
        hold(ax, 'on');
        if effectsOnly
            plotMeanSem(ax, group.timeMs, ...
                group.preferredAttentionEffect, colors(1, :));
            plotMeanSem(ax, group.timeMs, ...
                group.otherAttentionEffect, colors(3, :));
            yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
            if iArea == 1 && iMonkey == 2
                legend(ax, {'RF-preferred color','Other RF color'}, ...
                    'Location', 'best', 'Box', 'off', ...
                    'AutoUpdate', 'off');
            end
            ylabel(ax, 'Attention effect');
        else
            for c = 1:4
                plotMeanSem(ax, group.timeMs, group.curves(:, :, c), ...
                    colors(c, :));
            end
            if iArea == 1 && iMonkey == 2
                legend(ax, {'Preferred attended', ...
                    'Preferred unattended','Other attended', ...
                    'Other unattended'}, 'Location', 'best', ...
                    'Box', 'off', 'AutoUpdate', 'off');
            end
            ylabel(ax, 'Normalized response');
        end
        xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
        title(ax, sprintf('%s %s | N=%d', ...
            group.monkey, group.area, group.nComplete));
        xlabel(ax, 'Time from stimulus onset (ms)');
        xlim(ax, [-200 500]);
    end
end
end

function plotMeanSem(ax, timeMs, data, color)
if isempty(data)
    return;
end
avg = mean(data, 1, 'omitnan');
sem = std(data, 0, 1, 'omitnan') ./ ...
    sqrt(sum(isfinite(data), 1));
if size(data, 1) >= 2
    t = timeMs(:)';
    patch(ax, [t fliplr(t)], [avg-sem fliplr(avg+sem)], ...
        color, 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
end
plot(ax, timeMs, avg, 'Color', color, 'LineWidth', 1.8);
end

function saveFigure(fig, outputDir, stem)
print(fig, fullfile(outputDir, [stem '.svg']), '-dsvg');
print(fig, fullfile(outputDir, [stem '.png']), '-dpng', '-r180');
close(fig);
end
