function OUT = Plot_Nilson_IT_Site910_RF_Color_Attention_Quartet(varargin)
%PLOT_NILSON_IT_SITE910_RF_COLOR_ATTENTION_QUARTET Four-condition example.

p = inputParser;
p.addParameter('Quartet', 7, @(x) isnumeric(x) && isscalar(x) && ...
    x >= 1 && x <= 96 && x == floor(x));
p.addParameter('RecordingDay', 2, @(x) ismember(x, [1 2]));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SmoothMs', 15, @(x) isnumeric(x) && isscalar(x) && ...
    x >= 1 && x == floor(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, 'Nilson_IT_attended_color_global');
end
G = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange', 'RTAB384');
siteGlobal = 910;
siteLocal = find(double(G.RFrange(:)) == siteGlobal);
assert(isscalar(siteLocal), 'Site 910 needs exactly one stored RF center.');
siteTable = G.Tall_IT(1).T;
rfX = double(siteTable.x_px(siteLocal));
rfY = double(siteTable.y_px(siteLocal));
assert(isfinite(rfX) && isfinite(rfY) && ...
    rfX >= 1 && rfX <= 1024 && rfY >= 1 && rfY <= 768, ...
    'Site 910 does not have an in-bounds RF center.');

base = 8 * floor((opt.Quartet - 1) / 2);
first = 1 + 2 * mod(opt.Quartet - 1, 2);
stimulus = base + first + [0 1 4 5];
rfColor = strings(4, 1);
attendedColor = strings(4, 1);
for k = 1:4
    T = G.Tall_IT(stimulus(k)).T;
    assert(~T.overlap(siteLocal) && ...
        (T.assignment(siteLocal) == "target" || ...
        T.assignment(siteLocal) == "distractor"), ...
        'The RF must lie on one non-overlap capsule in all four stimuli.');
    storedColor = string(T.center_color(siteLocal));
    if storedColor == "yellowArm"
        rfColor(k) = "yellow";
    else
        assert(storedColor == "purple", 'Unexpected color at the RF center.');
        rfColor(k) = "purple";
    end
    if G.RTAB384(stimulus(k), 8) == 2
        attendedColor(k) = "yellow";
    else
        assert(G.RTAB384(stimulus(k), 8) == 1, ...
            'Unexpected attended-color code.');
        attendedColor(k) = "purple";
    end
end
for rf = ["purple" "yellow"]
    for attended = ["purple" "yellow"]
        assert(nnz(rfColor == rf & attendedColor == attended) == 1, ...
            'The quartet does not cross RF color with attended color.');
    end
end

dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
trialMat = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
responseMat = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
ALLMAT = double(trialMat.ALLMAT);
timeMs = double(trialMat.tb);
timeMs = timeMs(:)';
response = squeeze(double(responseMat.normMUA( ...
    siteGlobal, 1:size(ALLMAT, 1), 1:numel(timeMs))));
pre = timeMs >= -200 & timeMs < 0;
early = timeMs >= 40 & timeMs < 240;
late = timeMs >= 300 & timeMs <= 500;
assert(nnz(pre) == 200 && nnz(early) == 200 && nnz(late) == 200, ...
    'Unexpected sample count in established response windows.');

trialCount = zeros(4, 1);
meanTrace = nan(4, numel(timeMs));
for k = 1:4
    trialRows = ALLMAT(:, 1) == stimulus(k) & ...
        ALLMAT(:, 9) == 1 & ALLMAT(:, 11) == opt.RecordingDay;
    trialCount(k) = nnz(trialRows);
    assert(trialCount(k) >= 2, ...
        'Stimulus %d has fewer than two correct trials on day %d.', ...
        stimulus(k), opt.RecordingDay);
    meanTrace(k, :) = mean(response(trialRows, :), 1, 'omitnan');
end

saved = load(fullfile(cfg.resultsDir, 'Nilson_IT_attended_color_global', ...
    'Nilson_IT_attended_color_global.mat'), 'OUT');
siteIndex = find(saved.OUT.siteIndexGlobal == siteGlobal);
assert(isscalar(siteIndex), 'Site 910 is missing from the saved IT selection.');
spontaneousSD = double(saved.OUT.spontaneousSD(siteIndex));
sharedBaseline = mean(meanTrace(:, pre), 'all');
normalized = (meanTrace - sharedBaseline) / spontaneousSD;
displayTrace = movmean(normalized, opt.SmoothMs, 2);
earlyMean = mean(normalized(:, early), 2);
lateMean = mean(normalized(:, late), 2);

OUT = struct();
OUT.siteGlobal = siteGlobal;
OUT.rfCenterPx = [rfX rfY];
OUT.quartet = opt.Quartet;
OUT.recordingDay = opt.RecordingDay;
OUT.stimulus = stimulus(:);
OUT.rfColor = rfColor;
OUT.attendedColor = attendedColor;
OUT.trialCount = trialCount;
OUT.timeMs = timeMs(:);
OUT.earlyMeanSD = earlyMean;
OUT.lateMeanSD = lateMean;
OUT.earlyRFColorEffectSD = mean(earlyMean(rfColor == "purple")) - ...
    mean(earlyMean(rfColor == "yellow"));
OUT.lateRFColorEffectSD = mean(lateMean(rfColor == "purple")) - ...
    mean(lateMean(rfColor == "yellow"));
OUT.earlyAttentionColorEffectSD = ...
    mean(earlyMean(attendedColor == "yellow")) - ...
    mean(earlyMean(attendedColor == "purple"));
OUT.lateAttentionColorEffectSD = ...
    mean(lateMean(attendedColor == "yellow")) - ...
    mean(lateMean(attendedColor == "purple"));
OUT.baseline = 'Common four-condition mean at -200 to 0 ms on the selected day.';
OUT.normalization = 'Pooled site spontaneous SD from the saved IT analysis.';
OUT.smoothMs = opt.SmoothMs;

fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1100 620]);
ax = axes('Parent', fig, 'Position', [0.09 0.23 0.64 0.65]);
hold(ax, 'on');
purple = [0.43 0.19 0.65];
yellow = [0.70 0.52 0];
for k = 1:4
    lineColor = purple;
    if rfColor(k) == "yellow"
        lineColor = yellow;
    end
    lineStyle = '--';
    if attendedColor(k) == "yellow"
        lineStyle = '-';
    end
    plot(ax, timeMs, displayTrace(k, :), ...
        'Color', lineColor, 'LineStyle', lineStyle, 'LineWidth', 2, ...
        'DisplayName', sprintf('RF %s | attend %s (n=%d)', ...
        rfColor(k), attendedColor(k), trialCount(k)));
end
xline(ax, 0, ':', 'Color', [0.45 0.45 0.45], ...
    'HandleVisibility', 'off');
yline(ax, 0, ':', 'Color', [0.65 0.65 0.65], ...
    'HandleVisibility', 'off');
xlim(ax, [-100 500]);
xlabel(ax, 'Time from stimulus onset (ms)');
ylabel(ax, 'Response relative to spontaneous (SD)');
title(ax, sprintf('Nilson IT site 910 | quartet %d | day %d', ...
    opt.Quartet, opt.RecordingDay));
legend(ax, 'Location', 'eastoutside', 'Box', 'off');
grid(ax, 'on');
annotation(fig, 'textbox', [0.08 0.035 0.84 0.13], ...
    'String', sprintf(['RF purple - yellow: early %+.2f, late %+.2f SD.  ' ...
    'Attend yellow - purple: early %+.2f, late %+.2f SD.\n' ...
    'Solid = attend yellow; dashed = attend purple. ' ...
    '%d-ms display smoothing; window means are unsmoothed.\n' ...
    'The overlap also changes color between attended-color conditions.'], ...
    OUT.earlyRFColorEffectSD, OUT.lateRFColorEffectSD, ...
    OUT.earlyAttentionColorEffectSD, OUT.lateAttentionColorEffectSD, ...
    opt.SmoothMs), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 10);

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
stem = sprintf('Nilson_IT_site910_quartet%02d_day%d_RF_color_attention', ...
    opt.Quartet, opt.RecordingDay);
save(fullfile(outputDir, [stem '.mat']), 'OUT');
T = table(stimulus(:), rfColor, attendedColor, trialCount, ...
    earlyMean, lateMean, 'VariableNames', ...
    {'stimulus', 'rfColor', 'attendedColor', 'nCorrectTrials', ...
    'earlyResponseSD', 'lateResponseSD'});
writetable(T, fullfile(outputDir, [stem '.csv']));
print(fig, fullfile(outputDir, [stem '.png']), '-dpng', '-r180');
print(fig, fullfile(outputDir, [stem '.svg']), '-dsvg');
close(fig);
fprintf(['Quartet %d, day %d: early RF purple-yellow = %+.3f SD; ' ...
    'late attend yellow-purple = %+.3f SD.\n'], ...
    opt.Quartet, opt.RecordingDay, OUT.earlyRFColorEffectSD, ...
    OUT.lateAttentionColorEffectSD);
end
