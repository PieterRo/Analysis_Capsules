function OUT = Replot_IT_RF_Color_Attention_EarlySelection_AbsPeak_N(varargin)
%REPLOT_IT_RF_COLOR_ATTENTION_EARLYSELECTION_ABSPEAK_N Renormalize the saved N=8 analysis.

p = inputParser;
p.addParameter('SourceFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SmoothMs', 50, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.parse(varargin{:});
opt = p.Results;

cfg = config();
sourceFile = char(opt.SourceFile);
if isempty(sourceFile)
    sourceFile = fullfile(cfg.resultsDir, ...
        'attention_colorpref_timeseries_IT_RFm_N_d20_early_paired.mat');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, ...
        'IT_RF_color_attention_early_selection_abs_peak_N');
end
assert(isfile(sourceFile), 'Missing saved early-selection IT analysis.');
saved = load(sourceFile, 'OUT');
source = saved.OUT;
assert(strcmp(char(source.monkeySuffix), 'N') && ...
    strcmp(char(source.params.colorTuneWindow), 'early') && ...
    source.params.attentionTimeIdx == 3 && ...
    source.params.normalizeResponses, ...
    'Source must be the normalized Nilson early-color/late-attention analysis.');

sites = double(source.siteIdxGlobal(:));
timeMs = double(source.timeCentersMs(:));
nSites = numel(sites);
nBins = numel(timeMs);
assert(nSites == 8 && numel(unique(sites)) == nSites, ...
    'The reference analysis no longer contains the expected eight sites.');
assert(all(diff(timeMs) > 0), 'Time bins must be increasing.');
stepMs = median(diff(timeMs));
smoothBins = max(1, round(opt.SmoothMs / stepMs));
postBins = timeMs >= 0 & timeMs < 500;
assert(any(postBins), 'No 0-500 ms bins are available.');

oldCurves = cat(3, double(source.tcBestAtt), ...
    double(source.tcBestNon), double(source.tcWorstAtt), ...
    double(source.tcWorstNon));
assert(isequal(size(oldCurves), [nSites nBins 4]), ...
    'Saved four-condition time courses have unexpected dimensions.');
assert(max(abs(mean(oldCurves(:, :, 1), 1, 'omitnan') - ...
    double(source.meanBestAtt(:)'))) < 1e-10, ...
    'Saved site curves do not reproduce the original figure mean.');

curves = nan(size(oldCurves));
scale = nan(nSites, 1);
for k = 1:nSites
    siteCurves = squeeze(oldCurves(k, :, :))';
    smoothed = movmean(siteCurves, smoothBins, 2, 'omitnan');
    scale(k) = max(abs(smoothed(:, postBins)), [], 'all', 'omitnan');
    assert(isfinite(scale(k)) && scale(k) > 0, ...
        'Site %d has no valid absolute-peak scale.', sites(k));
    for c = 1:4
        curves(k, :, c) = siteCurves(c, :) / scale(k);
    end
end

preferredEffect = curves(:, :, 1) - curves(:, :, 2);
otherEffect = curves(:, :, 3) - curves(:, :, 4);
interaction = preferredEffect - otherEffect;
OUT = struct();
OUT.sourceFile = sourceFile;
OUT.siteGlobal = sites;
OUT.timeMs = timeMs;
OUT.curves = curves;
OUT.preferredAttentionEffect = preferredEffect;
OUT.otherAttentionEffect = otherEffect;
OUT.interaction = interaction;
OUT.scaleRelativeToSavedCurves = scale;
OUT.smoothMsForScale = opt.SmoothMs;
OUT.smoothBinsForScale = smoothBins;
OUT.selection = ['Exactly the eight sites and four condition assignments ' ...
    'saved by the early paired-weighted RF-color, late RF-attention analysis.'];
OUT.normalization = ['Each saved site trace was already baseline-subtracted ' ...
    'and divided by one positive site scale. Dividing all four traces ' ...
    'by their shared smoothed absolute 0-500 ms peak is algebraically ' ...
    'equivalent to normalizing the original baseline-subtracted responses ' ...
    'by that absolute peak. Plot traces and late-window means are unsmoothed.'];

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
save(fullfile(outputDir, ...
    'IT_RF_color_attention_early_selection_abs_peak_N.mat'), 'OUT');
siteTable = table(sites, scale, 'VariableNames', ...
    {'SiteGlobal','ScaleRelativeToSavedCurves'});
writetable(siteTable, fullfile(outputDir, ...
    'IT_RF_color_attention_early_selection_abs_peak_N_sites.csv'));
fig = makeFigure(OUT);
print(fig, fullfile(outputDir, ...
    'IT_RF_color_attention_early_selection_abs_peak_N.svg'), '-dsvg');
print(fig, fullfile(outputDir, ...
    'IT_RF_color_attention_early_selection_abs_peak_N.png'), ...
    '-dpng', '-r180');
close(fig);
fprintf('Nilson IT: %d original sites; %d-bin scale boxcar (~%g ms).\n', ...
    nSites, smoothBins, smoothBins * stepMs);
end

function fig = makeFigure(OUT)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1500 580]);
set(fig, 'DefaultAxesFontName', 'Calibri', ...
    'DefaultTextFontName', 'Calibri');
green = [0.10 0.60 0.23];
lightGreen = [0.43 0.75 0.42];
purple = [0.56 0.27 0.69];
lightPurple = [0.76 0.55 0.80];

ax = subplot(2, 2, [1 3], 'Parent', fig);
hold(ax, 'on');
for c = 1:4
    colors = [green; lightGreen; purple; lightPurple];
    drawCurve(ax, OUT.timeMs, OUT.curves(:, :, c), colors(c, :), ...
        c == 2 || c == 4);
end
xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
xlim(ax, [-200 500]);
xlabel(ax, 'Time from stimulus onset (ms)');
ylabel(ax, 'Normalized response');
title(ax, 'Nilson IT | early color, late attention | N=8');
legend(ax, {'Preferred attended','Preferred unattended', ...
    'Other attended','Other unattended'}, ...
    'Location', 'best', 'Box', 'off');

ax = subplot(2, 2, 2, 'Parent', fig);
hold(ax, 'on');
drawCurve(ax, OUT.timeMs, OUT.preferredAttentionEffect, green, false);
drawCurve(ax, OUT.timeMs, OUT.otherAttentionEffect, purple, false);
xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
xlim(ax, [-200 500]);
ylabel(ax, 'Attention effect');
title(ax, 'Attention effect by RF color');
legend(ax, {'Preferred','Other'}, 'Location', 'best', 'Box', 'off');

ax = subplot(2, 2, 4, 'Parent', fig);
hold(ax, 'on');
drawCurve(ax, OUT.timeMs, OUT.interaction, [0.20 0.20 0.20], false);
xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
xlim(ax, [-200 500]);
xlabel(ax, 'Time from stimulus onset (ms)');
ylabel(ax, 'Difference of attention effects');
title(ax, 'Preferred minus other');
sgtitle('Original eight sites | smoothed absolute-peak normalization');
end

function drawCurve(ax, timeMs, values, color, dashed)
average = mean(values, 1, 'omitnan');
sem = std(values, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(values), 1));
t = timeMs(:)';
patch(ax, [t fliplr(t)], [average-sem fliplr(average+sem)], ...
    color, 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
if dashed
    style = '--';
else
    style = '-';
end
plot(ax, timeMs, average, style, 'Color', color, 'LineWidth', 2);
end
