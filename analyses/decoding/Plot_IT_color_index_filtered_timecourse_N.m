function OUT = Plot_IT_color_index_filtered_timecourse_N(varargin)
%PLOT_IT_COLOR_INDEX_FILTERED_TIMECOURSE_N Apply a baseline-relative index.

p = inputParser;
p.addParameter('MinimumColorIndex', 0.25, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
p.addParameter('UseColorIndex', true, @(x) islogical(x) && isscalar(x));
p.addParameter('TopNSignificant', inf, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
sourceFile = fullfile(cfg.resultsDir, ...
    'IT_dominant_color_tuning_preferred_vs_nonpreferred_timecourse_N.mat');
S = load(sourceFile, 'OUT');
D = S.OUT;
timeMs = double(D.timeMs(:));
late = timeMs >= 300 & timeMs <= 500;

preferredLate = mean(double(D.preferredBySite(:, late)), 2, 'omitnan');
nonpreferredLate = mean(double(D.nonpreferredBySite(:, late)), 2, 'omitnan');
baselineRelativeAverage = 0.5 * (preferredLate + nonpreferredLate);
colorIndex = (preferredLate - nonpreferredLate) ./ ...
    abs(baselineRelativeAverage);
if opt.UseColorIndex
    indexKeep = isfinite(colorIndex) & colorIndex >= opt.MinimumColorIndex;
else
    indexKeep = true(size(colorIndex));
end
includedLocal = find(D.included);
pValue = double(D.selectedP(includedLocal));
keep = indexKeep;
if isfinite(opt.TopNSignificant) && nnz(keep) > opt.TopNSignificant
    candidate = find(keep);
    [~, rankOrder] = sort(pValue(candidate), 'ascend');
    keep(:) = false;
    keep(candidate(rankOrder(1:opt.TopNSignificant))) = true;
end
assert(any(keep), 'No sites pass the requested color-index threshold.');

preferred = double(D.preferredBySite(keep, :));
nonpreferred = double(D.nonpreferredBySite(keep, :));
difference = preferred - nonpreferred;
nSites = nnz(keep);
preferredMean = mean(preferred, 1, 'omitnan');
nonpreferredMean = mean(nonpreferred, 1, 'omitnan');
preferredSEM = std(preferred, 0, 1, 'omitnan') / sqrt(nSites);
nonpreferredSEM = std(nonpreferred, 0, 1, 'omitnan') / sqrt(nSites);
lateDifference = mean(mean(difference(:, late), 2, 'omitnan'), 'omitnan');

isDirectionAll = logical(D.directionWins(includedLocal));
nDirection = nnz(keep & isDirectionAll);
nPosition = nnz(keep & ~isDirectionAll);
nSmallDenominator = nnz(keep & abs(baselineRelativeAverage) < 0.1);

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Position', [100 80 1100 720], ...
    'Visible', visibility);
ax = axes(fig, 'Position', [0.11 0.19 0.84 0.69]);
hold(ax, 'on');
allValues = [preferredMean + preferredSEM; ...
    preferredMean - preferredSEM; ...
    nonpreferredMean + nonpreferredSEM; ...
    nonpreferredMean - nonpreferredSEM];
yLimit = [min(allValues(:)) max(allValues(:))];
padding = max(0.12, 0.08 * diff(yLimit));
yLimit = yLimit + [-padding padding];
patch(ax, [0 500 500 0], ...
    [yLimit(1) yLimit(1) yLimit(2) yLimit(2)], ...
    [0.94 0.95 0.95], 'EdgeColor', 'none', 'FaceAlpha', 0.55);
patch(ax, [300 500 500 300], ...
    [yLimit(1) yLimit(1) yLimit(2) yLimit(2)], ...
    [0.99 0.94 0.78], 'EdgeColor', 'none', 'FaceAlpha', 0.45);
preferredColor = [0.84 0.23 0.12];
nonpreferredColor = [0.24 0.47 0.72];
drawBand(ax, timeMs, preferredMean, preferredSEM, preferredColor);
drawBand(ax, timeMs, nonpreferredMean, nonpreferredSEM, nonpreferredColor);
hPreferred = plot(ax, timeMs, preferredMean, '-', ...
    'Color', preferredColor, 'LineWidth', 3);
hNonpreferred = plot(ax, timeMs, nonpreferredMean, '-', ...
    'Color', nonpreferredColor, 'LineWidth', 3);
plot(ax, [0 0], yLimit, '-', 'Color', [0.25 0.27 0.28], ...
    'LineWidth', 1.1, 'HandleVisibility', 'off');
set(ax, 'XLim', [timeMs(1) timeMs(end)], 'YLim', yLimit, ...
    'FontSize', 13, 'LineWidth', 1, 'Box', 'off', 'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.15;
xlabel(ax, 'Time from stimulus onset (ms)');
ylabel(ax, 'Response relative to baseline (spontaneous SD)');
if isfinite(opt.TopNSignificant) && opt.UseColorIndex
    titleText = sprintf(['IT color tuning: %d most significant sites\n' ...
        'color index >= %.2f (%d rotational, %d positional)'], ...
        nSites, opt.MinimumColorIndex, nDirection, nPosition);
elseif isfinite(opt.TopNSignificant)
    titleText = sprintf(['IT color tuning: %d most significant sites\n' ...
        '%d rotational, %d positional'], ...
        nSites, nDirection, nPosition);
else
    titleText = sprintf(['IT color tuning with color index >= %.2f\n' ...
        'N=%d (%d rotational, %d positional)'], ...
        opt.MinimumColorIndex, nSites, nDirection, nPosition);
end
title(ax, titleText, 'FontSize', 16, 'FontWeight', 'bold');
legend(ax, [hPreferred hNonpreferred], ...
    {'Preferred configuration','Nonpreferred configuration'}, ...
    'Location', 'northwest', 'Box', 'off');
if opt.UseColorIndex
    footer = sprintf(['Index=(preferred-nonpreferred)/abs(mean relative ' ...
        'to baseline). Late difference %.3f SD. %d/%d retained sites have ' ...
        'abs(mean)<0.1 SD. Shading=SEM.'], ...
        lateDifference, nSmallDenominator, nSites);
else
    footer = sprintf(['Sites selected only by the smallest rotational or ' ...
        'positional p-values. Late difference %.3f SD. Shading=SEM.'], ...
        lateDifference);
end
annotation(fig, 'textbox', [0.08 0.045 0.84 0.075], ...
    'String', footer, ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11, 'Color', [0.28 0.30 0.31]);

thresholdTag = strrep(sprintf('%.2f', opt.MinimumColorIndex), '.', 'p');
if opt.UseColorIndex
    stem = ['IT_dominant_color_tuning_colorIndex' thresholdTag '_N'];
else
    stem = 'IT_dominant_color_tuning_noColorIndex_N';
end
if isfinite(opt.TopNSignificant)
    stem = sprintf('%s_top%d', stem, opt.TopNSignificant);
end
OUT = struct();
OUT.sourceFile = sourceFile;
OUT.minimumColorIndex = opt.MinimumColorIndex;
OUT.useColorIndex = opt.UseColorIndex;
OUT.topNSignificant = opt.TopNSignificant;
OUT.colorIndex = colorIndex;
OUT.indexKeep = indexKeep;
OUT.keep = keep;
OUT.pValue = pValue;
OUT.siteIndexGlobal = D.includedSites(keep);
OUT.isDirection = isDirectionAll(keep);
OUT.baselineRelativeAverage = baselineRelativeAverage;
OUT.nSites = nSites;
OUT.nIndexEligible = nnz(indexKeep);
OUT.nDirection = nDirection;
OUT.nPosition = nPosition;
OUT.nSmallDenominator = nSmallDenominator;
OUT.lateDifference = lateDifference;
OUT.timeMs = timeMs;
OUT.preferredMean = preferredMean;
OUT.nonpreferredMean = nonpreferredMean;
OUT.preferredSEM = preferredSEM;
OUT.nonpreferredSEM = nonpreferredSEM;
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10.5 7.2], ...
        'PaperSize', [10.5 7.2]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
if opt.UseColorIndex
    fprintf(['Color-index filter %.2f: retained %d sites (%d rotational, ' ...
        '%d positional); late difference %.3f SD; %d have ' ...
        'abs(mean)<0.1 SD.\n'], opt.MinimumColorIndex, nSites, ...
        nDirection, nPosition, lateDifference, nSmallDenominator);
else
    fprintf(['No color-index filter: retained %d sites (%d rotational, ' ...
        '%d positional); late difference %.3f SD.\n'], ...
        nSites, nDirection, nPosition, lateDifference);
end
end

function drawBand(ax, x, average, sem, color)
x = x(:);
average = average(:);
sem = sem(:);
band = fill(ax, [x; flipud(x)], ...
    [average + sem; flipud(average - sem)], color, 'EdgeColor', 'none');
band.FaceAlpha = 0.18;
end
