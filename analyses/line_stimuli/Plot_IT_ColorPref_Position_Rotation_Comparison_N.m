function OUT = Plot_IT_ColorPref_Position_Rotation_Comparison_N(varargin)
%PLOT_IT_COLORPREF_POSITION_ROTATION_COMPARISON_N Matched three-panel plots.

p = inputParser;
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
positionFile = fullfile(cfg.resultsDir, ...
    'attention_colorpref_timeseries_IT_RFm_N_d20_early_paired.mat');
rotationFile = fullfile(cfg.resultsDir, ...
    'attention_colorpref_timeseries_IT_rotational_N_d20_early_paired.mat');
assert(isfile(positionFile), 'Missing %s.', positionFile);
assert(isfile(rotationFile), 'Missing %s.', rotationFile);
positionData = load(positionFile, 'OUT');
rotationData = load(rotationFile, 'OUT');
P = positionData.OUT;
R = rotationData.OUT;

visibility = 'off';
if opt.Visible
    visibility = 'on';
end

position = canonicalPositionData(P);
rotation = canonicalRotationData(R);
positionFigure = makeThreePanel(position, visibility);
rotationFigure = makeThreePanel(rotation, visibility);
overlayFigure = makeOverlay(position, rotation, visibility);

stemPosition = 'IT_color_by_positional_attention_3panel_N';
stemRotation = 'IT_color_by_rotational_attention_3panel_N';
stemOverlay = 'IT_color_attention_interaction_position_vs_rotation_N';
OUT = struct();
OUT.position = position;
OUT.rotation = rotation;
OUT.positionSource = positionFile;
OUT.rotationSource = rotationFile;
OUT.positionFigureFile = fullfile(cfg.resultsDir, [stemPosition '.png']);
OUT.positionFigurePdf = fullfile(cfg.resultsDir, [stemPosition '.pdf']);
OUT.rotationFigureFile = fullfile(cfg.resultsDir, [stemRotation '.png']);
OUT.rotationFigurePdf = fullfile(cfg.resultsDir, [stemRotation '.pdf']);
OUT.overlayFigureFile = fullfile(cfg.resultsDir, [stemOverlay '.png']);
OUT.overlayFigurePdf = fullfile(cfg.resultsDir, [stemOverlay '.pdf']);
OUT.resultFile = fullfile(cfg.resultsDir, ...
    'IT_color_attention_position_rotation_figure_summary_N.mat');

if opt.SaveOutputs
    saveFigure(positionFigure, OUT.positionFigureFile, ...
        OUT.positionFigurePdf, [13.5 6.7]);
    saveFigure(rotationFigure, OUT.rotationFigureFile, ...
        OUT.rotationFigurePdf, [13.5 6.7]);
    saveFigure(overlayFigure, OUT.overlayFigureFile, ...
        OUT.overlayFigurePdf, [9.2 6.2]);
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\nSaved %s\n', OUT.positionFigureFile, ...
        OUT.positionFigurePdf);
    fprintf('Saved %s\nSaved %s\n', OUT.rotationFigureFile, ...
        OUT.rotationFigurePdf);
    fprintf('Saved %s\nSaved %s\n', OUT.overlayFigureFile, ...
        OUT.overlayFigurePdf);
end

if ~opt.Visible
    close(positionFigure);
    close(rotationFigure);
    close(overlayFigure);
else
    OUT.figures = [positionFigure rotationFigure overlayFigure];
end
end

function S = canonicalPositionData(P)
S = struct();
S.kind = 'Positional attention';
S.nSites = numel(P.siteIdxGlobal);
S.time = double(P.timeCentersMs(:));
S.mean = [double(P.meanBestAtt(:)), double(P.meanBestNon(:)), ...
    double(P.meanWorstAtt(:)), double(P.meanWorstNon(:))];
S.sem = [double(P.semBestAtt(:)), double(P.semBestNon(:)), ...
    double(P.semWorstAtt(:)), double(P.semWorstNon(:))];
S.effectMean = [double(P.interaction.meanAttEffectBest(:)), ...
    double(P.interaction.meanAttEffectWorst(:))];
S.effectSem = [double(P.interaction.semAttEffectBest(:)), ...
    double(P.interaction.semAttEffectWorst(:))];
S.interactionMean = double(P.interaction.meanInteraction(:));
S.interactionSem = double(P.interaction.semInteraction(:));
S.significantBin = logical(P.interaction.sigBin(:));
S.window = double(P.interaction.windowMs(:))';
S.windowMean = double(P.interaction.meanWindow);
S.windowMedian = double(P.interaction.medianWindow);
S.windowP = double(P.interaction.pWindow);
S.mainTitle = sprintf(['IT RF_m Best/Worst color x Attention ' ...
    '(N, paired-weighted early, N=%d sites)'], S.nSites);
S.effectTitle = 'IT positional attention effect by color level';
S.effectLabel = '\Delta attention (T - D)';
S.conditionLabels = {'Best color attended', 'Best color non-attended', ...
    'Worst color attended', 'Worst color non-attended'};
end

function S = canonicalRotationData(R)
S = struct();
S.kind = 'Rotational attention';
S.nSites = numel(R.includedSites);
S.time = double(R.timeCentersMs(:));
S.mean = [double(R.meanBestPreferred(:)), ...
    double(R.meanBestOpposite(:)), double(R.meanWorstPreferred(:)), ...
    double(R.meanWorstOpposite(:))];
S.sem = [double(R.semBestPreferred(:)), ...
    double(R.semBestOpposite(:)), double(R.semWorstPreferred(:)), ...
    double(R.semWorstOpposite(:))];
S.effectMean = [double(R.interaction.meanEffectBest(:)), ...
    double(R.interaction.meanEffectWorst(:))];
S.effectSem = [double(R.interaction.semEffectBest(:)), ...
    double(R.interaction.semEffectWorst(:))];
S.interactionMean = double(R.interaction.meanInteraction(:));
S.interactionSem = double(R.interaction.semInteraction(:));
S.significantBin = logical(R.interaction.significantBin(:));
S.window = double(R.interaction.windowMs(:))';
S.windowMean = double(R.interaction.meanWindow);
S.windowMedian = double(R.interaction.medianWindow);
S.windowP = double(R.interaction.pWindow);
S.mainTitle = sprintf(['IT Best/Worst color x Rotational attention\n' ...
    'paired-weighted early, +/-30 deg, N=%d sites'], S.nSites);
S.effectTitle = 'IT rotational attention effect by color level';
S.effectLabel = '\Delta direction (preferred - opposite)';
S.conditionLabels = {'Best color, preferred direction', ...
    'Best color, opposite direction', ...
    'Worst color, preferred direction', ...
    'Worst color, opposite direction'};
end

function fig = makeThreePanel(S, visibility)
colors = [0.08 0.58 0.14; 0.39 0.78 0.42; ...
    0.56 0.18 0.70; 0.82 0.48 0.90];
fig = figure('Color', 'w', 'Position', [40 80 1500 730], ...
    'Visible', visibility, 'Name', S.kind, 'NumberTitle', 'off');
isRotation = strcmp(S.kind, 'Rotational attention');
if isRotation
    axMain = axes('Parent', fig, 'Position', [0.080 0.14 0.465 0.76]);
    axEffect = axes('Parent', fig, 'Position', [0.640 0.57 0.320 0.33]);
    axInteraction = axes('Parent', fig, ...
        'Position', [0.640 0.14 0.320 0.33]);
    notePosition = [0.63 0.025 0.33 0.055];
else
    axMain = axes('Parent', fig, 'Position', [0.065 0.14 0.49 0.76]);
    axEffect = axes('Parent', fig, 'Position', [0.62 0.57 0.34 0.33]);
    axInteraction = axes('Parent', fig, 'Position', [0.62 0.14 0.34 0.33]);
    notePosition = [0.61 0.025 0.35 0.055];
end

hold(axMain, 'on');
mainHandles = gobjects(4, 1);
for condition = 1:4
    addSemPatch(axMain, S.time, S.mean(:, condition), ...
        S.sem(:, condition), colors(condition, :), 0.15);
    lineStyle = '-';
    if mod(condition, 2) == 0
        lineStyle = '--';
    end
    mainHandles(condition) = plot(axMain, S.time, S.mean(:, condition), ...
        lineStyle, 'Color', colors(condition, :), 'LineWidth', 2.5);
end
xline(axMain, 0, 'k-', 'HandleVisibility', 'off');
xlabel(axMain, 'Time from stimulus onset (ms)');
ylabel(axMain, 'Normalized response (a.u.)');
if isRotation
    title(axMain, S.mainTitle, 'FontWeight', 'bold', 'FontSize', 14);
else
    title(axMain, S.mainTitle, 'FontWeight', 'bold');
end
legend(axMain, mainHandles, S.conditionLabels, 'Location', 'southeast', ...
    'Box', 'on');
formatAxes(axMain);

hold(axEffect, 'on');
effectHandles = gobjects(2, 1);
for condition = 1:2
    color = colors(1 + 2 * (condition - 1), :);
    addSemPatch(axEffect, S.time, S.effectMean(:, condition), ...
        S.effectSem(:, condition), color, 0.16);
    effectHandles(condition) = plot(axEffect, S.time, ...
        S.effectMean(:, condition), '-', 'Color', color, 'LineWidth', 2.4);
end
xline(axEffect, 0, 'k-', 'HandleVisibility', 'off');
yline(axEffect, 0, 'k:', 'HandleVisibility', 'off');
ylabel(axEffect, S.effectLabel);
title(axEffect, S.effectTitle, 'FontWeight', 'bold');
legend(axEffect, effectHandles, {'Best color','Worst color'}, ...
    'Location', 'northwest', 'Box', 'off');
formatAxes(axEffect);

hold(axInteraction, 'on');
addSemPatch(axInteraction, S.time, S.interactionMean, ...
    S.interactionSem, [0.18 0.18 0.18], 0.20);
plot(axInteraction, S.time, S.interactionMean, '-', ...
    'Color', [0.15 0.15 0.15], 'LineWidth', 2.5);
xline(axInteraction, 0, 'k-', 'HandleVisibility', 'off');
yline(axInteraction, 0, 'k:', 'HandleVisibility', 'off');
if any(S.significantBin)
    yLimit = finiteLimits(S.interactionMean, S.interactionSem);
    yMark = yLimit(1) + 0.04 * diff(yLimit);
    plot(axInteraction, S.time(S.significantBin), ...
        repmat(yMark, nnz(S.significantBin), 1), 'o', ...
        'MarkerSize', 4.5, 'MarkerFaceColor', [0.83 0.20 0.14], ...
        'MarkerEdgeColor', 'none');
end
xlabel(axInteraction, 'Time from stimulus onset (ms)');
ylabel(axInteraction, 'Interaction I');
title(axInteraction, sprintf(['Interaction I, q<0.05 bins: %d\n' ...
    '100-400 ms: mean %.3f, p=%.4g'], ...
    nnz(S.significantBin), S.windowMean, S.windowP), ...
    'FontWeight', 'bold', 'FontSize', 11.5);
formatAxes(axInteraction);

annotation(fig, 'textbox', notePosition, ...
    'String', sprintf(['Shading = SEM across sites. Window test: ' ...
    'two-sided signrank, N=%d.'], S.nSites), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 10.5, 'Color', [0.34 0.35 0.36]);
end

function fig = makeOverlay(position, rotation, visibility)
red = [0.82 0.20 0.14];
green = [0.08 0.58 0.30];
fig = figure('Color', 'w', 'Position', [90 90 1050 700], ...
    'Visible', visibility, 'Name', 'Position and rotation interaction', ...
    'NumberTitle', 'off');
ax = axes('Parent', fig, 'Position', [0.11 0.16 0.84 0.72]);
hold(ax, 'on');
addSemPatch(ax, position.time, position.interactionMean, ...
    position.interactionSem, red, 0.17);
addSemPatch(ax, rotation.time, rotation.interactionMean, ...
    rotation.interactionSem, green, 0.17);
hPosition = plot(ax, position.time, position.interactionMean, '-', ...
    'Color', red, 'LineWidth', 2.8);
hRotation = plot(ax, rotation.time, rotation.interactionMean, '-', ...
    'Color', green, 'LineWidth', 2.8);
xline(ax, 0, 'k-', 'HandleVisibility', 'off');
yline(ax, 0, 'k:', 'HandleVisibility', 'off');
xlabel(ax, 'Time from stimulus onset (ms)');
ylabel(ax, 'Color x attention interaction I');
title(ax, {'IT color preference interaction', ...
    'Positional versus rotational attention'}, ...
    'FontSize', 20, 'FontWeight', 'bold');
legend(ax, [hPosition hRotation], ...
    {sprintf('Positional, N=%d: 100-400 ms mean %.3f, p=%.4g', ...
    position.nSites, position.windowMean, position.windowP), ...
    sprintf('Rotational, N=%d: 100-400 ms mean %.3f, p=%.4g', ...
    rotation.nSites, rotation.windowMean, rotation.windowP)}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', 12.5);
formatAxes(ax);
annotation(fig, 'textbox', [0.10 0.035 0.86 0.06], ...
    'String', ['Lines show (best-color attention effect) minus ' ...
    '(worst-color attention effect); shading = SEM across sites. ' ...
    'The two analyses use the same early paired color selection and ' ...
    'response normalization, but not necessarily the same sites.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11.5, 'Color', [0.31 0.33 0.34]);
end

function addSemPatch(ax, time, average, sem, color, alpha)
time = time(:);
average = average(:);
sem = sem(:);
valid = isfinite(time) & isfinite(average) & isfinite(sem);
if nnz(valid) < 3
    return;
end
t = time(valid);
lower = average(valid) - sem(valid);
upper = average(valid) + sem(valid);
patch(ax, [t; flipud(t)], [lower; flipud(upper)], color, ...
    'FaceAlpha', alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function limits = finiteLimits(average, sem)
values = [average(:) - sem(:); average(:) + sem(:)];
values = values(isfinite(values));
if isempty(values)
    limits = [-1 1];
else
    limits = [min(values) max(values)];
end
if diff(limits) <= 0
    limits = limits + [-0.5 0.5];
end
end

function formatAxes(ax)
grid(ax, 'on');
ax.GridAlpha = 0.14;
ax.Box = 'off';
ax.LineWidth = 1.05;
ax.FontSize = 11.5;
end

function saveFigure(fig, pngFile, pdfFile, paperSize)
set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 paperSize], ...
    'PaperSize', paperSize);
print(fig, pngFile, '-dpng', '-r220');
print(fig, pdfFile, '-dpdf', '-painters');
end
