function OUT = Plot_IT_proximity_latent_model_comparison_N(varargin)
%PLOT_IT_PROXIMITY_LATENT_MODEL_COMPARISON_N Show nested IT model results.

p = inputParser;
p.addParameter('ResultFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
if strlength(string(opt.ResultFile)) == 0
    resultFile = fullfile(cfg.resultsDir, ...
        ['V1_V4_IT_capsule_latent_noise_model_300to500ms_' ...
        'ITrotationProximity_quartetHeldOut_N.mat']);
else
    resultFile = char(opt.ResultFile);
end
assert(isfile(resultFile), 'Missing result %s.', resultFile);
saved = load(resultFile, 'OUT');
model = saved.OUT;
value = double(model.heldOutLogLikelihoodPerSite);
name = string(model.modelNames(:));
if isfield(model, 'siteSelectionLabel')
    siteSelectionLabel = model.siteSelectionLabel;
else
    siteSelectionLabel = 'all functional';
end

expected = ["private","common","commonAlignment","commonProximity", ...
    "commonAlignmentProximity","commonLocal", ...
    "commonAlignmentLocal","commonProximityLocal", ...
    "commonAlignmentProximityLocal"];
[present, index] = ismember(expected, name);
assert(all(present), 'The saved result lacks one or more nested models.');
value = value(:, index);

meanValue = mean(value, 1);
semValue = std(value, 0, 1) / sqrt(size(value, 1));
baseline = [2 2 2 6 6 6];
variant = [3 4 5 7 8 9];
increment = value(:, variant) - value(:, baseline);
incrementMean = mean(increment, 1);
incrementSEM = std(increment, 0, 1) / sqrt(size(increment, 1));

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [80 80 1500 610]);

ax = subplot(1, 2, 1);
hold(ax, 'on');
color = [0.20 0.48 0.66; 0.20 0.48 0.66; 0.34 0.63 0.40; ...
    0.86 0.48 0.10; 0.54 0.35 0.68; 0.20 0.48 0.66; ...
    0.34 0.63 0.40; 0.86 0.48 0.10; 0.54 0.35 0.68];
for modelIndex = 1:numel(expected)
    bar(ax, modelIndex, meanValue(modelIndex), 0.72, ...
        'FaceColor', color(modelIndex, :), 'EdgeColor', 'none');
end
errorbar(ax, 1:numel(expected), meanValue, semValue, 'k.', ...
    'LineWidth', 1.2, 'CapSize', 8);
set(ax, 'XTick', 1:numel(expected), 'XTickLabel', ...
    {'Private','Common','+ rotation','+ proximity','+ both', ...
    'Common + local','+ rotation','+ proximity','+ both'}, ...
    'XTickLabelRotation', 30);
ylabel(ax, 'Held-out log likelihood per site');
title(ax, 'A  Complete nested-model comparison');
styleAxes(ax);

ax = subplot(1, 2, 2);
hold(ax, 'on');
x = 1:3;
width = 0.32;
noLocal = 1:3;
withLocal = 4:6;
bar(ax, x - width / 2, incrementMean(noLocal), width, ...
    'FaceColor', [0.55 0.69 0.77], 'EdgeColor', 'none');
bar(ax, x + width / 2, incrementMean(withLocal), width, ...
    'FaceColor', [0.84 0.32 0.16], 'EdgeColor', 'none');
errorbar(ax, x - width / 2, incrementMean(noLocal), ...
    incrementSEM(noLocal), 'k.', 'LineWidth', 1.2, 'CapSize', 8);
errorbar(ax, x + width / 2, incrementMean(withLocal), ...
    incrementSEM(withLocal), 'k.', 'LineWidth', 1.2, 'CapSize', 8);
for fold = 1:size(increment, 1)
    scatter(ax, x - width / 2, increment(fold, noLocal), 28, ...
        [0.23 0.43 0.54], 'filled');
    scatter(ax, x + width / 2, increment(fold, withLocal), 28, ...
        [0.60 0.18 0.08], 'filled');
end
yline(ax, 0, 'k-', 'LineWidth', 1);
set(ax, 'XTick', x, 'XTickLabel', ...
    {'Rotation','Proximity','Rotation + proximity'});
ylabel(ax, 'Change in held-out LL/site');
title(ax, 'B  Added value beyond the matching baseline');
legend(ax, {'Without local factors','With local factors'}, ...
    'Location', 'southwest', 'Box', 'off');
styleAxes(ax);

sgtitle(fig, {['Does IT rotational or RF-proximity structure improve ' ...
    'the latent-noise model?'], ...
    sprintf(['Four-fold quartet-held-out evaluation, 300-500 ms; ' ...
    '%s sites'], siteSelectionLabel)}, ...
    'FontSize', 15, 'FontWeight', 'bold');

OUT = struct();
OUT.sourceFile = resultFile;
OUT.modelNames = expected;
OUT.meanHeldOutLogLikelihoodPerSite = meanValue;
OUT.semHeldOutLogLikelihoodPerSite = semValue;
OUT.incrementNames = ["Rotation","Proximity","Both", ...
    "RotationLocal","ProximityLocal","BothLocal"];
OUT.incrementByFold = increment;
OUT.incrementMean = incrementMean;
OUT.incrementSEM = incrementSEM;
if strcmp(siteSelectionLabel, 'attention-significant')
    stem = ['IT_proximity_latent_model_quartetHeldOut_comparison_' ...
        'attentionSignificant_N'];
else
    stem = 'IT_proximity_latent_model_quartetHeldOut_comparison_N';
end
OUT.figureFilePNG = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figureFilePDF = fullfile(cfg.resultsDir, [stem '.pdf']);
if opt.SaveOutputs
    print(fig, OUT.figureFilePNG, '-dpng', '-r220');
    print(fig, OUT.figureFilePDF, '-dpdf', '-bestfit');
    fprintf('Saved %s\nSaved %s\n', OUT.figureFilePNG, OUT.figureFilePDF);
end
if opt.Visible
    OUT.figure = fig;
else
    close(fig);
end
end

function styleAxes(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 11, 'LineWidth', 1, ...
    'Box', 'off', 'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.12;
end
