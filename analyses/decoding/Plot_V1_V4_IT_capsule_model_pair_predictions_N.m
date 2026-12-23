function OUT = Plot_V1_V4_IT_capsule_model_pair_predictions_N(varargin)
%PLOT_V1_V4_IT_CAPSULE_MODEL_PAIR_PREDICTIONS_N Plot all area pairings.
%
% Compares held-out observed and latent-model-predicted noise correlations
% for all within- and between-area site pairs. Within-area diagonals and
% redundant lower triangles are excluded.

p = inputParser;
p.addParameter('ResultFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
if strlength(string(opt.ResultFile)) == 0
    resultFile = fullfile(cfg.resultsDir, ...
        'V1_V4_IT_capsule_latent_noise_model_300to500ms_N.mat');
else
    resultFile = char(opt.ResultFile);
end
assert(isfile(resultFile), 'Missing model result %s.', resultFile);

saved = load(resultFile, 'OUT');
model = saved.OUT;
required = {'areaNames','areaIndex','observedCorrelation', ...
    'predictedCorrelation','selectedModelName'};
for fieldIndex = 1:numel(required)
    assert(isfield(model, required{fieldIndex}), ...
        'Result lacks field %s.', required{fieldIndex});
end
if isfield(model, 'crossValidationLabel')
    crossValidationLabel = model.crossValidationLabel;
else
    crossValidationLabel = 'trial-held-out';
end
if isfield(model, 'siteSelectionLabel')
    siteSelectionLabel = model.siteSelectionLabel;
else
    siteSelectionLabel = 'all functional';
end

pairs = [1 1; 2 2; 3 3; 1 2; 1 3; 2 3];
pairNames = {'V1-V1','V4-V4','IT-IT','V1-V4','V1-IT','V4-IT'};
nPairs = size(pairs, 1);
pointColor = [0.12 0.43 0.70];
identityColor = [0.75 0.18 0.12];
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [60 60 1550 930]);

rows = cell(nPairs, 1);
for pairIndex = 1:nPairs
    firstArea = pairs(pairIndex, 1);
    secondArea = pairs(pairIndex, 2);
    firstSites = model.areaIndex{firstArea};
    secondSites = model.areaIndex{secondArea};
    observedBlock = model.observedCorrelation(firstSites, secondSites);
    predictedBlock = model.predictedCorrelation(firstSites, secondSites);
    if firstArea == secondArea
        use = triu(true(size(observedBlock)), 1);
    else
        use = true(size(observedBlock));
    end
    observed = observedBlock(use);
    predicted = predictedBlock(use);
    valid = isfinite(observed) & isfinite(predicted);
    observed = observed(valid);
    predicted = predicted(valid);
    predictionR = corr(observed, predicted, 'Type', 'Pearson');
    observedMean = fisherMean(observed);
    predictedMean = fisherMean(predicted);

    ax = subplot(2, 3, pairIndex);
    hold(ax, 'on');
    scatterHandle = scatter(ax, observed, predicted, 8, pointColor, ...
        'filled', 'MarkerEdgeColor', 'none');
    scatterHandle.MarkerFaceAlpha = 0.18;
    limits = sharedLimits(observed, predicted);
    plot(ax, limits, limits, '-', 'Color', identityColor, 'LineWidth', 1.6);
    xlim(ax, limits);
    ylim(ax, limits);
    axis(ax, 'square');
    xlabel(ax, 'Observed held-out r');
    ylabel(ax, 'Model-predicted r');
    title(ax, pairNames{pairIndex}, 'FontWeight', 'bold');
    text(ax, 0.04, 0.96, sprintf(['pair r = %.3f\n' ...
        'mean: %.3f observed, %.3f predicted\nN = %d pairs'], ...
        predictionR, observedMean, predictedMean, numel(observed)), ...
        'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'FontSize', 10, 'BackgroundColor', 'w', 'Margin', 3);
    styleAxes(ax);

    rows{pairIndex} = table(string(pairNames{pairIndex}), ...
        numel(observed), observedMean, predictedMean, predictionR, ...
        'VariableNames', {'AreaPair','NPairs','ObservedMeanR', ...
        'PredictedMeanR','PairPredictionR'});
end

sgtitle(fig, {['Held-out site-pair noise correlations: observed versus ' ...
    'latent-model prediction'], ...
    sprintf('300-500 ms; %s; %s sites; model: %s', ...
    crossValidationLabel, siteSelectionLabel, model.selectedModelName)}, ...
    'FontSize', 15, 'FontWeight', 'bold');

OUT = struct();
OUT.description = ['Held-out observed versus model-predicted noise ' ...
    'correlations for all six within- and between-area combinations.'];
OUT.sourceFile = resultFile;
OUT.selectedModelName = model.selectedModelName;
OUT.crossValidationLabel = crossValidationLabel;
OUT.siteSelectionLabel = siteSelectionLabel;
OUT.summary = vertcat(rows{:});
if strcmp(crossValidationLabel, 'quartet-held-out')
    stem = ['V1_V4_IT_capsule_latent_noise_model_all_pair_predictions_' ...
        'quartetHeldOut_N'];
else
    stem = 'V1_V4_IT_capsule_latent_noise_model_all_pair_predictions_N';
end
if strcmp(siteSelectionLabel, 'attention-significant')
    stem = [stem(1:end-2) '_attentionSignificant_N'];
end
OUT.figureFilePNG = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figureFilePDF = fullfile(cfg.resultsDir, [stem '.pdf']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '.csv']);
if opt.SaveOutputs
    print(fig, OUT.figureFilePNG, '-dpng', '-r220');
    print(fig, OUT.figureFilePDF, '-dpdf', '-bestfit');
    writetable(OUT.summary, OUT.summaryFile);
    fprintf('Saved %s\nSaved %s\nSaved %s\n', OUT.figureFilePNG, ...
        OUT.figureFilePDF, OUT.summaryFile);
end
if opt.Visible
    OUT.figure = fig;
else
    close(fig);
end
disp(OUT.summary);
end

function limits = sharedLimits(observed, predicted)
minimum = min([observed; predicted]);
maximum = max([observed; predicted]);
span = max(maximum - minimum, 0.1);
padding = 0.04 * span;
limits = [minimum - padding, maximum + padding];
end

function value = fisherMean(r)
limit = 1 - 1e-12;
value = tanh(mean(atanh(min(limit, max(-limit, r)))));
end

function styleAxes(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 11, 'LineWidth', 1, ...
    'Box', 'off', 'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.12;
end
