function OUT = Plot_color_configuration_elastic_net_summary_V1_V4_IT(varargin)
%PLOT_COLOR_CONFIGURATION_ELASTIC_NET_SUMMARY_V1_V4_IT Compare decoders.
%
% Reuses matched V1, V4, and IT color-configuration decoder results. The IT
% alignment combines purple-to-yellow rotational tuning with local
% nearest-curve color tuning. No decoder is refitted by this function.

p = inputParser;
p.addParameter('Monkey', 'N', @(x) any(strcmpi(string(x), ["N" "F"])));
p.addParameter('ITSites', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "attention"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
monkey = upper(char(opt.Monkey));
itSites = lower(char(opt.ITSites));
assert(monkey == 'F' || strcmp(itSites, 'functional'), ...
    'Attention-matched IT sites are defined for Figaro only.');
monkeyName = 'Nilson';
if monkey == 'F'; monkeyName = 'Figaro'; end

cfg = config();
if monkey == 'F'
    v1v4Name = ['Color_configuration_decoder_elastic_net_CV_V1_V4_' ...
        'quartetCentered_FigaroSNR0p5_minSites1_F.mat'];
else
    v1v4Name = ['Color_configuration_decoder_elastic_net_CV_V1_V4_' ...
        'quartetCentered_minSites20_N.mat'];
end
v1v4File = fullfile(cfg.resultsDir, v1v4Name);
if strcmp(itSites, 'attention')
    itName = 'Color_configuration_decoder_elastic_net_CV_IT_combined_attentionMatched_F.mat';
else
    itName = sprintf( ...
        'Color_configuration_decoder_elastic_net_CV_IT_combined_ITfunctional_%s.mat', monkey);
end
itFile = fullfile(cfg.resultsDir, itName);

v1v4Data = load(v1v4File, 'OUT');
itData = load(itFile, 'OUT');
v1v4 = v1v4Data.OUT;
it = itData.OUT;

assert(v1v4.numFolds == it.numFolds && ...
    v1v4.numRepeats == it.numRepeats, ...
    'V1/V4 and IT results use different cross-validation schemes.');
assert(isequal(double(v1v4.responseWindow), double(it.responseWindow)), ...
    'V1/V4 and IT results use different response windows.');
required = {'selectedMeanAccuracy', 'selectedAccuracySE', 'finalNonzero'};
assert(all(isfield(v1v4.V1, required)) && ...
    all(isfield(v1v4.V4, required)) && all(isfield(it.IT, required)), ...
    'One or more decoder result structures lack summary fields.');

fig = figure('Color', 'w', 'Position', [80 80 1380 800]);
colors = lines(numel(v1v4.alphaGrid));

subplot(2, 2, 1);
plotRegionPaths(v1v4.V1, colors);
title(sprintf('V1: selected alpha %.2g, lambda fraction %.3g', ...
    v1v4.V1.selectedAlpha, v1v4.V1.selectedLambdaFraction));

subplot(2, 2, 2);
plotRegionPaths(v1v4.V4, colors);
title(sprintf('V4: selected alpha %.2g, lambda fraction %.3g', ...
    v1v4.V4.selectedAlpha, v1v4.V4.selectedLambdaFraction));

areaLabels = {'V1', 'V4', 'IT'};
accuracy = 100 * [v1v4.V1.selectedMeanAccuracy, ...
    v1v4.V4.selectedMeanAccuracy, it.IT.selectedMeanAccuracy];
accuracySE = 100 * [v1v4.V1.selectedAccuracySE, ...
    v1v4.V4.selectedAccuracySE, it.IT.selectedAccuracySE];

subplot(2, 2, 3);
bar(accuracy, 'FaceColor', [0.48 0.35 0.62]);
hold on;
errorbar(1:3, accuracy, accuracySE, '.k', 'LineWidth', 1.4);
set(gca, 'XTick', 1:3, 'XTickLabel', areaLabels);
ylabel('Cross-validated accuracy (%)');
ylim([50 100]);
title('One-SE selected models');
formatAxes(gca);

siteCount = [v1v4.V1.finalNonzero, v1v4.V4.finalNonzero, ...
    it.IT.finalNonzero];
subplot(2, 2, 4);
bar(siteCount, 'FaceColor', [0.86 0.68 0.16]);
set(gca, 'XTick', 1:3, 'XTickLabel', areaLabels);
ylabel('Nonzero sites in final fit');
title('Final decoder population');
formatAxes(gca);

selectionLabel = '';
if strcmp(itSites, 'attention'); selectionLabel = ' | attention-matched IT'; end
sgtitle(sprintf(['%s elastic-net color-configuration decoders%s, %g-%g ms: ' ...
    '%dx%d-fold quartet-balanced cross-validation'], ...
    monkeyName, selectionLabel, v1v4.responseWindow(1), v1v4.responseWindow(2), ...
    v1v4.numRepeats, v1v4.numFolds), 'FontWeight', 'bold');

OUT = struct();
OUT.description = ['Summary of V1, V4, and IT elastic-net ' ...
    'color-configuration decoders; no models were refitted.'];
OUT.ITSiteSelection = itSites;
OUT.ITAlignment = ['Training-fold additive model of purple-to-yellow ' ...
    'direction and local nearest-curve color contrast.'];
OUT.sourceFiles = {v1v4File, itFile};
OUT.areaLabels = areaLabels;
OUT.selectedMeanAccuracy = accuracy / 100;
OUT.selectedAccuracySE = accuracySE / 100;
OUT.finalNonzero = siteCount;
OUT.figure = fig;
nameSuffix = monkey;
if strcmp(itSites, 'attention'); nameSuffix = 'attentionMatched_F'; end
OUT.figureFilePNG = fullfile(cfg.resultsDir, ...
    sprintf('Color_configuration_decoder_elastic_net_CV_V1_V4_IT_summary_%s.png', nameSuffix));
OUT.figureFilePDF = fullfile(cfg.resultsDir, ...
    sprintf('Color_configuration_decoder_elastic_net_CV_V1_V4_IT_summary_%s.pdf', nameSuffix));

if opt.SaveOutputs
    print(fig, OUT.figureFilePNG, '-dpng', '-r180');
    set(fig, 'PaperOrientation', 'landscape');
    print(fig, OUT.figureFilePDF, '-dpdf', '-painters', '-fillpage');
    fprintf('Saved %s\n', OUT.figureFilePNG);
    fprintf('Saved %s\n', OUT.figureFilePDF);
end

fprintf('\nColor-configuration elastic-net summary\n');
for areaIdx = 1:numel(areaLabels)
    fprintf('  %s: CV %.2f%% +/- %.2f%%; %d nonzero sites.\n', ...
        areaLabels{areaIdx}, accuracy(areaIdx), accuracySE(areaIdx), ...
        siteCount(areaIdx));
end
fprintf('  IT alignment: rotational direction + nearest-curve color contrast.\n');
end

function plotRegionPaths(R, colors)
for alphaIdx = 1:numel(R.alphaGrid)
    plot(R.meanNonzero(alphaIdx, :), ...
        100 * R.meanAccuracy(alphaIdx, :), '-o', ...
        'Color', colors(alphaIdx, :), 'LineWidth', 1.3, ...
        'MarkerSize', 3, ...
        'DisplayName', sprintf('alpha = %.2g', R.alphaGrid(alphaIdx)));
    hold on;
end
plot(R.selectedMeanNonzero, 100 * R.selectedMeanAccuracy, 'kp', ...
    'MarkerFaceColor', [1 0.82 0.18], 'MarkerSize', 11, ...
    'DisplayName', 'one-SE selection');
chanceLine = yline(50, ':', 'Color', [0.4 0.4 0.4]);
chanceLine.HandleVisibility = 'off';
xlabel('Mean sites with nonzero weight');
ylabel('Cross-validated accuracy (%)');
ylim([50 100]);
legend('Location', 'southeast');
formatAxes(gca);
end

function formatAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 10, ...
    'LineWidth', 1);
grid(ax, 'on');
ax.GridAlpha = 0.15;
end
