function OUT = Overall_interareal_noise_correlation_responsive_N(varargin)
%OVERALL_INTERAREAL_NOISE_CORRELATION_RESPONSIVE_N All responsive site pairs.

p = inputParser;
p.addParameter('NumBootstraps', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 170929, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
sourceFile = fullfile(cfg.repoRoot, 'results', ...
    'Trial_noise_coupling_V1_V4_IT_N.mat');
assert(isfile(sourceFile), 'Missing trial-residual source %s.', sourceFile);
sourceData = load(sourceFile, 'OUT');
N = sourceData.OUT;
assert(isequal(double(N.windowSampled(2, :)), [300 499]), ...
    'Expected exact-stimulus residuals from 300-499 ms.');

areaName = ["V1"; "V4"; "IT"];
areaPosition = N.areaPosition;
areaSites = N.areaSites;
nSites = cellfun(@numel, areaSites)';
assert(isequal(nSites, [190; 137; 111]), ...
    'The established visually responsive site counts have changed.');
residual = double(N.stimulusResidual(:, :, 2));
assert(size(residual, 2) == numel(N.trialIndex) && ...
    all(isfinite(residual(:))), 'Residual trial data are incomplete.');

pairIndex = [1 2; 1 3; 2 3];
pairName = ["V1-V4"; "V1-IT"; "V4-IT"];
nPairs = prod(nSites(pairIndex), 2);
correlation = cell(3, 1);
fisherZ = cell(3, 1);
for pair = 1:3
    area1 = pairIndex(pair, 1);
    area2 = pairIndex(pair, 2);
    x = residual(areaPosition{area1}, :);
    y = residual(areaPosition{area2}, :);
    correlation{pair} = correlationMatrix(x, y);
    assert(all(isfinite(correlation{pair}(:))), ...
        '%s contains a non-finite pair correlation.', pairName(pair));
    fisherZ{pair} = safeAtanh(correlation{pair});
end

observedZ = cellfun(@(z) mean(z(:)), fisherZ);
observedR = tanh(observedZ);
rng(opt.RandomSeed, 'twister');
bootstrapZ = bootstrapAreaMeans(fisherZ, nSites, opt.NumBootstraps);
bootstrapR = tanh(bootstrapZ);
semR = std(bootstrapR, 0, 1)';
ciR = nan(3, 2);
for pair = 1:3
    ciR(pair, :) = percentile(bootstrapR(:, pair), [2.5 97.5]);
end

comparisonIndex = [1 2; 1 3; 2 3];
comparisonName = ["V1-V4 vs V1-IT"; "V1-V4 vs V4-IT"; ...
    "V1-IT vs V4-IT"];
differenceZ = observedZ(comparisonIndex(:, 1)) - ...
    observedZ(comparisonIndex(:, 2));
comparisonP = nan(3, 1);
for comparison = 1:3
    bootstrapDifference = ...
        bootstrapZ(:, comparisonIndex(comparison, 1)) - ...
        bootstrapZ(:, comparisonIndex(comparison, 2));
    comparisonP(comparison) = bootstrapWaldP( ...
        differenceZ(comparison), bootstrapDifference);
end

summary = table(pairName, nSites(pairIndex(:, 1)), ...
    nSites(pairIndex(:, 2)), nPairs, observedR, semR, ...
    ciR(:, 1), ciR(:, 2), 'VariableNames', {'AreaPair', 'NSitesArea1', ...
    'NSitesArea2', 'NSitePairs', 'MeanCorrelation', ...
    'BootstrapSEM', 'CILow', 'CIHigh'});
comparisonSummary = table(comparisonName, differenceZ, comparisonP, ...
    'VariableNames', {'Comparison', 'DifferenceMeanFisherZ', 'PValue'});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.sampledWindow = [300 499];
OUT.nTrials = size(residual, 2);
OUT.visualResponsivenessThreshold = 0.7;
OUT.visualResponsivenessDefinition = ['Established decoder populations: ' ...
    'visual response SNR > 0.7 with valid trial responses. The same ' ...
    'criterion was used in V1, V4, and IT.'];
OUT.areaName = areaName;
OUT.areaSites = areaSites;
OUT.nSites = nSites;
OUT.pairName = pairName;
OUT.correlation = correlation;
OUT.meanCorrelation = observedR;
OUT.bootstrapSEM = semR;
OUT.bootstrapCI = ciR;
OUT.bootstrapMeanFisherZ = bootstrapZ;
OUT.comparisonSummary = comparisonSummary;
OUT.summary = summary;
OUT.sourceFile = sourceFile;
OUT.residualDefinition = ['For each site and trial, subtract the mean ' ...
    '300-500 ms response for that exact stimulus. Every interareal pair ' ...
    'uses all 1581 common trials without RF or capsule masking.'];
OUT.inferenceDefinition = ['Means are calculated in Fisher-z space and ' ...
    'transformed back to r. Each bootstrap independently resamples V1, ' ...
    'V4, and IT sites, preserving shared-area dependence in pairwise ' ...
    'comparisons.'];
OUT.options = opt;

stem = 'Overall_interareal_noise_correlation_responsive_300to500ms_N';
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.comparisonFile = fullfile(cfg.resultsDir, [stem '_comparisons.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
fig = makeFigure(OUT, opt);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    writetable(comparisonSummary, OUT.comparisonFile);
    set(fig, 'PaperUnits', 'inches', ...
        'PaperPosition', [0 0 8.6 6.1], 'PaperSize', [8.6 6.1]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.summaryFile, OUT.comparisonFile, ...
        OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
disp(summary);
disp(comparisonSummary);
end

function r = correlationMatrix(x, y)
x = x - mean(x, 2);
y = y - mean(y, 2);
xNorm = sqrt(sum(x.^2, 2));
yNorm = sqrt(sum(y.^2, 2));
assert(all(xNorm > 0) && all(yNorm > 0), ...
    'A site has zero residual variance.');
r = (x * y') ./ (xNorm * yNorm');
r = min(1, max(-1, r));
end

function bootstrap = bootstrapAreaMeans(fisherZ, nSites, nBootstraps)
bootstrap = nan(nBootstraps, 3);
denominator = [nSites(1) * nSites(2), ...
    nSites(1) * nSites(3), nSites(2) * nSites(3)];
for sample = 1:nBootstraps
    count = cell(3, 1);
    for area = 1:3
        count{area} = accumarray(randi(nSites(area), nSites(area), 1), ...
            1, [nSites(area) 1]);
    end
    bootstrap(sample, 1) = ...
        (count{1}' * fisherZ{1} * count{2}) / denominator(1);
    bootstrap(sample, 2) = ...
        (count{1}' * fisherZ{2} * count{3}) / denominator(2);
    bootstrap(sample, 3) = ...
        (count{2}' * fisherZ{3} * count{3}) / denominator(3);
end
end

function p = bootstrapWaldP(observedDifference, bootstrapDifferences)
standardError = std(bootstrapDifferences, 0, 1);
if standardError == 0
    p = double(observedDifference == 0);
else
    p = erfc(abs(observedDifference / standardError) / sqrt(2));
end
end

function z = safeAtanh(r)
limit = 1 - 1e-12;
z = atanh(min(limit, max(-limit, r)));
z(~isfinite(r)) = NaN;
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [120 70 1050 780]);
ax = axes(fig, 'Position', [0.14 0.17 0.80 0.67]);
hold(ax, 'on');
colors = [0.84 0.25 0.12; 0.93 0.57 0.12; 0.10 0.39 0.70];
bars = bar(ax, 1:3, OUT.meanCorrelation, 0.62, 'FaceColor', 'flat', ...
    'EdgeColor', 'none');
bars.CData = colors;
errorbar(ax, 1:3, OUT.meanCorrelation, OUT.bootstrapSEM, ...
    OUT.bootstrapSEM, 'k', 'LineStyle', 'none', 'LineWidth', 1.3, ...
    'CapSize', 9);
plot(ax, [0.5 3.5], [0 0], ':', 'Color', [0.3 0.3 0.3], ...
    'HandleVisibility', 'off');
labels = cell(3, 1);
for pair = 1:3
    labels{pair} = sprintf('%s | %d x %d | N=%d', ...
        char(OUT.pairName(pair)), OUT.summary.NSitesArea1(pair), ...
        OUT.summary.NSitesArea2(pair), OUT.summary.NSitePairs(pair));
end
set(ax, 'XTick', 1:3, 'XTickLabel', labels, 'Box', 'off', ...
    'TickDir', 'out', 'FontSize', 11.5, 'LineWidth', 1, 'YGrid', 'on', ...
    'GridAlpha', 0.12, 'Layer', 'top', 'XLim', [0.5 3.5]);
ylabel(ax, 'Mean interareal noise correlation, r');
title(ax, 'All visually responsive sites and all common trials');

dataTop = OUT.meanCorrelation + OUT.bootstrapSEM;
yRange = max(dataTop) - min([0; OUT.meanCorrelation - OUT.bootstrapSEM]);
step = max(0.008, 0.11 * yRange);
bracketY = max(dataTop([1 2])) + 0.55 * step;
addPBracket(ax, [1 2], bracketY, OUT.comparisonSummary.PValue(1), ...
    0.18 * step);
bracketY = max(dataTop([2 3])) + 1.55 * step;
addPBracket(ax, [2 3], bracketY, OUT.comparisonSummary.PValue(3), ...
    0.18 * step);
bracketY = max(dataTop([1 3])) + 2.55 * step;
addPBracket(ax, [1 3], bracketY, OUT.comparisonSummary.PValue(2), ...
    0.18 * step);
yMin = min(0, min(OUT.meanCorrelation - OUT.bootstrapSEM)) - step;
yMax = bracketY + 1.25 * step;
ylim(ax, [yMin yMax]);

annotation(fig, 'textbox', [0.03 0.932 0.94 0.05], ...
    'String', ['Nilson overall interareal residual noise correlations, ' ...
    '300-500 ms'], 'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 15, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.04 0.012 0.92 0.052], ...
    'String', ['Visual response SNR > 0.7 in every area. Exact-stimulus ' ...
    'residuals over all 1581 trials; no RF/capsule mask. Error bars: ' ...
    'crossed-site bootstrap SEM. P-values uncorrected.'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 9, 'Color', [0.25 0.25 0.25]);
end

function addPBracket(ax, x, y, p, capHeight)
color = [0.35 0.35 0.35];
fontWeight = 'normal';
if p < 0.05
    color = [0.72 0.08 0.08];
    fontWeight = 'bold';
end
plot(ax, [x(1) x(1) x(2) x(2)], ...
    [y - capHeight y y y - capHeight], '-', 'Color', color, ...
    'LineWidth', 1, 'HandleVisibility', 'off');
text(ax, mean(x), y + 0.12 * capHeight, formatPValue(p), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
    'Color', color, 'FontSize', 9, 'FontWeight', fontWeight);
end

function label = formatPValue(p)
if p < 0.001
    label = 'p<0.001';
else
    label = sprintf('p=%.3f', p);
end
end

function q = percentile(x, requested)
x = sort(double(x(isfinite(x))));
assert(~isempty(x), 'Cannot compute a percentile of an empty vector.');
q = nan(size(requested));
for index = 1:numel(requested)
    position = 1 + (numel(x) - 1) * requested(index) / 100;
    lower = floor(position);
    upper = ceil(position);
    fraction = position - lower;
    q(index) = x(lower) * (1 - fraction) + x(upper) * fraction;
end
end
