function fig = Plot_Figaro_IT_Attended_Color_Histogram(varargin)
%PLOT_FIGARO_IT_ATTENDED_COLOR_HISTOGRAM Late yellow-minus-purple effects.
% Uses the paired, day-baseline-corrected Figaro IT time-course results.

p = inputParser;
p.addParameter('ResultFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
resultFile = char(opt.ResultFile);
if isempty(resultFile)
    resultFile = fullfile(cfg.resultsDir, ...
        'Figaro_IT_attended_color_global', ...
        'Figaro_IT_attended_color_timecourses.mat');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fileparts(resultFile);
end
assert(isfile(resultFile), 'Missing Figaro IT result: %s', resultFile);
saved = load(resultFile, 'OUT');
S = saved.OUT;
effect = double(S.lateEffectSD(:));
pValue = double(S.pLate(:));
assert(numel(effect) == numel(S.siteIndexGlobal) && ...
    numel(effect) == numel(pValue) && all(isfinite(effect)) && ...
    all(isfinite(pValue)), 'Invalid late Figaro IT site effects.');

significantYellow = pValue < 0.05 & effect > 0;
significantPurple = pValue < 0.05 & effect < 0;
other = ~(significantYellow | significantPurple);
binWidth = 0.05;
limit = ceil(max(abs(effect)) / binWidth) * binWidth + binWidth / 2;
edges = -limit:binWidth:limit;
centers = edges(1:end-1) + binWidth / 2;
counts = [histcounts(effect(other), edges)' ...
    histcounts(effect(significantYellow), edges)' ...
    histcounts(effect(significantPurple), edges)'];
assert(sum(counts(:)) == numel(effect), ...
    'At least one Figaro IT site lies outside the histogram edges.');

fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 860 570]);
bars = bar(centers, counts, 1, 'stacked', 'EdgeColor', 'none');
set(gca, 'Position', [0.12 0.19 0.82 0.68]);
bars(1).FaceColor = [0.78 0.78 0.78];
bars(2).FaceColor = [0.69 0.54 0];
bars(3).FaceColor = [0.45 0.22 0.66];
hold on;
xline(0, 'k-', 'LineWidth', 1);
xlim([-limit limit]);
xlabel('Yellow T minus purple T (spontaneous SD)');
ylabel('IT sites');
title(sprintf('Figaro IT | 300-500 ms | N=%d', numel(effect)));
legend(bars, {sprintf('Not significant (N=%d)', nnz(other)), ...
    sprintf('Yellow T greater (N=%d)', nnz(significantYellow)), ...
    sprintf('Purple T greater (N=%d)', nnz(significantPurple))}, ...
    'Location', 'northeast');
annotation(fig, 'textbox', [0.1 0.005 0.8 0.06], ...
    'String', ['Uncorrected p<0.05; paired by configuration and day. ' ...
    'The overlap changes color between conditions.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 9, 'Color', [0.35 0.35 0.35]);

if opt.SaveOutputs
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    print(fig, fullfile(outputDir, ...
        'Figaro_IT_attended_color_histogram.png'), '-dpng', '-r180');
    print(fig, fullfile(outputDir, ...
        'Figaro_IT_attended_color_histogram.svg'), '-dsvg');
end
fprintf('Figaro IT histogram: %d sites, %d yellow, %d purple significant.\n', ...
    numel(effect), nnz(significantYellow), nnz(significantPurple));
end
