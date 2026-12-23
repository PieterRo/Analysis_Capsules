function fig = Plot_Nilson_IT_Attended_Color_Activity_Histograms(varargin)
%PLOT_NILSON_IT_ATTENDED_COLOR_ACTIVITY_HISTOGRAMS Site activity by condition.
% Each observation is one matched stimulus-pair mean from the
% site-consistency analysis; both conditions use the same pairs and edges.

p = inputParser;
p.addParameter('SiteGlobal', 910, ...
    @(x) isnumeric(x) && isscalar(x) && x == floor(x));
p.addParameter('ResultFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
baseName = sprintf('Nilson_IT_site%d_attended_color_consistency', ...
    opt.SiteGlobal);
resultFile = char(opt.ResultFile);
if isempty(resultFile)
    resultFile = fullfile(cfg.resultsDir, ...
        'Nilson_IT_attended_color_global', [baseName '.mat']);
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fileparts(resultFile);
end
assert(isfile(resultFile), 'Missing site-consistency result: %s', resultFile);
saved = load(resultFile, 'OUT');
S = saved.OUT;
assert(S.siteGlobal == opt.SiteGlobal && ...
    isequal(size(S.yellowResponseSD), size(S.purpleResponseSD)), ...
    'The requested site and saved pair responses do not match.');

paired = isfinite(S.yellowResponseSD) & isfinite(S.purpleResponseSD);
yellow = S.yellowResponseSD(paired);
purple = S.purpleResponseSD(paired);
assert(numel(yellow) == nnz(S.paired), ...
    'The two histograms must use the same matched stimulus pairs.');
binWidth = 0.25;
allResponses = [yellow; purple];
firstEdge = floor(min(allResponses) / binWidth) * binWidth - binWidth / 2;
lastEdge = ceil(max(allResponses) / binWidth) * binWidth + binWidth / 2;
edges = firstEdge:binWidth:lastEdge;
centers = edges(1:end-1) + binWidth / 2;
yellowCounts = histcounts(yellow, edges);
purpleCounts = histcounts(purple, edges);
assert(sum(yellowCounts) == numel(yellow) && ...
    sum(purpleCounts) == numel(purple), ...
    'A response lies outside the common histogram edges.');
yMax = ceil(1.1 * max([yellowCounts purpleCounts]) / 5) * 5;

fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 980 560]);
bars = bar(centers, [yellowCounts(:) purpleCounts(:)], 1, ...
    'grouped', 'EdgeColor', 'none');
bars(1).FaceColor = [0.69 0.54 0];
bars(2).FaceColor = [0.45 0.22 0.66];
xlim([edges(1) edges(end)]);
ylim([0 yMax]);
xlabel('Response relative to spontaneous (SD)');
ylabel('Number of matched pairs');
title(sprintf('Nilson IT site %d | 300-500 ms | N=%d matched pairs', ...
    S.siteGlobal, numel(yellow)));
legend(bars, {'Attention to yellow', 'Attention to purple'}, ...
    'Location', 'northeast');
set(gca, 'Position', [0.11 0.19 0.83 0.68]);

annotation(fig, 'textbox', [0.08 0.005 0.84 0.06], ...
    'String', sprintf(['Nilson IT site %d | 96 stimulus quartets; ' ...
    'each can provide two paired comparisons. Overlap color also differs.'], ...
    S.siteGlobal), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 9, 'Color', [0.35 0.35 0.35]);

if opt.SaveOutputs
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    figureBase = fullfile(outputDir, sprintf( ...
        'Nilson_IT_site%d_attended_color_activity_histograms', ...
        opt.SiteGlobal));
    print(fig, [figureBase '.png'], '-dpng', '-r180');
    print(fig, [figureBase '.svg'], '-dsvg');
end
fprintf('Nilson IT site %d: %d matched stimulus pairs in each activity histogram.\n', ...
    opt.SiteGlobal, numel(yellow));
end
