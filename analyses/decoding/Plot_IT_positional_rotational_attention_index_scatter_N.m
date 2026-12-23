function OUT = Plot_IT_positional_rotational_attention_index_scatter_N(varargin)
%PLOT_IT_POSITIONAL_ROTATIONAL_ATTENTION_INDEX_SCATTER_N Compare IT effects.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('IndexClip', 2, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
positionFile = fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_IT_N_3bin_timeIdx3.mat');
rotationFile = fullfile(cfg.resultsDir, ...
    'IT_rotational_attention_index_histogram_300to500ms_N.mat');
assert(isfile(positionFile), 'Missing %s.', positionFile);
assert(isfile(rotationFile), 'Missing %s.', rotationFile);

positionData = load(positionFile, 'OUT');
rotationData = load(rotationFile, 'OUT');
P = positionData.OUT;
R = rotationData.OUT;

nSites = numel(R.globalSites);
assert(nSites == 256 && numel(P.index) == nSites && ...
    numel(P.pValueTD) == nSites, ...
    'Position and rotation outputs do not contain the same 256 IT sites.');
assert(all(double(R.globalSites(:)) == (769:1024)'), ...
    'Unexpected IT site order in the rotation output.');

positionIndex = double(P.index(:));
rotationIndex = double(R.attentionIndex(:));
positionP = double(P.pValueTD(:));
rotationP = double(R.rotationPValue(:));

hasPosition = logical(P.validSite(:)) & isfinite(positionIndex) & ...
    isfinite(positionP);
hasRotation = logical(R.included(:)) & isfinite(rotationIndex) & ...
    isfinite(rotationP);
included = hasPosition & hasRotation;

positionSignificant = included & positionP < opt.Alpha;
rotationSignificant = included & rotationP < opt.Alpha;
neither = included & ~positionSignificant & ~rotationSignificant;
positionOnly = positionSignificant & ~rotationSignificant;
rotationOnly = rotationSignificant & ~positionSignificant;
both = positionSignificant & rotationSignificant;

xRaw = positionIndex(included);
yRaw = rotationIndex(included);

correlation = corrcoef(xRaw, yRaw, 'Rows', 'complete');
[~, correlationP] = corrcoef(xRaw, yRaw, 'Rows', 'complete');
pearsonR = correlation(1, 2);
pearsonP = correlationP(1, 2);

fprintf('IT positional-versus-rotational attention-index scatter\n');
fprintf('  Rotation-selected responsive sites: %d / %d.\n', ...
    nnz(hasRotation), nSites);
fprintf('  With a valid positional index: %d / %d rotation-selected.\n', ...
    nnz(included), nnz(hasRotation));
fprintf(['  Categories: neither %d, position only %d, rotation only %d, ' ...
    'both %d.\n'], nnz(neither), nnz(positionOnly), ...
    nnz(rotationOnly), nnz(both));
fprintf('  Pearson r = %.4f, p = %.4g, N = %d.\n', ...
    pearsonR, pearsonP, nnz(included));
fprintf('  Display-clipped: x %d, y %d.\n', ...
    nnz(abs(xRaw) > opt.IndexClip), nnz(abs(yRaw) > opt.IndexClip));

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = makeFigure(positionIndex, rotationIndex, included, neither, ...
    positionOnly, rotationOnly, both, pearsonR, pearsonP, opt, visibility);

stem = 'IT_positional_vs_rotational_attention_index_scatter_300to500ms_N';
OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.globalSites = double(R.globalSites(:));
OUT.positionIndex = positionIndex;
OUT.rotationIndex = rotationIndex;
OUT.positionPValue = positionP;
OUT.rotationPValue = rotationP;
OUT.hasPosition = hasPosition;
OUT.hasRotation = hasRotation;
OUT.included = included;
OUT.neitherSignificant = neither;
OUT.positionOnlySignificant = positionOnly;
OUT.rotationOnlySignificant = rotationOnly;
OUT.bothSignificant = both;
OUT.pearsonR = pearsonR;
OUT.pearsonP = pearsonP;
OUT.options = opt;
OUT.positionDefinition = ['(target - distractor) / abs(mean(target, ' ...
    'distractor)), color balanced and based on RF-center assignment.'];
OUT.rotationDefinition = ['(preferred - opposite) / abs(mean(preferred, ' ...
    'opposite)), using configurations within +/-30 degrees of the fitted ' ...
    'target-direction axis and its opposite.'];
OUT.selectionDefinition = ['Same early-responsive rotation population as ' ...
    'the separate green histogram, restricted to sites with a valid ' ...
    'RF-based positional attention index.'];
OUT.displayDefinition = sprintf(['Indices outside +/-%g are clipped only ' ...
    'for plotting; correlations use the unclipped values.'], opt.IndexClip);
OUT.sourceFiles = {positionFile, rotationFile};
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

if opt.SaveOutputs
    save(OUT.resultFile, 'OUT');
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 8.5 8.0], ...
        'PaperSize', [8.5 8.0]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\n', OUT.resultFile, ...
        OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
end

function fig = makeFigure(positionIndex, rotationIndex, included, neither, ...
        positionOnly, rotationOnly, both, pearsonR, pearsonP, opt, visibility)
red = [0.82 0.20 0.14];
green = [0.08 0.58 0.30];
gray = [0.67 0.69 0.69];
black = [0.10 0.11 0.11];

x = max(min(positionIndex, opt.IndexClip), -opt.IndexClip);
y = max(min(rotationIndex, opt.IndexClip), -opt.IndexClip);

fig = figure('Color', 'w', 'Position', [90 40 900 850], ...
    'Visible', visibility, 'Name', ...
    'IT positional versus rotational attention index', 'NumberTitle', 'off');
ax = axes('Parent', fig, 'Position', [0.15 0.17 0.78 0.72]);
hold(ax, 'on');

hNeither = drawGroup(ax, x(neither), y(neither), gray, 48);
hPosition = drawGroup(ax, x(positionOnly), y(positionOnly), red, 58);
hRotation = drawGroup(ax, x(rotationOnly), y(rotationOnly), green, 58);
hBoth = drawGroup(ax, x(both), y(both), black, 68);
xline(ax, 0, ':', 'Color', [0.43 0.45 0.46], 'LineWidth', 1.3, ...
    'HandleVisibility', 'off');
yline(ax, 0, ':', 'Color', [0.43 0.45 0.46], 'LineWidth', 1.3, ...
    'HandleVisibility', 'off');

xlabel(ax, 'Positional attention index (T - D)', ...
    'Color', red, 'FontSize', 17, 'FontWeight', 'bold');
ylabel(ax, 'Rotational attention index (preferred - opposite)', ...
    'Color', green, 'FontSize', 17, 'FontWeight', 'bold');
title(ax, {sprintf('IT attention effects, 300-500 ms (N=%d sites)', ...
    nnz(included)), sprintf('Pearson r = %.2f, p = %.3g', ...
    pearsonR, pearsonP)}, 'FontSize', 19, 'FontWeight', 'bold');

legend(ax, [hNeither hPosition hRotation hBoth], ...
    {sprintf('Neither significant (N=%d)', nnz(neither)), ...
    sprintf('Position only (N=%d)', nnz(positionOnly)), ...
    sprintf('Rotation only (N=%d)', nnz(rotationOnly)), ...
    sprintf('Both effects (N=%d)', nnz(both))}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', 12.5);

axis(ax, 'square');
xlim(ax, [-opt.IndexClip opt.IndexClip]);
ylim(ax, [-opt.IndexClip opt.IndexClip]);
xticks(ax, -opt.IndexClip:0.5:opt.IndexClip);
yticks(ax, -opt.IndexClip:0.5:opt.IndexClip);
ax.XColor = red;
ax.YColor = green;
ax.FontSize = 13;
ax.LineWidth = 1.25;
ax.Box = 'off';
grid(ax, 'on');
ax.GridAlpha = 0.13;

annotation(fig, 'textbox', [0.09 0.035 0.84 0.075], ...
    'String', sprintf(['Colors indicate uncorrected p < %.2f. Indices ' ...
    'are clipped at +/-%.0f for display only; r uses the raw values. ' ...
    'Only early-responsive sites with both valid measures are shown.'], ...
    opt.Alpha, opt.IndexClip), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11.5, 'Color', [0.29 0.31 0.32]);
end

function handle = drawGroup(ax, x, y, color, markerSize)
handle = scatter(ax, x, y, markerSize, 'o', 'MarkerFaceColor', color, ...
    'MarkerEdgeColor', 'w', 'LineWidth', 0.7, ...
    'MarkerFaceAlpha', 0.86, 'MarkerEdgeAlpha', 0.90);
end
