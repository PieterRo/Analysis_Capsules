function OUT = Plot_Nilson_IT_Color_Activity_By_Quartet(varargin)
%PLOT_NILSON_IT_COLOR_ACTIVITY_BY_QUARTET Paired responses for true quartets.
% Each quartet contributes the equal-weight mean of its one or two usable
% matched stimulus comparisons from the established site analysis.

p = inputParser;
p.addParameter('SiteGlobal', 910, ...
    @(x) isnumeric(x) && isscalar(x) && x == floor(x));
p.addParameter('ResultFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Compact', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
resultFile = char(opt.ResultFile);
if isempty(resultFile)
    resultFile = fullfile(cfg.resultsDir, ...
        'Nilson_IT_attended_color_global', ...
        sprintf('Nilson_IT_site%d_attended_color_consistency.mat', ...
        opt.SiteGlobal));
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fileparts(resultFile);
end
assert(isfile(resultFile), 'Missing site-consistency result: %s', resultFile);
saved = load(resultFile, 'OUT');
S = saved.OUT;
assert(S.siteGlobal == opt.SiteGlobal && ...
    isequal(S.pairIndex(:), (1:192)') && ...
    isequal(S.stimulusQuartet(:), ceil((1:192)' / 2)), ...
    'The saved pair-to-quartet mapping is unexpected.');

quartet = (1:96)';
nMatchedPairs = zeros(96, 1);
purple = nan(96, 1);
yellow = nan(96, 1);
for q = 1:96
    usePair = S.stimulusQuartet == q & S.paired;
    nMatchedPairs(q) = nnz(usePair);
    if nMatchedPairs(q) > 0
        purple(q) = mean(S.purpleResponseSD(usePair));
        yellow(q) = mean(S.yellowResponseSD(usePair));
    end
end
assert(all(nMatchedPairs >= 1 & nMatchedPairs <= 2) && ...
    sum(nMatchedPairs) == nnz(S.paired) && ...
    all(isfinite(purple) & isfinite(yellow)), ...
    'A stimulus quartet lacks a valid color-condition comparison.');

OUT = struct();
OUT.description = ['Each point is one true stimulus quartet, averaging ' ...
    'its usable matched-pair means equally across pairs.'];
OUT.siteGlobal = opt.SiteGlobal;
OUT.windowMs = S.windowMs;
OUT.quartet = quartet;
OUT.nMatchedPairs = nMatchedPairs;
OUT.attendPurpleResponseSD = purple;
OUT.attendYellowResponseSD = yellow;
OUT.yellowMinusPurpleSD = yellow - purple;
OUT.nYellowGreater = nnz(yellow > purple);
OUT.nPurpleGreater = nnz(purple > yellow);
OUT.conditionCaveat = S.conditionCaveat;

if opt.Compact
    figurePosition = [100 100 470 620];
    axesPosition = [0.24 0.20 0.54 0.66];
    xPurple = 1;
    xYellow = 1.24;
    xLimits = [0.72 1.52];
    markerSize = 42;
else
    figurePosition = [100 100 850 750];
    axesPosition = [0.18 0.17 0.70 0.70];
    xPurple = 1;
    xYellow = 2;
    xLimits = [0.65 2.35];
    markerSize = 23;
end
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', figurePosition);
ax = axes('Parent', fig, 'Position', axesPosition);
hold(ax, 'on');
yline(ax, 0, ':', 'Color', [0.55 0.55 0.55]);
for q = 1:96
    if nMatchedPairs(q) == 2
        lineStyle = '-';
    else
        lineStyle = '--';
    end
    plot(ax, [xPurple xYellow], [purple(q) yellow(q)], ...
        'Color', [0.72 0.72 0.72], 'LineStyle', lineStyle, ...
        'LineWidth', 0.8);
end
purpleDot = scatter(ax, xPurple * ones(96, 1), purple, markerSize, ...
    [0.45 0.22 0.66], 'filled');
yellowDot = scatter(ax, xYellow * ones(96, 1), yellow, markerSize, ...
    [0.69 0.54 0], 'filled');
xlim(ax, xLimits);
ylim(ax, [min([purple; yellow]) - 0.3, max([purple; yellow]) + 0.3]);
if opt.Compact
    set(ax, 'XTick', [xPurple xYellow], ...
        'XTickLabel', {'Purple', 'Yellow'});
    xlabel(ax, 'Attended color');
    ylabel(ax, 'Response (spontaneous SD)');
    title(ax, {sprintf('Nilson IT site %d', opt.SiteGlobal), ...
        sprintf('%d/%d quartets favor yellow', OUT.nYellowGreater, ...
        numel(quartet))});
    annotation(fig, 'textbox', [0.07 0.025 0.86 0.11], ...
        'String', sprintf(['300-500 ms; %d two-pair, %d one-pair ' ...
        'quartets (dashed).\nOverlap color differs between conditions.'], ...
        nnz(nMatchedPairs == 2), nnz(nMatchedPairs == 1)), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'FontSize', 8, 'Color', [0.35 0.35 0.35]);
else
    set(ax, 'XTick', [xPurple xYellow], ...
        'XTickLabel', {'Attention to purple', 'Attention to yellow'});
    ylabel(ax, 'Response relative to spontaneous (SD)');
    title(ax, sprintf('Nilson IT site %d | %d/%d quartets favor yellow', ...
        opt.SiteGlobal, OUT.nYellowGreater, numel(quartet)));
    legend(ax, [purpleDot yellowDot], ...
        {'Attention to purple', 'Attention to yellow'}, ...
        'Location', 'northwest');
    annotation(fig, 'textbox', [0.08 0.005 0.84 0.08], ...
        'String', sprintf(['300-500 ms; %d quartets contribute two matched ' ...
        'pairs, %d contribute one (dashed). ' ...
        'The overlap changes color between conditions.'], ...
        nnz(nMatchedPairs == 2), nnz(nMatchedPairs == 1)), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'FontSize', 9, 'Color', [0.35 0.35 0.35]);
end

if opt.SaveOutputs
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    baseName = sprintf('Nilson_IT_site%d_color_activity_by_quartet', ...
        opt.SiteGlobal);
    if opt.Compact
        baseName = [baseName '_compact'];
    end
    save(fullfile(outputDir, [baseName '.mat']), 'OUT');
    T = table(quartet, nMatchedPairs, purple, yellow, yellow - purple, ...
        'VariableNames', {'quartet', 'nMatchedPairs', ...
        'attendPurpleResponseSD', 'attendYellowResponseSD', ...
        'yellowMinusPurpleSD'});
    writetable(T, fullfile(outputDir, [baseName '.csv']));
    print(fig, fullfile(outputDir, [baseName '.png']), '-dpng', '-r180');
    print(fig, fullfile(outputDir, [baseName '.svg']), '-dsvg');
end
close(fig);
fprintf('Nilson IT site %d: %d/96 true quartets favor yellow; %d have two pairs.\n', ...
    opt.SiteGlobal, OUT.nYellowGreater, nnz(nMatchedPairs == 2));
end
