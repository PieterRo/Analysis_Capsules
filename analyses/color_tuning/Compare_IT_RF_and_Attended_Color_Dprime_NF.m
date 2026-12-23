function OUT = Compare_IT_RF_and_Attended_Color_Dprime_NF(varargin)
%COMPARE_IT_RF_AND_ATTENDED_COLOR_DPRIME_NF Match early and late IT color d'.
p = inputParser;
p.addParameter('EarlySiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('LateSiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
earlyPath = char(opt.EarlySiteTable);
if isempty(earlyPath)
    earlyPath = fullfile(cfg.resultsDir, 'Capsule_RF_color_dprime_early', ...
        'Capsule_RF_color_dprime_early_sites_NF.csv');
end
latePath = char(opt.LateSiteTable);
if isempty(latePath)
    latePath = fullfile(cfg.resultsDir, 'IT_attended_color_dprime_NF_no_overlap', ...
        'IT_attended_color_condition_dprime_sites_NF.csv');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, ...
        'IT_RF_vs_attended_color_dprime_NF');
end
assert(isfile(earlyPath) && isfile(latePath), ...
    'Missing early or overlap-excluded late site table.');
early = readtable(earlyPath);
late = readtable(latePath);
assert(all(ismember({'Monkey','Area','SiteGlobal', ...
    'YellowMinusPurpleDprime'}, early.Properties.VariableNames)) && ...
    all(ismember({'Monkey','SiteGlobal', ...
    'YellowTargetMinusPurpleTargetDprime'}, ...
    late.Properties.VariableNames)), 'Unexpected color site table schema.');
early = early(strcmp(string(early.Area), 'IT'), :);
late = late(:, {'Monkey', 'SiteGlobal', ...
    'YellowTargetMinusPurpleTargetDprime', 'NMatchedConfigurations'});
assertUniqueSites(early);
assertUniqueSites(late);
sites = innerjoin(early, late, 'Keys', {'Monkey', 'SiteGlobal'});
sites = sites(isfinite(sites.YellowMinusPurpleDprime) & ...
    isfinite(sites.YellowTargetMinusPurpleTargetDprime), :);
assert(height(sites) > 0, 'No sites have both color measures.');

monkeys = {'Nilson', 'Figaro'};
summary = table();
for i = 1:numel(monkeys)
    use = strcmp(string(sites.Monkey), monkeys{i});
    x = double(sites.YellowMinusPurpleDprime(use));
    y = double(sites.YellowTargetMinusPurpleTargetDprime(use));
    n = numel(x);
    assert(n >= 4 && std(x) > 0 && std(y) > 0, ...
        'Too few varying matched sites for %s.', monkeys{i});
    [r, pPearson] = corr(x, y, 'Type', 'Pearson');
    [rho, pSpearman] = corr(x, y, 'Type', 'Spearman');
    z = atanh(r);
    zCI = z + [-1 1] * 1.95996398454005 / sqrt(n - 3);
    leaveOneOut = nan(n, 1);
    for k = 1:n
        keep = true(n, 1);
        keep(k) = false;
        leaveOneOut(k) = corr(x(keep), y(keep), 'Type', 'Pearson');
    end
    row = table(string(monkeys{i}), n, r, pPearson, ...
        tanh(zCI(1)), tanh(zCI(2)), rho, pSpearman, ...
        min(leaveOneOut), max(leaveOneOut), ...
        'VariableNames', {'Monkey','NSites','PearsonR','PearsonP', ...
        'PearsonCI_low','PearsonCI_high','SpearmanRho','SpearmanP', ...
        'LeaveOneOutR_min','LeaveOneOutR_max'});
    summary = [summary; row]; %#ok<AGROW>
    fprintf(['%s: N=%d, Pearson r=%.3f (95%% CI %.3f to %.3f), ' ...
        'p=%.4g; Spearman rho=%.3f, p=%.4g; ' ...
        'leave-one-out r=%.3f to %.3f.\n'], ...
        monkeys{i}, n, r, row.PearsonCI_low, row.PearsonCI_high, ...
        pPearson, rho, pSpearman, ...
        row.LeaveOneOutR_min, row.LeaveOneOutR_max);
end

OUT = struct();
OUT.siteTable = sites;
OUT.summary = summary;
OUT.earlySource = earlyPath;
OUT.lateSource = latePath;
OUT.selection = ['All matched eligible IT sites with a defined RF and ' ...
    'finite early and late d-primes; no significance selection.'];
OUT.earlyDefinition = ['Yellow minus purple d-prime for capsule color ' ...
    'at the RF, 40-240 ms; overlapping color-swap pairs excluded.'];
OUT.lateDefinition = ['Yellow-target minus purple-target d-prime, ' ...
    '300-500 ms; site-quartets with a mapped RF center in the ' ...
    'capsule overlap excluded.'];
OUT.caveat = ['The late contrast also changes overlap color and may ' ...
    'retain local sensory-color information; this correlation alone ' ...
    'does not isolate an attentional color template.'];
OUT.lateSignificance = ['The saved late p-value is not used or carried ' ...
    'forward; all matched sites enter this correlation.'];

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
save(fullfile(outputDir, 'IT_RF_vs_attended_color_dprime_NF.mat'), ...
    'OUT', '-v7.3');
writetable(sites, fullfile(outputDir, ...
    'IT_RF_vs_attended_color_dprime_sites_NF.csv'));
writetable(summary, fullfile(outputDir, ...
    'IT_RF_vs_attended_color_dprime_summary_NF.csv'));
ensureCalibri();
fig = makeFigure(sites, summary, monkeys);
print(fig, fullfile(outputDir, ...
    'IT_RF_vs_attended_color_dprime_NF.svg'), '-dsvg');
print(fig, fullfile(outputDir, ...
    'IT_RF_vs_attended_color_dprime_NF.png'), '-dpng', '-r180');
close(fig);
fig = makeSupplementFigure(sites, summary, monkeys);
print(fig, fullfile(outputDir, ...
    'IT_RF_vs_attended_color_supp_panel_NF.svg'), '-dsvg');
print(fig, fullfile(outputDir, ...
    'IT_RF_vs_attended_color_supp_panel_NF.png'), '-dpng', '-r240');
close(fig);
end

function assertUniqueSites(T)
key = string(T.Monkey) + ':' + string(T.SiteGlobal);
assert(numel(unique(key)) == height(T), ...
    'A monkey/site appears more than once in an input table.');
end

function fig = makeFigure(sites, summary, monkeys)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1000 460]);
colors = [0.10 0.38 0.76; 0.83 0.36 0.17];
for i = 1:numel(monkeys)
    ax = subplot(1, 2, i, 'Parent', fig);
    use = strcmp(string(sites.Monkey), monkeys{i});
    x = double(sites.YellowMinusPurpleDprime(use));
    y = double(sites.YellowTargetMinusPurpleTargetDprime(use));
    hold(ax, 'on');
    scatter(ax, x, y, 25, colors(i, :), 'filled', ...
        'MarkerFaceAlpha', 0.72, 'MarkerEdgeColor', 'none');
    xLimits = paddedLimits([x; 0]);
    yLimits = paddedLimits([y; 0]);
    xlim(ax, xLimits);
    ylim(ax, yLimits);
    xline(ax, 0, ':', 'Color', [0.55 0.55 0.55]);
    yline(ax, 0, ':', 'Color', [0.55 0.55 0.55]);
    coefficients = polyfit(x, y, 1);
    plot(ax, xLimits, polyval(coefficients, xLimits), ...
        'Color', [0.14 0.14 0.14], 'LineWidth', 1.5);
    title(ax, sprintf('%s | N=%d | r=%.2f, p=%.3g', ...
        monkeys{i}, summary.NSites(i), ...
        summary.PearsonR(i), summary.PearsonP(i)), ...
        'FontWeight', 'normal');
    xlabel(ax, 'Early color at RF: yellow - purple d''');
    if i == 1
        ylabel(ax, 'Late attended color: yellow - purple d''');
    end
    set(ax, 'FontName', 'Arial', 'FontSize', 11, ...
        'TickDir', 'out', 'Box', 'off');
end
end

function limits = paddedLimits(values)
low = min(values);
high = max(values);
padding = 0.07 * (high - low);
limits = [low - padding high + padding];
end

function fig = makeSupplementFigure(sites, summary, monkeys)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 420 730]);
colors = [0.10 0.38 0.76; 0.83 0.36 0.17];
limits = [-0.5 0.5];
for i = 1:numel(monkeys)
    ax = axes('Parent', fig, ...
        'Position', [0.24, 0.57 - (i-1)*0.46, 0.61, 0.34]);
    use = strcmp(string(sites.Monkey), monkeys{i});
    x = double(sites.YellowMinusPurpleDprime(use));
    y = double(sites.YellowTargetMinusPurpleTargetDprime(use));
    xDisplay = max(limits(1), min(limits(2), x));
    yDisplay = max(limits(1), min(limits(2), y));
    outside = x ~= xDisplay | y ~= yDisplay;
    hold(ax, 'on');
    plot(ax, limits, [0 0], ':', 'Color', [0.70 0.70 0.70]);
    plot(ax, [0 0], limits, ':', 'Color', [0.70 0.70 0.70]);
    coefficients = polyfit(x, y, 1);
    plot(ax, limits, polyval(coefficients, limits), ...
        'Color', [0.24 0.24 0.24], 'LineWidth', 1.4);
    scatter(ax, xDisplay(~outside), yDisplay(~outside), 25, ...
        colors(i, :), 'filled', 'MarkerFaceAlpha', 0.80, ...
        'MarkerEdgeColor', 'none');
    scatter(ax, xDisplay(outside), yDisplay(outside), 31, ...
        colors(i, :), 'filled', 'Marker', 'd', ...
        'MarkerEdgeColor', [0.12 0.12 0.12], 'LineWidth', 0.6);
    xlim(ax, limits);
    ylim(ax, limits);
    axis(ax, 'square');
    set(ax, 'FontName', 'Calibri', 'FontSize', 12, ...
        'XTick', [-0.5 0 0.5], 'YTick', [-0.5 0 0.5], ...
        'TickDir', 'out', 'Box', 'off');
    title(ax, sprintf('%s   N=%d   r=%.2f, p=%.3g', ...
        monkeys{i}, summary.NSites(i), ...
        summary.PearsonR(i), summary.PearsonP(i)), ...
        'FontName', 'Calibri', 'FontSize', 15, 'FontWeight', 'normal');
    xlabel(ax, 'Color at RF (early), d''', ...
        'FontName', 'Calibri', 'FontSize', 12);
    ylabel(ax, 'Attended color (late), d''', ...
        'FontName', 'Calibri', 'FontSize', 12);
end
annotation(fig, 'textbox', [0.13 0.01 0.76 0.035], ...
    'String', 'Diamonds: out-of-range values placed at the nearest edge', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontName', 'Calibri', 'FontSize', 10);
end

function ensureCalibri()
fontFile = fullfile(filesep, 'Applications', 'Microsoft Word.app', ...
    'Contents', 'Resources', 'DFonts', 'Calibri.ttf');
if isfile(fontFile)
    font = java.awt.Font.createFont(java.awt.Font.TRUETYPE_FONT, ...
        java.io.File(fontFile));
    java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment().registerFont(font);
end
assert(any(strcmpi(listfonts, 'Calibri')), ...
    'Calibri is needed to render the supplementary scatter panels.');
end
