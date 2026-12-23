function OUT = Plot_IT_dominant_color_tuning_individual_N(varargin)
%PLOT_IT_DOMINANT_COLOR_TUNING_INDIVIDUAL_N Plot every selected IT site.

p = inputParser;
p.addParameter('NumSites', inf, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
sourceFile = fullfile(cfg.resultsDir, ...
    'IT_dominant_color_tuning_preferred_vs_nonpreferred_timecourse_N.mat');
assert(isfile(sourceFile), 'Missing %s.', sourceFile);
S = load(sourceFile, 'OUT');
D = S.OUT;

includedLocal = find(D.included);
pValue = double(D.selectedP(includedLocal));
[pValue, order] = sort(pValue, 'ascend');
nPlot = min(opt.NumSites, numel(order));
order = order(1:nPlot);
pValue = pValue(1:nPlot);
site = double(D.includedSites(order));
preferred = double(D.preferredBySite(order, :));
nonpreferred = double(D.nonpreferredBySite(order, :));
isDirection = logical(D.directionWins(includedLocal(order)));
timeMs = double(D.timeMs(:));

allResponse = [preferred(:); nonpreferred(:)];
yLimit = [min(allResponse(isfinite(allResponse))) ...
    max(allResponse(isfinite(allResponse)))];
padding = max(0.08, 0.06 * diff(yLimit));
yLimit = yLimit + [-padding padding];

stem = 'IT_dominant_color_tuning_individual_all_N';
pdfFile = fullfile(cfg.resultsDir, [stem '.pdf']);
resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
sitesPerPage = 24;
nPages = ceil(nPlot / sitesPerPage);
pngFiles = cell(nPages, 1);
pdfPageFiles = cell(nPages, 1);
visibility = 'off';
if opt.Visible
    visibility = 'on';
end

for page = 1:nPages
    firstSite = (page - 1) * sitesPerPage + 1;
    lastSite = min(nPlot, page * sitesPerPage);
    pageSites = firstSite:lastSite;
    nRowsThisPage = ceil(numel(pageSites) / 4);

    fig = figure('Color', 'w', 'Position', [40 40 1500 1900], ...
        'Visible', visibility);
    layout = tiledlayout(fig, 6, 4, 'TileSpacing', 'compact', ...
        'Padding', 'compact');
    preferredColor = [0.84 0.23 0.12];
    nonpreferredColor = [0.24 0.47 0.72];

    for localPanel = 1:numel(pageSites)
        k = pageSites(localPanel);
        ax = nexttile(layout);
        hold(ax, 'on');
        patch(ax, [300 500 500 300], ...
            [yLimit(1) yLimit(1) yLimit(2) yLimit(2)], ...
            [0.99 0.94 0.78], 'EdgeColor', 'none', ...
            'FaceAlpha', 0.45, 'HandleVisibility', 'off');
        hPreferred = plot(ax, timeMs, preferred(k, :), '-', ...
            'Color', preferredColor, 'LineWidth', 1.7);
        hNonpreferred = plot(ax, timeMs, nonpreferred(k, :), '-', ...
            'Color', nonpreferredColor, 'LineWidth', 1.7);
        plot(ax, [0 0], yLimit, '-', 'Color', [0.30 0.30 0.30], ...
            'LineWidth', 0.8, 'HandleVisibility', 'off');
        set(ax, 'XLim', [timeMs(1) timeMs(end)], 'YLim', yLimit, ...
            'FontSize', 9, 'LineWidth', 0.8, 'Box', 'off', ...
            'TickDir', 'out');
        grid(ax, 'on');
        ax.GridAlpha = 0.12;
        if isDirection(k)
            typeLabel = 'rot';
        else
            typeLabel = 'pos';
        end
        title(ax, sprintf('IT %d (%s)', site(k), typeLabel), ...
            'FontSize', 10, 'FontWeight', 'bold');
        text(ax, 0.98, 0.97, formatP(pValue(k)), 'Units', 'normalized', ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
            'FontSize', 9, 'FontWeight', 'bold', ...
            'Color', [0.20 0.20 0.20]);
        panelRow = ceil(localPanel / 4);
        if panelRow == nRowsThisPage
            xlabel(ax, 'Time (ms)');
        else
            ax.XTickLabel = [];
        end
        if mod(localPanel - 1, 4) == 0
            ylabel(ax, 'Response (spont. SD)');
        else
            ax.YTickLabel = [];
        end
    end
    for emptyPanel = (numel(pageSites) + 1):sitesPerPage
        axis(nexttile(layout), 'off');
    end

    title(layout, sprintf(['IT color-configuration sites: preferred versus ' ...
        'nonpreferred | page %d/%d'], page, nPages), ...
        'FontSize', 18, 'FontWeight', 'bold');
    xlabel(layout, ['Sites ranked by the smaller rotational or positional ' ...
        'p-value; rot = rotational, pos = positional']);
    lgd = legend([hPreferred hNonpreferred], ...
        {'Preferred configuration','Nonpreferred configuration'}, ...
        'Orientation', 'horizontal', 'Box', 'off');
    lgd.Layout.Tile = 'south';

    pngFiles{page} = fullfile(cfg.resultsDir, ...
        sprintf('%s_page%d.png', stem, page));
    pdfPageFiles{page} = fullfile(cfg.resultsDir, ...
        sprintf('%s_page%d.pdf', stem, page));
    if opt.SaveOutputs
        set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 14 18], ...
            'PaperSize', [14 18]);
        print(fig, pngFiles{page}, '-dpng', '-r180');
        print(fig, pdfPageFiles{page}, '-dpdf', '-painters');
        fprintf('Saved page %d/%d: %s\n', page, nPages, pngFiles{page});
    end
    if ~opt.Visible
        close(fig);
    end
end

OUT = struct();
OUT.sourceFile = sourceFile;
OUT.nSites = nPlot;
OUT.nPages = nPages;
OUT.sitesPerPage = sitesPerPage;
OUT.siteIndexGlobal = site;
OUT.pValue = pValue;
OUT.isDirection = isDirection;
OUT.preferred = preferred;
OUT.nonpreferred = nonpreferred;
OUT.timeMs = timeMs;
OUT.commonYLimit = yLimit;
OUT.figureFiles = pngFiles;
OUT.pdfPageFiles = pdfPageFiles;
OUT.figurePdf = pdfFile;
OUT.resultFile = resultFile;
if opt.SaveOutputs
    save(resultFile, 'OUT', '-v7.3');
    fprintf('Saved %s\n', resultFile);
end
end

function label = formatP(pValue)
if pValue <= eps
    label = 'p<2.2e-16';
elseif pValue < 1e-4
    label = sprintf('p=%.1e', pValue);
else
    label = sprintf('p=%.4f', pValue);
end
end
