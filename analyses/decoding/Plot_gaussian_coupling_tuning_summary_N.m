function OUT = Plot_gaussian_coupling_tuning_summary_N(varargin)
%PLOT_GAUSSIAN_COUPLING_TUNING_SUMMARY_N Combine coupling/tuning matrices.

p = inputParser;
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
if itSelection == "functional"
    suffix = '_ITfunctional_N';
else
    suffix = '_N';
end
attentionData = load(fullfile(cfg.repoRoot, 'results', ...
    ['Population_coupling_attention_V1_V4' suffix '.mat']), 'OUT');
colorData = load(fullfile(cfg.repoRoot, 'results', ...
    ['Trial_noise_and_gaussian_color_partial_coupling' suffix '.mat']), 'OUT');
A = attentionData.OUT;
C = colorData.OUT.gaussianColorGivenAttention;

assert(isequal(A.regionNames, colorData.OUT.regionNames), ...
    'Attention and color analyses use different area orders.');
assert(isequal(size(A.medianCoupling), [2 3 3]) && ...
    isequal(size(A.partialPearsonR), [2 3 3]) && ...
    isequal(size(C.partialPearsonR), [2 3 3]), ...
    'Expected two 3-by-3 matrices for every result type.');

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Position', [70 70 1740 1040], ...
    'Visible', visibility);

left = [0.105 0.405 0.705];
bottom = [0.535 0.145];
width = 0.245;
height = 0.345;
columnTitles = {'Median population coupling', ...
    'Attention tuning | sensory d''', ...
    'Color tuning | attention d'''};
rowTitles = {'PRESTIMULUS', 'STIMULUS'};
rowWindows = {'-200 to 0 ms', '300 to 500 ms'};

for window = 1:2
    for column = 1:3
        ax = axes('Parent', fig, 'Position', ...
            [left(column) bottom(window) width height]);
        if column == 1
            values = squeeze(A.medianCoupling(window, :, :));
            drawMatrix(ax, values, A.regionNames, 'coupling', [], 0.30);
        elseif column == 2
            values = squeeze(A.partialPearsonR(window, :, :));
            q = squeeze(A.partialPearsonQAcross18Tests(window, :, :));
            drawMatrix(ax, values, A.regionNames, 'partial', q, []);
        else
            values = squeeze(C.partialPearsonR(window, :, :));
            q = squeeze(C.partialPearsonQAcross18Tests(window, :, :));
            drawMatrix(ax, values, A.regionNames, 'partial', q, []);
        end

        if window == 1
            title(ax, columnTitles{column}, 'FontSize', 19, ...
                'FontWeight', 'bold');
        end
        if window == 2
            xlabel(ax, 'Summed population area', 'FontSize', 16, ...
                'FontWeight', 'bold');
        end
        if column == 1
            ylabel(ax, 'Focal-site area', 'FontSize', 16, ...
                'FontWeight', 'bold');
        end
    end

    rowLabelBottom = bottom(window) + height / 2 - 0.05;
    annotation(fig, 'textbox', [0.002 rowLabelBottom 0.075 0.10], ...
        'String', sprintf('%s\n%s', rowTitles{window}, rowWindows{window}), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', 'FontSize', 13, ...
        'FontWeight', 'bold', 'Color', [0.18 0.22 0.23]);
end

annotation(fig, 'textbox', [0.08 0.935 0.84 0.045], ...
    'String', sprintf(['Nilson: Gaussian population coupling and ' ...
    'functional tuning; IT %s inclusion'], itSelection), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 24, 'FontWeight', 'bold', ...
    'Color', [0.12 0.16 0.17]);

attentionN = squeeze(A.nSites(1, :, 1));
colorN = squeeze(C.nSites(1, :, 1));
drawLegend(fig, attentionN, colorN);

pngFile = fullfile(cfg.repoRoot, 'results', ...
    ['Gaussian_population_coupling_tuning_summary' suffix '.png']);
pdfFile = fullfile(cfg.repoRoot, 'results', ...
    ['Gaussian_population_coupling_tuning_summary' suffix '.pdf']);
set(fig, 'PaperUnits', 'inches', 'PaperSize', [17.4 10.4], ...
    'PaperPosition', [0 0 17.4 10.4]);
print(fig, pngFile, '-dpng', '-r300');
print(fig, pdfFile, '-dpdf', '-painters');

OUT = struct();
OUT.figure = fig;
OUT.ITSelection = char(itSelection);
OUT.pngFile = pngFile;
OUT.pdfFile = pdfFile;
OUT.attentionN = attentionN;
OUT.colorN = colorN;
fprintf('Saved %s\n', pngFile);
fprintf('Saved %s\n', pdfFile);
end

function drawMatrix(ax, values, names, kind, qValues, couplingMaximum)
hold(ax, 'on');
positiveColor = [0.84 0.34 0.16];
negativeColor = [0.22 0.45 0.72];
neutralColor = [0.88 0.89 0.89];
tealDark = [0.10 0.42 0.43];
tealLight = [0.93 0.95 0.95];

for source = 1:3
    for population = 1:3
        value = values(source, population);
        significant = false;
        if strcmp(kind, 'coupling')
            fraction = min(1, max(0, value / couplingMaximum));
            face = (1 - fraction) * tealLight + fraction * tealDark;
        else
            significant = isfinite(qValues(source, population)) && ...
                qValues(source, population) < 0.05;
            if significant && value >= 0
                face = positiveColor;
            elseif significant
                face = negativeColor;
            else
                face = neutralColor;
            end
        end

        rectangle(ax, 'Position', [population - 0.48, source - 0.48, ...
            0.96, 0.96], 'FaceColor', face, 'EdgeColor', 'w', ...
            'LineWidth', 3);
        label = sprintf('%.2f', value);
        if significant
            label = [label '*'];
        end
        textColor = [0.10 0.15 0.16];
        if mean(face) < 0.56
            textColor = 'w';
        end
        text(ax, population, source, label, ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'FontSize', 25, ...
            'FontWeight', 'bold', 'Color', textColor);
    end
end

set(ax, 'XLim', [0.5 3.5], 'YLim', [0.5 3.5], 'YDir', 'reverse', ...
    'XTick', 1:3, 'YTick', 1:3, 'XTickLabel', names, ...
    'YTickLabel', names, 'FontSize', 17, 'FontWeight', 'bold', ...
    'TickLength', [0 0], 'Box', 'off', 'Layer', 'top');
axis(ax, 'square');
end

function drawLegend(fig, attentionN, colorN)
ax = axes('Parent', fig, 'Position', [0.07 0.015 0.88 0.075], ...
    'XLim', [0 1], 'YLim', [0 1], 'Visible', 'off');
hold(ax, 'on');

patch(ax, [0.00 0.025 0.025 0.00], [0.64 0.64 0.91 0.91], ...
    [0.20 0.55 0.56], 'EdgeColor', 'none');
text(ax, 0.033, 0.78, 'Median coupling r (darker = stronger)', ...
    'FontSize', 14, 'VerticalAlignment', 'middle');
patch(ax, [0.28 0.305 0.305 0.28], [0.64 0.64 0.91 0.91], ...
    [0.88 0.89 0.89], 'EdgeColor', 'none');
text(ax, 0.313, 0.78, 'Not significant', ...
    'FontSize', 14, 'VerticalAlignment', 'middle');
patch(ax, [0.45 0.475 0.475 0.45], [0.64 0.64 0.91 0.91], ...
    [0.84 0.34 0.16], 'EdgeColor', 'none');
text(ax, 0.483, 0.78, 'Positive partial r, q < 0.05', ...
    'FontSize', 14, 'VerticalAlignment', 'middle');
patch(ax, [0.72 0.745 0.745 0.72], [0.64 0.64 0.91 0.91], ...
    [0.22 0.45 0.72], 'EdgeColor', 'none');
text(ax, 0.753, 0.78, 'Negative partial r, q < 0.05', ...
    'FontSize', 14, 'VerticalAlignment', 'middle');

text(ax, 0, 0.35, ['Rows = focal-site area; columns = summed population ' ...
    'area. * BH-FDR q < 0.05 within each 18-test family.'], ...
    'FontSize', 13.5, 'FontWeight', 'bold', ...
    'VerticalAlignment', 'middle');
text(ax, 0, 0.02, sprintf(['Attention N: V1 %d, V4 %d, IT %d.  ' ...
    'Color N: V1 %d, V4 %d, IT %d.'], ...
    attentionN(1), attentionN(2), attentionN(3), ...
    colorN(1), colorN(2), colorN(3)), ...
    'FontSize', 13.5, 'VerticalAlignment', 'bottom', ...
    'Color', [0.25 0.28 0.29]);
end
