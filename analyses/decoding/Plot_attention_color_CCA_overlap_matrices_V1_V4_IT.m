function OUT = Plot_attention_color_CCA_overlap_matrices_V1_V4_IT(varargin)
%PLOT_ATTENTION_COLOR_CCA_OVERLAP_MATRICES_V1_V4_IT Late decoder overlap.
% Rows identify the decoder area; columns identify its paired CCA area.

p = inputParser;
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) ischar(x) || (isstring(x) && isscalar(x)));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));
assert(ismember(itSelection, ["functional", "visual"]), ...
    'ITSelection must be ''functional'' or ''visual''.');

cfg = config();
areaNames = {'V1','V4','IT'};
pairNames = {{'V1','V4'}, {'V1','IT'}, {'V4','IT'}};
if itSelection == "functional"
    itSuffix = '_ITfunctional';
else
    itSuffix = '';
end
fileNames = { ...
    'Attention_color_decoder_overlap_CCA_V1_V4_stimulusResidual_N.mat', ...
    ['Decoder_overlap_V1_IT_CCA300to500ms' itSuffix '_N.mat'], ...
    ['Decoder_overlap_V4_IT_CCA300to500ms' itSuffix '_N.mat']};
attentionPct = nan(3, 3);
colorPct = nan(3, 3);
attentionP = nan(3, 3);
colorP = nan(3, 3);
attentionNullPct = nan(3, 3);
colorNullPct = nan(3, 3);
pairQuartets = nan(3, 3);
inputFiles = cell(3, 1);

for pairIdx = 1:3
    resultFile = fullfile(cfg.resultsDir, fileNames{pairIdx});
    assert(isfile(resultFile), 'Missing decoder overlap %s.', resultFile);
    saved = load(resultFile, 'OUT');
    result = saved.OUT;
    pair = pairNames{pairIdx};
    assert(isequal(double(result.responseWindow), [300 500]), ...
        'Pair %s-%s uses a different CCA response window.', ...
        pair{1}, pair{2});
    if isfield(result, 'areaPair')
        assert(isequal(result.areaPair, pair), ...
            'Saved decoder overlap has the wrong area pair.');
    end
    inputFiles{pairIdx} = resultFile;
    for side = 1:2
        row = find(strcmp(areaNames, pair{side}));
        column = find(strcmp(areaNames, pair{3-side}));
        region = result.(pair{side});
        assert(region.numComponents >= 10 && ...
            size(region.attentionOverlap, 1) == result.numQuartets, ...
            'Pair %s-%s lacks 10 components or matching quartets.', ...
            pair{1}, pair{2});
        attentionPct(row, column) = ...
            100 * region.medianAttentionOverlap(10);
        colorPct(row, column) = ...
            100 * region.medianColorOverlap(10);
        attentionP(row, column) = region.permutationPAttention(10);
        colorP(row, column) = region.permutationPColor(10);
        attentionNullPct(row, column) = ...
            100 * median(region.nullAttentionMedian(:, 10));
        colorNullPct(row, column) = ...
            100 * median(region.nullColorMedian(:, 10));
        pairQuartets(row, column) = result.numQuartets;
    end
end
assert(all(isnan(diag(attentionPct))) && all(isnan(diag(colorPct))) && ...
    nnz(isfinite(attentionPct)) == 6 && nnz(isfinite(colorPct)) == 6, ...
    'Both matrices must have six populated off-diagonal cells.');

OUT = struct();
OUT.description = ['Late fixed decoder vector overlap with paired CCA ' ...
    'spaces. Each row is a decoder area; each column is a paired CCA area.'];
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.numComponents = 10;
OUT.ITSelection = char(itSelection);
OUT.areas = areaNames;
OUT.attentionOverlapPct = attentionPct;
OUT.colorOverlapPct = colorPct;
OUT.attentionSitePermutationP = attentionP;
OUT.colorSitePermutationP = colorP;
OUT.attentionShuffledMedianPct = attentionNullPct;
OUT.colorShuffledMedianPct = colorNullPct;
OUT.numQuartetsByCell = pairQuartets;
OUT.inputFiles = inputFiles;
OUT.significanceNote = ['Asterisk: observed median overlap exceeds ' ...
    'the site-permutation null at p < 0.05, pointwise and uncorrected.'];
OUT.overlapNote = ['Cell values are the median percent of the effective ' ...
    'quartet-dependent decoder vector inside the first ten paired CCA ' ...
    'dimensions, not the percent of the CCA space explained by a decoder.'];

stem = 'Attention_color_decoder_CCA_overlap_matrices_V1_V4_IT_300to500ms_K10_N';
if itSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.summaryTable = summaryTable(OUT);
fig = makeFigure(OUT);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(OUT.summaryTable, OUT.summaryFile);
    print(fig, OUT.figureFile, '-dpng', '-r200');
    fprintf('Saved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.summaryFile, OUT.figureFile);
end
OUT.figure = fig;
disp(OUT.summaryTable);
end

function T = summaryTable(OUT)
decoderArea = strings(12, 1);
pairedArea = strings(12, 1);
decoder = strings(12, 1);
overlapPct = nan(12, 1);
shuffledMedianPct = nan(12, 1);
sitePermutationP = nan(12, 1);
numQuartets = nan(12, 1);
row = 0;
for decoderIdx = 1:2
    if decoderIdx == 1
        label = "Attention";
        value = OUT.attentionOverlapPct;
        nullValue = OUT.attentionShuffledMedianPct;
        pValue = OUT.attentionSitePermutationP;
    else
        label = "Color";
        value = OUT.colorOverlapPct;
        nullValue = OUT.colorShuffledMedianPct;
        pValue = OUT.colorSitePermutationP;
    end
    for i = 1:3
        for j = 1:3
            if i == j
                continue;
            end
            row = row + 1;
            decoderArea(row) = string(OUT.areas{i});
            pairedArea(row) = string(OUT.areas{j});
            decoder(row) = label;
            overlapPct(row) = value(i, j);
            shuffledMedianPct(row) = nullValue(i, j);
            sitePermutationP(row) = pValue(i, j);
            numQuartets(row) = OUT.numQuartetsByCell(i, j);
        end
    end
end
assert(row == 12, 'Expected 12 off-diagonal decoder entries.');
T = table(decoderArea, pairedArea, decoder, overlapPct, ...
    shuffledMedianPct, sitePermutationP, numQuartets, ...
    'VariableNames', {'DecoderArea','PairedCCAArea','Decoder', ...
    'OverlapPct','ShuffledMedianPct','SitePermutationP','NumQuartets'});
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [80 80 1350 660], ...
    'Visible', 'off');
maxPct = 25;
fraction = linspace(0, 1, 256)';
yellow = [1.00 0.88 0.20];
red = [0.78 0.10 0.12];
map = (1 - fraction) * yellow + fraction * red;
axAttention = axes(fig, 'Position', [0.09 0.20 0.36 0.67]);
plotMatrix(axAttention, OUT.attentionOverlapPct, ...
    OUT.attentionSitePermutationP, OUT.areas, map, maxPct);
title(axAttention, 'Attention decoder', 'FontWeight', 'bold', ...
    'FontSize', 17);
axColor = axes(fig, 'Position', [0.52 0.20 0.36 0.67]);
plotMatrix(axColor, OUT.colorOverlapPct, ...
    OUT.colorSitePermutationP, OUT.areas, map, maxPct);
title(axColor, 'Color decoder', 'FontWeight', 'bold', ...
    'FontSize', 17);
cb = colorbar(axColor);
cb.Position = [0.91 0.24 0.025 0.56];
cb.Ticks = 0:5:maxPct;
cb.Label.String = 'Overlap (%) if significant';
cb.Label.FontSize = 14;
cb.FontSize = 14;
axColor.Position = [0.52 0.20 0.36 0.67];
sgtitle(['Nilson fixed decoder alignment with paired CCA spaces, ' ...
    sprintf('300-500 ms; first 10 dimensions; IT %s inclusion', ...
    OUT.ITSelection)], 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.17 0.04 0.68 0.05], ...
    'String', ['Rows: decoder area   Columns: paired CCA area   ' ...
    'Grey: not significant   * above site shuffle (p < 0.05, uncorrected)'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 12, 'Color', [0.30 0.30 0.30]);
end

function plotMatrix(ax, values, pValues, areaNames, map, maxPct)
significant = isfinite(values) & pValues < 0.05;
imagesc(ax, values);
colormap(ax, map);
caxis(ax, [0 maxPct]);
set(ax, 'Color', 'w', 'YDir', 'reverse', 'FontSize', 22, ...
    'XTick', 1:3, 'YTick', 1:3, 'XTickLabel', areaNames, ...
    'YTickLabel', areaNames, 'TickLength', [0 0]);
axis(ax, 'image');
xlim(ax, [0.5 3.5]);
ylim(ax, [0.5 3.5]);
hold(ax, 'on');
for row = 1:3
    for column = 1:3
        if row == column
            faceColor = [1 1 1];
        elseif ~significant(row, column)
            faceColor = [0.82 0.84 0.85];
        else
            continue;
        end
        rectangle(ax, 'Position', [column-0.5 row-0.5 1 1], ...
            'FaceColor', faceColor, 'EdgeColor', 'none');
    end
end
for edge = 0.5:1:3.5
    line(ax, [edge edge], [0.5 3.5], ...
        'Color', [0.77 0.79 0.81], 'LineWidth', 0.9);
    line(ax, [0.5 3.5], [edge edge], ...
        'Color', [0.77 0.79 0.81], 'LineWidth', 0.9);
end
for row = 1:3
    for column = 1:3
        if row == column
            continue;
        end
        if significant(row, column)
            fraction = min(max(values(row, column) / maxPct, 0), 1);
            mapRow = min(256, max(1, 1 + floor(255 * fraction)));
            rgb = map(mapRow, :);
            luminance = rgb * [0.2126; 0.7152; 0.0722];
            if luminance > 0.54
                textColor = [0.10 0.13 0.16];
            else
                textColor = [1 1 1];
            end
        else
            textColor = [0.10 0.13 0.16];
        end
        text(ax, column, row, sprintf('%.1f%%', values(row, column)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', ...
            'middle', 'FontSize', 32, 'FontWeight', 'bold', ...
            'Color', textColor);
        if significant(row, column)
            text(ax, column + 0.34, row - 0.30, '*', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', ...
                'middle', 'FontSize', 24, 'FontWeight', 'bold', ...
                'Color', textColor);
        end
    end
end
box(ax, 'off');
end
