function OUT = Table_decoder_noise_correlations_300to500ms_V1_V4_IT(varargin)
%TABLE_DECODER_NOISE_CORRELATIONS_300TO500MS_V1_V4_IT Matched-trial r tables.

p = inputParser;
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) ischar(x) || (isstring(x) && isscalar(x)));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));
assert(ismember(itSelection, ["functional", "visual"]), ...
    'ITSelection must be ''functional'' or ''visual''.');

cfg = config();
if itSelection == "functional"
    sourceName = [ ...
        'Attention_color_decoder_noise_matrix_V1_V4_IT_' ...
        'fixedAxes_nearestCurve_ITfunctional_N.mat'];
else
    sourceName = [ ...
        'Attention_color_decoder_noise_matrix_V1_V4_IT_' ...
        'fixedAxes_nearestCurve_N.mat'];
end
sourceFile = fullfile(cfg.resultsDir, sourceName);
assert(isfile(sourceFile), 'Missing six-decoder correlation %s.', sourceFile);
saved = load(sourceFile, 'OUT');
source = saved.OUT;
assert(strcmp(source.attentionScoreSource, 'finalClassScore') && ...
    strcmp(source.colorScoreSource, 'finalClassScore'), ...
    'The mixed correlation source does not use fixed decoder axes.');

sourceNames = fieldnames(source.sourceFiles);
for fileIdx = 1:numel(sourceNames)
    decoderFile = source.sourceFiles.(sourceNames{fileIdx});
    assert(isfile(decoderFile), 'Missing decoder %s.', decoderFile);
    decoderSaved = load(decoderFile, 'OUT');
    assert(isequal(double(decoderSaved.OUT.responseWindow), [300 500]), ...
        'Decoder %s does not use the 300-500 ms window.', decoderFile);
end

areas = {'V1','V4','IT'};
assert(isequal(source.areaNames, areas), 'Unexpected decoder area order.');
nTrials = numel(source.trialIndex);
assert(nTrials == source.nTrials && nTrials > 3, ...
    'The matched trial count is inconsistent.');
attentionResidual = nan(nTrials, 3);
colorResidual = nan(nTrials, 3);
for areaIdx = 1:3
    name = areas{areaIdx};
    attentionResidual(:, areaIdx) = ...
        double(source.residualAttention.(name)(:));
    colorResidual(:, areaIdx) = double(source.residualColor.(name)(:));
end
assert(all(isfinite(attentionResidual(:))) && ...
    all(isfinite(colorResidual(:))), 'Residual scores are not finite.');

[attentionR, attentionP] = corr(attentionResidual, 'Type', 'Pearson');
[colorR, colorP] = corr(colorResidual, 'Type', 'Pearson');
[attentionColorR, attentionColorP] = corr(attentionResidual, colorResidual, ...
    'Type', 'Pearson');
assert(max(abs(attentionColorR(:) - source.pearsonR(:))) < 1e-12, ...
    'Mixed correlations do not reproduce the saved analysis.');
assert(max(abs(attentionColorP(:) - source.pValue(:))) < 1e-12, ...
    'Mixed p-values do not reproduce the saved analysis.');

attentionDisplay = attentionR;
colorDisplay = colorR;
attentionDisplay(triu(true(3))) = NaN;
colorDisplay(triu(true(3))) = NaN;

OUT = struct();
OUT.description = ['Pearson trial-residual correlations of final 300-500 ms ' ...
    'decoders on the same trials shared by all six decoders.'];
OUT.monkey = source.monkey;
OUT.responseWindow = [300 500];
OUT.areas = areas;
OUT.nTrials = nTrials;
OUT.nStimuli = source.nStimuli;
OUT.nQuartets = source.nQuartets;
OUT.trialIndex = source.trialIndex;
OUT.sourceFile = sourceFile;
OUT.ITSelection = char(itSelection);
OUT.scoreSource = 'finalClassScore';
OUT.residualization = source.residualization;
OUT.signConvention = source.signConvention;
OUT.crossValidationNote = ['The decoder models were cross-validated when ' ...
    'selected, but these trial scores use their final full-data weights.'];
OUT.attentionR = attentionR;
OUT.colorR = colorR;
OUT.attentionColorR = attentionColorR;
OUT.attentionP = attentionP;
OUT.colorP = colorP;
OUT.attentionColorP = attentionColorP;
OUT.significanceNote = ['Warm cells: two-sided Pearson p < 0.05, ' ...
    'uncorrected. Grey cells: p >= 0.05. Warm hue shows absolute r; ' ...
    'printed values retain their sign.'];
OUT.attentionTable = matrixTable(attentionDisplay, areas);
OUT.colorTable = matrixTable(colorDisplay, areas);
OUT.attentionByColorTable = matrixTable(attentionColorR, areas);

stem = 'Decoder_noise_correlation_V1_V4_IT_300to500ms_commonSix_N';
if itSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.attentionFile = fullfile(cfg.resultsDir, [stem '_attention.csv']);
OUT.colorFile = fullfile(cfg.resultsDir, [stem '_color.csv']);
OUT.attentionByColorFile = fullfile(cfg.resultsDir, ...
    [stem '_attention_by_color.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '_matrices.png']);
fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, attentionDisplay, colorDisplay);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT');
    writetable(OUT.attentionTable, OUT.attentionFile);
    writetable(OUT.colorTable, OUT.colorFile);
    writetable(OUT.attentionByColorTable, OUT.attentionByColorFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r200');
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end
fprintf('Matched trials: %d; stimuli: %d; quartets: %d.\n', ...
    nTrials, OUT.nStimuli, OUT.nQuartets);
disp('Attention rows and columns:');
disp(OUT.attentionTable);
disp('Color rows and columns:');
disp(OUT.colorTable);
disp('Attention rows, color columns:');
disp(OUT.attentionByColorTable);
end

function T = matrixTable(values, areas)
T = table(string(areas(:)), values(:, 1), values(:, 2), ...
    values(:, 3), 'VariableNames', {'Area','V1','V4','IT'});
end

function fig = makeFigure(OUT, attentionDisplay, colorDisplay)
fig = figure('Color', 'w', 'Position', [60 60 1690 590], ...
    'Visible', 'off');
maxAbsR = 0.55;
fraction = linspace(0, 1, 256)';
yellow = [1.00 0.88 0.20];
red = [0.78 0.10 0.12];
map = (1 - fraction) * yellow + fraction * red;

axAttention = axes(fig, 'Position', [0.045 0.17 0.27 0.72]);
plotMatrix(axAttention, attentionDisplay, OUT.attentionP, ...
    OUT.areas, map, maxAbsR);
title(axAttention, 'Attention x attention', ...
    'FontWeight', 'bold', 'FontSize', 19);

axColor = axes(fig, 'Position', [0.36 0.17 0.27 0.72]);
plotMatrix(axColor, colorDisplay, OUT.colorP, ...
    OUT.areas, map, maxAbsR);
title(axColor, 'Color x color', ...
    'FontWeight', 'bold', 'FontSize', 19);

axMixed = axes(fig, 'Position', [0.675 0.17 0.27 0.72]);
plotMatrix(axMixed, OUT.attentionColorR, OUT.attentionColorP, ...
    OUT.areas, map, maxAbsR);
title(axMixed, 'Attention rows x color columns', ...
    'FontWeight', 'bold', 'FontSize', 19);
cb = colorbar(axMixed);
cb.Position = [0.96 0.25 0.014 0.56];
cb.Ticks = 0:0.1:0.5;
cb.Label.String = '|Pearson r| if significant';
cb.Label.FontSize = 14;
cb.FontSize = 14;
axMixed.Position = [0.675 0.17 0.27 0.72];

sgtitle(sprintf(['Nilson decoder score correlations, 300-500 ms; ' ...
    'IT %s inclusion; N = %d matched trials'], ...
    OUT.ITSelection, OUT.nTrials), 'FontWeight', 'bold', ...
    'FontSize', 18);
annotation(fig, 'textbox', [0.11 0.02 0.78 0.08], ...
    'String', ['Exact-stimulus trial residuals   Warm: Pearson p < 0.05 ' ...
    '(uncorrected)   Grey: not significant   Blank: duplicate or self-pair'], ...
    'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 13, 'Color', [0.28 0.30 0.32]);
end

function plotMatrix(ax, values, pValues, areas, map, maxAbsR)
imagesc(ax, abs(values));
colormap(ax, map);
caxis(ax, [0 maxAbsR]);
set(ax, 'Color', 'w', 'YDir', 'reverse', 'FontSize', 22, ...
    'XTick', 1:3, 'YTick', 1:3, 'XTickLabel', areas, ...
    'YTickLabel', areas, 'TickLength', [0 0]);
axis(ax, 'image');
xlim(ax, [0.5 3.5]);
ylim(ax, [0.5 3.5]);
hold(ax, 'on');
for row = 1:3
    for column = 1:3
        if ~isfinite(values(row, column))
            faceColor = [1 1 1];
        elseif pValues(row, column) >= 0.05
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
        'Color', [0.77 0.79 0.81], 'LineWidth', 0.8);
    line(ax, [0.5 3.5], [edge edge], ...
        'Color', [0.77 0.79 0.81], 'LineWidth', 0.8);
end
for row = 1:3
    for column = 1:3
        if ~isfinite(values(row, column))
            continue;
        end
        textColor = [0.10 0.13 0.16];
        if pValues(row, column) < 0.05
            mapRow = min(256, max(1, ...
                1 + floor(255 * abs(values(row, column)) / maxAbsR)));
            luminance = map(mapRow, :) * [0.2126; 0.7152; 0.0722];
            if luminance <= 0.54
                textColor = [1 1 1];
            end
        end
        text(ax, column, row, sprintf('%.3f', values(row, column)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', ...
            'middle', 'FontSize', 32, 'FontWeight', 'bold', ...
            'Color', textColor);
    end
end
box(ax, 'off');
end
