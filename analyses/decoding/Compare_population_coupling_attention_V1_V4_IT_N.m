function OUT = Compare_population_coupling_attention_V1_V4_IT_N(varargin)
%COMPARE_POPULATION_COUPLING_ATTENTION_V1_V4_IT_N Site-level Pearson tests.

p = inputParser;
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
if itSelection == "functional"
    couplingName = 'Population_coupling_V1_V4_ITfunctional_N.mat';
    attentionName = 'Attention_dprime_rotational_proximity_ITfunctional_N.mat';
    outputSuffix = '_ITfunctional_N';
else
    couplingName = 'Population_coupling_V1_V4_IT_N.mat';
    attentionName = 'Attention_dprime_rotational_proximity_IT_N.mat';
    outputSuffix = '_N';
end
couplingData = load(fullfile(cfg.repoRoot, 'results', couplingName), 'OUT');
v1Data = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_V1_proof_margin0deg_minSites20_quartetCentered_N.mat'), ...
    'OUT');
v4Data = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_V4_fullFisher_minSites20_quartetCentered_N.mat'), ...
    'OUT');
itData = load(fullfile(cfg.repoRoot, 'results', attentionName), 'OUT');
C = couplingData.OUT;
I = itData.OUT;
assert(isequal(C.areaSites{3}(:), I.globalSites(:)), ...
    'IT coupling and attention site order must match.');

attention = nan(numel(C.globalSites), 1);
v1Sites = C.areaSites{1}(:);
v4Sites = C.areaSites{2}(:);
[foundV4, rowV4] = ismember(v4Sites, ...
    double(v4Data.OUT.globalSites(:)));
assert(numel(v1Data.OUT.attentionDprime) == 512 && ...
    all(v1Sites >= 1 & v1Sites <= 512) && all(foundV4), ...
    'A selected V1/V4 coupling site lacks a proof decoder d-prime.');
attention(C.areaPosition{1}) = ...
    double(v1Data.OUT.attentionDprime(v1Sites));
attention(C.areaPosition{2}) = ...
    double(v4Data.OUT.attentionDprime(rowV4));
attention(C.areaPosition{3}) = ...
    double(I.selectedAttentionDprime(:));
sensory = double(C.sensoryDprime(:));

n = zeros(2, 3, 3);
rawR = nan(2, 3, 3);
rawP = nan(2, 3, 3);
partialR = nan(2, 3, 3);
partialP = nan(2, 3, 3);
medianCoupling = nan(2, 3, 3);
for w = 1:2
    for source = 1:3
        rows = C.areaPosition{source};
        for population = 1:3
            coupling = double(C.coupling(w, population).r(rows));
            valid = isfinite(coupling) & ...
                isfinite(attention(rows)) & isfinite(sensory(rows));
            n(w, source, population) = nnz(valid);
            medianCoupling(w, source, population) = ...
                median(coupling, 'omitnan');
            if n(w, source, population) < 5
                continue;
            end
            [rawR(w, source, population), ...
                rawP(w, source, population)] = corr( ...
                coupling(valid), attention(rows(valid)), ...
                'Type', 'Pearson');
            [partialR(w, source, population), ...
                partialP(w, source, population)] = partialcorr( ...
                coupling(valid), attention(rows(valid)), sensory(rows(valid)), ...
                'Type', 'Pearson');
        end
    end
end
partialQ = bhAdjust(partialP);

alternativeNames = {'rotational', 'proximity', ...
    'decoderContribution', 'historical'};
alternativeMeasures = {double(I.rotationalDprime(:)), ...
    double(I.proximityDprime(:)), double(I.decoderContribution(:)), ...
    double(I.historicalAttentionDprime(:))};
alternativeN = zeros(2, 3, numel(alternativeNames));
alternativePartialR = nan(2, 3, numel(alternativeNames));
alternativePartialP = nan(2, 3, numel(alternativeNames));
itRows = C.areaPosition{3};
for a = 1:numel(alternativeNames)
    value = alternativeMeasures{a};
    for w = 1:2
        for population = 1:3
            coupling = double(C.coupling(w, population).r(itRows));
            valid = isfinite(coupling) & isfinite(value) & ...
                isfinite(sensory(itRows));
            alternativeN(w, population, a) = nnz(valid);
            if alternativeN(w, population, a) >= 5
                [alternativePartialR(w, population, a), ...
                    alternativePartialP(w, population, a)] = partialcorr( ...
                    coupling(valid), value(valid), sensory(itRows(valid)), ...
                    'Type', 'Pearson');
            end
        end
    end
end

phenotypeNames = {'rotational', 'proximity'};
phenotypeN = zeros(2, 3, 2);
phenotypePartialR = nan(2, 3, 2);
phenotypePartialP = nan(2, 3, 2);
for subtype = 1:2
    if subtype == 1
        subtypeMask = I.phenotype == "rotational" | ...
            I.phenotype == "rotational_no_RF";
    else
        subtypeMask = I.phenotype == "proximity";
    end
    for w = 1:2
        for population = 1:3
            coupling = double(C.coupling(w, population).r(itRows));
            valid = subtypeMask & isfinite(coupling) & ...
                isfinite(I.selectedAttentionDprime(:)) & ...
                isfinite(sensory(itRows));
            phenotypeN(w, population, subtype) = nnz(valid);
            if phenotypeN(w, population, subtype) >= 5
                [phenotypePartialR(w, population, subtype), ...
                    phenotypePartialP(w, population, subtype)] = ...
                    partialcorr(coupling(valid), ...
                    I.selectedAttentionDprime(valid), sensory(itRows(valid)), ...
                    'Type', 'Pearson');
            end
        end
    end
end

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.ITSelection = char(itSelection);
OUT.regionNames = C.regionNames;
OUT.sourceRows = 'site area';
OUT.populationColumns = 'summed population area';
OUT.windowSampled = C.windowSampled;
OUT.trialCount = numel(C.trialIndex);
OUT.nSites = n;
OUT.medianCoupling = medianCoupling;
OUT.rawPearsonR = rawR;
OUT.rawPearsonP = rawP;
OUT.partialPearsonR = partialR;
OUT.partialPearsonP = partialP;
OUT.partialPearsonQAcross18Tests = partialQ;
OUT.attentionDprime = attention;
OUT.sensoryDprime = sensory;
OUT.globalSites = C.globalSites;
OUT.ITPhenotype = I.phenotype;
OUT.ITAlternativeNames = alternativeNames;
OUT.ITAlternativeN = alternativeN;
OUT.ITAlternativePartialR = alternativePartialR;
OUT.ITAlternativePartialP = alternativePartialP;
OUT.ITSubtypeNames = phenotypeNames;
OUT.ITSubtypeN = phenotypeN;
OUT.ITSubtypePartialR = phenotypePartialR;
OUT.ITSubtypePartialP = phenotypePartialP;
OUT.analysisDefinition = ['Site-level Pearson correlation between ' ...
    'population coupling and attention d-prime, partialling out early ' ...
    'sensory d-prime. IT uses selected rotational or nearest-curve ' ...
    'attention d-prime; local coupling omits the focal site.'];
OUT.caveat = ['Exploratory site-level inference; neighboring electrodes ' ...
    'are not independent. Attention and sensory d-primes need not have ' ...
    'comparable magnitudes across areas.'];

windowNames = {'Prestimulus', 'Late stimulus'};
for w = 1:2
    fprintf('%s: median coupling; partial r | sensory d-prime (p, q, N)\n', ...
        windowNames{w});
    for source = 1:3
        for population = 1:3
            fprintf('  %s -> %s: median %.3f; r %.3f, p %.3g, q %.3g, N %d\n', ...
                C.regionNames{source}, C.regionNames{population}, ...
                medianCoupling(w, source, population), ...
                partialR(w, source, population), ...
                partialP(w, source, population), ...
                partialQ(w, source, population), ...
                n(w, source, population));
        end
    end
end
for a = 1:numel(alternativeNames)
    fprintf('IT alternative %s (prestim / late):\n', alternativeNames{a});
    for population = 1:3
        fprintf('  -> %s: %.3f (p %.3g, N %d) / %.3f (p %.3g, N %d)\n', ...
            C.regionNames{population}, ...
            alternativePartialR(1, population, a), ...
            alternativePartialP(1, population, a), ...
            alternativeN(1, population, a), ...
            alternativePartialR(2, population, a), ...
            alternativePartialP(2, population, a), ...
            alternativeN(2, population, a));
    end
end
for subtype = 1:2
    fprintf('IT phenotype %s (prestim / late):\n', phenotypeNames{subtype});
    for population = 1:3
        fprintf('  -> %s: %.3f (p %.3g, N %d) / %.3f (p %.3g, N %d)\n', ...
            C.regionNames{population}, ...
            phenotypePartialR(1, population, subtype), ...
            phenotypePartialP(1, population, subtype), ...
            phenotypeN(1, population, subtype), ...
            phenotypePartialR(2, population, subtype), ...
            phenotypePartialP(2, population, subtype), ...
            phenotypeN(2, population, subtype));
    end
end

if opt.MakeFigure
    fig = makeFigure(OUT);
    OUT.figureFile = fullfile(cfg.repoRoot, 'results', ...
        ['Population_coupling_attention_V1_V4' outputSuffix '.png']);
    print(fig, OUT.figureFile, '-dpng', '-r180');
    close(fig);
    fprintf('Saved %s\n', OUT.figureFile);
    itFig = makeITSubtypeFigure(OUT, C, I);
    OUT.ITSubtypeFigureFile = fullfile(cfg.repoRoot, 'results', ...
        ['IT_coupling_attention_subtypes' outputSuffix '.png']);
    print(itFig, OUT.ITSubtypeFigureFile, '-dpng', '-r180');
    close(itFig);
    fprintf('Saved %s\n', OUT.ITSubtypeFigureFile);
end
if opt.SaveOutputs
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
        ['Population_coupling_attention_V1_V4' outputSuffix '.mat']);
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function q = bhAdjust(p)
q = nan(size(p));
finite = isfinite(p);
values = p(finite);
[sorted, order] = sort(values(:));
m = numel(sorted);
if m == 0
    return;
end
sortedQ = min(1, sorted .* m ./ (1:m)');
sortedQ = flipud(cummin(flipud(sortedQ)));
reordered = zeros(m, 1);
reordered(order) = sortedQ;
q(finite) = reordered;
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [100 100 1230 870]);
for w = 1:2
    axCoupling = subplot(2, 2, w);
    drawMatrix(axCoupling, squeeze(OUT.medianCoupling(w, :, :)), ...
        OUT.regionNames, sprintf('%s: median coupling', ...
        windowLabel(w)), [], 'coupling');
    axPartial = subplot(2, 2, w + 2);
    drawMatrix(axPartial, squeeze(OUT.partialPearsonR(w, :, :)), ...
        OUT.regionNames, sprintf('%s: attention association | sensory d''', ...
        windowLabel(w)), squeeze(OUT.partialPearsonQAcross18Tests(w, :, :)), ...
        'partial');
end
annotation(fig, 'textbox', [0.12 0.012 0.76 0.05], ...
    'String', sprintf(['Nilson | %d shared trials | sites: V1 %d, V4 %d, ' ...
    'IT %d (%d with attention d-prime). Bottom: partial Pearson r after ' ...
    'sensory d-prime; colored and * = BH-FDR q < 0.05 across 18 tests.'], ...
    OUT.trialCount, nnz(OUT.globalSites <= 512), ...
    nnz(OUT.globalSites >= 513 & OUT.globalSites <= 768), ...
    nnz(OUT.globalSites >= 769), ...
    nnz(OUT.globalSites >= 769 & isfinite(OUT.attentionDprime))), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 12, 'Color', [0.20 0.25 0.26]);
end

function label = windowLabel(w)
if w == 1
    label = 'Prestimulus -200 to 0 ms';
else
    label = 'Stimulus 300 to 500 ms';
end
end

function drawMatrix(ax, values, names, panelTitle, qValues, kind)
axes(ax);
cla(ax);
hold(ax, 'on');
for source = 1:3
    for population = 1:3
        value = values(source, population);
        if strcmp(kind, 'coupling')
            fraction = min(1, max(0, value / 0.3));
            face = (1 - fraction) * [0.93 0.95 0.95] + ...
                fraction * [0.12 0.43 0.44];
            label = sprintf('%.2f', value);
        else
            q = qValues(source, population);
            if q < 0.05 && value >= 0
                face = [0.83 0.38 0.22];
            elseif q < 0.05
                face = [0.24 0.48 0.72];
            else
                face = [0.88 0.89 0.89];
            end
            label = sprintf('%.2f', value);
            if q < 0.05
                label = [label, '*'];
            end
        end
        rectangle(ax, 'Position', [population - 0.48, source - 0.48, ...
            0.96, 0.96], 'FaceColor', face, 'EdgeColor', 'w', ...
            'LineWidth', 2);
        if mean(face) < 0.55
            textColor = 'w';
        else
            textColor = [0.13 0.18 0.19];
        end
        text(ax, population, source, label, 'HorizontalAlignment', ...
            'center', 'VerticalAlignment', 'middle', 'FontSize', 22, ...
            'FontWeight', 'bold', 'Color', textColor);
    end
end
set(ax, 'XLim', [0.5 3.5], 'YLim', [0.5 3.5], 'YDir', 'reverse', ...
    'XTick', 1:3, 'YTick', 1:3, 'XTickLabel', names, ...
    'YTickLabel', names, 'FontSize', 14, 'TickLength', [0 0], ...
    'Box', 'off');
axis(ax, 'square');
xlabel(ax, 'Population');
ylabel(ax, 'Site');
title(ax, panelTitle, 'FontSize', 15);
end

function fig = makeITSubtypeFigure(summary, coupling, itAttention)
fig = figure('Color', 'w', 'Position', [100 100 1160 510]);
itRows = coupling.areaPosition{3};
sensory = double(coupling.sensoryDprime(itRows));
attention = double(itAttention.selectedAttentionDprime(:));
colors = [0.81 0.35 0.24; 0.13 0.48 0.49];
for w = 1:2
    ax = subplot(1, 2, w);
    hold(ax, 'on');
    xAll = double(coupling.coupling(w, 3).r(itRows));
    for subtype = 1:2
        if subtype == 1
            selected = itAttention.phenotype == "rotational" | ...
                itAttention.phenotype == "rotational_no_RF";
        else
            selected = itAttention.phenotype == "proximity";
        end
        selected = selected & isfinite(xAll) & isfinite(attention) & ...
            isfinite(sensory);
        x = xAll(selected);
        y = attention(selected);
        z = sensory(selected);
        design = [ones(numel(z), 1), z];
        x = x - design * (design \ x);
        y = y - design * (design \ y);
        scatter(ax, x, y, 39, colors(subtype, :), 'filled', ...
            'MarkerFaceAlpha', 0.73, ...
            'DisplayName', sprintf('%s | N=%d, r=%.2f', ...
            summary.ITSubtypeNames{subtype}, numel(x), ...
            summary.ITSubtypePartialR(w, 3, subtype)));
        fitLine = polyfit(x, y, 1);
        xFit = linspace(min(x), max(x), 100);
        plot(ax, xFit, polyval(fitLine, xFit), '-', ...
            'Color', colors(subtype, :), 'LineWidth', 2.1, ...
            'HandleVisibility', 'off');
    end
    xline(ax, 0, ':', 'Color', [0.55 0.58 0.59], ...
        'HandleVisibility', 'off');
    yline(ax, 0, ':', 'Color', [0.55 0.58 0.59], ...
        'HandleVisibility', 'off');
    grid(ax, 'on');
    box(ax, 'off');
    set(ax, 'FontSize', 12, 'Layer', 'top');
    title(ax, sprintf('IT local coupling | %s', windowLabel(w)), ...
        'FontSize', 15);
    xlabel(ax, 'Coupling residual | sensory d-prime');
    ylabel(ax, 'Attention d-prime residual | sensory d-prime');
    legend(ax, 'Location', 'best', 'Box', 'off');
end
end
