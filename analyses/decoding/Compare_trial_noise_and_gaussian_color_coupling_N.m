function OUT = Compare_trial_noise_and_gaussian_color_coupling_N(varargin)
%COMPARE_TRIAL_NOISE_AND_GAUSSIAN_COLOR_COUPLING_N Opposite site-level tests.

p = inputParser;
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "visual"])));
p.addParameter('MakeFigures', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
if itSelection == "functional"
    suffix = '_ITfunctional_N';
else
    suffix = '_N';
end
trialData = load(fullfile(cfg.repoRoot, 'results', ...
    ['Trial_noise_coupling_V1_V4' suffix '.mat']), 'OUT');
gaussianData = load(fullfile(cfg.repoRoot, 'results', ...
    ['Population_coupling_V1_V4' suffix '.mat']), 'OUT');
attentionData = load(fullfile(cfg.repoRoot, 'results', ...
    ['Population_coupling_attention_V1_V4' suffix '.mat']), 'OUT');
colorData = load(fullfile(cfg.repoRoot, 'results', ...
    ['Color_dprime_V1_V4' suffix '.mat']), 'OUT');
T = trialData.OUT;
G = gaussianData.OUT;
A = attentionData.OUT;
C = colorData.OUT;
assert(isequal(T.globalSites(:), G.globalSites(:), ...
    A.globalSites(:), C.globalSites(:)) && ...
    isequal(T.trialIndex(:), G.trialIndex(:)), ...
    'Site or trial alignment differs between saved analyses.');

attention = double(A.attentionDprime(:));
sensory = double(A.sensoryDprime(:));
color = double(C.colorStrengthDprime(:));
trialAttention = testAssociation(T, attention, sensory);
trialSensory = testAssociation(T, sensory, attention);
gaussianColor = testAssociation(G, color, attention);
trialColor = testAssociation(T, color, attention);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.ITSelection = char(itSelection);
OUT.regionNames = T.regionNames;
OUT.trialCount = numel(T.trialIndex);
OUT.windowSampled = T.windowSampled;
OUT.trialNoiseAttentionGivenSensory = trialAttention;
OUT.trialNoiseSensoryGivenAttention = trialSensory;
OUT.gaussianColorGivenAttention = gaussianColor;
OUT.trialNoiseColorGivenAttentionSupplement = trialColor;
OUT.attentionDprime = attention;
OUT.sensoryDprime = sensory;
OUT.colorStrengthDprime = color;
OUT.nColorSites = [nnz(isfinite(color(T.areaPosition{1}))), ...
    nnz(isfinite(color(T.areaPosition{2}))), ...
    nnz(isfinite(color(T.areaPosition{3})))];
OUT.gaussianCaveat = G.populationSignal;
OUT.trialDefinition = T.populationDefinition;
OUT.colorDefinition = C.V1V4Definition;
OUT.ITColorDefinition = C.ITDefinition;
OUT.statisticalCaveat = ['Exploratory Pearson partial correlations across ' ...
    'sites; nearby electrodes may not be independent. Each 3x3x2 ' ...
    'primary family has its own BH-FDR correction over 18 tests.'];

printResults('Trial noise: attention | sensory', ...
    trialAttention, T.regionNames);
printResults('Trial noise: sensory | attention', ...
    trialSensory, T.regionNames);
printResults('Gaussian coupling: color | attention', ...
    gaussianColor, T.regionNames);
printResults('Trial noise: color | attention (supplement)', ...
    trialColor, T.regionNames);

if opt.MakeFigures
    trialFig = makeTrialFigure(OUT);
    OUT.trialFigureFile = fullfile(cfg.repoRoot, 'results', ...
        ['Trial_noise_coupling_partial_attention_sensory' suffix '.png']);
    print(trialFig, OUT.trialFigureFile, '-dpng', '-r180');
    close(trialFig);
    fprintf('Saved %s\n', OUT.trialFigureFile);

    colorFig = makeColorFigure(OUT);
    OUT.gaussianColorFigureFile = fullfile(cfg.repoRoot, 'results', ...
        ['Gaussian_coupling_color_given_attention' suffix '.png']);
    print(colorFig, OUT.gaussianColorFigureFile, '-dpng', '-r180');
    close(colorFig);
    fprintf('Saved %s\n', OUT.gaussianColorFigureFile);
end
if opt.SaveOutputs
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
        ['Trial_noise_and_gaussian_color_partial_coupling' suffix '.mat']);
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function R = testAssociation(data, outcome, control)
n = zeros(2, 3, 3);
medianCoupling = nan(2, 3, 3);
rawR = nan(2, 3, 3);
rawP = nan(2, 3, 3);
partialR = nan(2, 3, 3);
partialP = nan(2, 3, 3);
for w = 1:2
    for source = 1:3
        rows = data.areaPosition{source};
        for population = 1:3
            x = double(data.coupling(w, population).r(rows));
            y = outcome(rows);
            z = control(rows);
            valid = isfinite(x) & isfinite(y) & isfinite(z);
            n(w, source, population) = nnz(valid);
            medianCoupling(w, source, population) = median(x, 'omitnan');
            if n(w, source, population) < 5
                continue;
            end
            [rawR(w, source, population), ...
                rawP(w, source, population)] = corr( ...
                x(valid), y(valid), 'Type', 'Pearson');
            [partialR(w, source, population), ...
                partialP(w, source, population)] = partialcorr( ...
                x(valid), y(valid), z(valid), 'Type', 'Pearson');
        end
    end
end
R = struct();
R.nSites = n;
R.medianCoupling = medianCoupling;
R.rawPearsonR = rawR;
R.rawPearsonP = rawP;
R.partialPearsonR = partialR;
R.partialPearsonP = partialP;
R.partialPearsonQAcross18Tests = bhAdjust(partialP);
end

function q = bhAdjust(p)
q = nan(size(p));
valid = isfinite(p);
values = p(valid);
[sorted, order] = sort(values(:));
m = numel(sorted);
if m == 0
    return;
end
sortedQ = min(1, sorted .* m ./ (1:m)');
sortedQ = flipud(cummin(flipud(sortedQ)));
unsorted = zeros(m, 1);
unsorted(order) = sortedQ;
q(valid) = unsorted;
end

function printResults(titleText, R, names)
fprintf('%s: partial Pearson r (p, q, N)\n', titleText);
for w = 1:2
    windowName = 'prestim';
    if w == 2
        windowName = 'late';
    end
    for source = 1:3
        for population = 1:3
            fprintf('  %s %s -> %s: %.3f (%.3g, %.3g, %d)\n', ...
                windowName, names{source}, names{population}, ...
                R.partialPearsonR(w, source, population), ...
                R.partialPearsonP(w, source, population), ...
                R.partialPearsonQAcross18Tests(w, source, population), ...
                R.nSites(w, source, population));
        end
    end
end
end

function fig = makeTrialFigure(OUT)
fig = figure('Color', 'w', 'Position', [90 90 1550 940]);
heads = {'Median noise coupling', ...
    'Attention d-prime | sensory d-prime', ...
    'Sensory d-prime | attention d-prime'};
for w = 1:2
    top = 0.56;
    if w == 2
        top = 0.13;
    end
    for col = 1:3
        ax = axes('Parent', fig, 'Position', ...
            [0.08 + (col - 1) * 0.32 top 0.26 0.31]);
        if col == 1
            R = OUT.trialNoiseAttentionGivenSensory;
            value = squeeze(R.medianCoupling(w, :, :));
            q = [];
            n = [];
            kind = 'coupling';
        elseif col == 2
            R = OUT.trialNoiseAttentionGivenSensory;
            value = squeeze(R.partialPearsonR(w, :, :));
            q = squeeze(R.partialPearsonQAcross18Tests(w, :, :));
            n = squeeze(R.nSites(w, :, :));
            kind = 'partial';
        else
            R = OUT.trialNoiseSensoryGivenAttention;
            value = squeeze(R.partialPearsonR(w, :, :));
            q = squeeze(R.partialPearsonQAcross18Tests(w, :, :));
            n = squeeze(R.nSites(w, :, :));
            kind = 'partial';
        end
        drawMatrix(ax, value, OUT.regionNames, kind, q, n);
        title(ax, sprintf('%s | %s', windowLabel(w), heads{col}), ...
            'FontSize', 14);
    end
end
annotation(fig, 'textbox', [0.12 0.945 0.76 0.045], ...
    'String', sprintf(['Nilson trial-level noise coupling | %d shared ' ...
    'trials | rows = focal site, columns = summed population'], ...
    OUT.trialCount), 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 18, ...
    'FontWeight', 'bold');
annotation(fig, 'textbox', [0.10 0.015 0.80 0.045], ...
    'String', ['One stimulus-residual window mean per site and trial; ' ...
    'no Gaussian smoothing. Partial Pearson r across sites. ' ...
    'Colored and *: BH-FDR q < 0.05 within each 18-test family.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 12, 'Color', [0.23 0.26 0.27]);
end

function fig = makeColorFigure(OUT)
fig = figure('Color', 'w', 'Position', [90 90 1150 580]);
R = OUT.gaussianColorGivenAttention;
for w = 1:2
    ax = axes('Parent', fig, 'Position', ...
        [0.12 + (w - 1) * 0.46 0.16 0.34 0.67]);
    drawMatrix(ax, squeeze(R.partialPearsonR(w, :, :)), ...
        OUT.regionNames, 'partial', ...
        squeeze(R.partialPearsonQAcross18Tests(w, :, :)), ...
        squeeze(R.nSites(w, :, :)));
    title(ax, sprintf('%s | color d-prime given attention d-prime', ...
        windowLabel(w)), 'FontSize', 15);
end
annotation(fig, 'textbox', [0.12 0.92 0.76 0.055], ...
    'String', 'Nilson existing Gaussian coupling: color strength | attention', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 18, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.10 0.03 0.80 0.055], ...
    'String', sprintf(['Late 300-500 ms color d-prime: V1 %d, V4 %d, ' ...
    'IT %d sites. Each cell shows partial Pearson r and N; ' ...
    'colored and *: BH-FDR q < 0.05 across 18 tests.'], ...
    OUT.nColorSites), 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 12, ...
    'Color', [0.23 0.26 0.27]);
end

function label = windowLabel(w)
if w == 1
    label = '-200 to 0 ms';
else
    label = '300 to 500 ms';
end
end

function drawMatrix(ax, value, names, kind, q, n)
hold(ax, 'on');
for source = 1:3
    for population = 1:3
        r = value(source, population);
        if strcmp(kind, 'coupling')
            fraction = min(1, max(0, r / 0.5));
            face = (1 - fraction) * [0.93 0.95 0.95] + ...
                fraction * [0.10 0.43 0.45];
            label = sprintf('%.2f', r);
        else
            if isfinite(q(source, population)) && ...
                    q(source, population) < 0.05 && r >= 0
                face = [0.82 0.37 0.21];
            elseif isfinite(q(source, population)) && ...
                    q(source, population) < 0.05
                face = [0.25 0.48 0.72];
            else
                face = [0.88 0.89 0.89];
            end
            label = sprintf('%.2f\nN%d', r, n(source, population));
            if q(source, population) < 0.05
                label = [label, '*'];
            end
        end
        rectangle(ax, 'Position', [population - 0.48, ...
            source - 0.48, 0.96, 0.96], 'FaceColor', face, ...
            'EdgeColor', 'w', 'LineWidth', 2);
        if mean(face) < 0.55
            textColor = 'w';
        else
            textColor = [0.12 0.17 0.18];
        end
        text(ax, population, source, label, ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'FontSize', 17, ...
            'FontWeight', 'bold', 'Color', textColor);
    end
end
set(ax, 'XLim', [0.5 3.5], 'YLim', [0.5 3.5], ...
    'YDir', 'reverse', 'XTick', 1:3, 'YTick', 1:3, ...
    'XTickLabel', names, 'YTickLabel', names, ...
    'FontSize', 13, 'TickLength', [0 0], 'Box', 'off');
axis(ax, 'square');
xlabel(ax, 'Population');
ylabel(ax, 'Site');
end
