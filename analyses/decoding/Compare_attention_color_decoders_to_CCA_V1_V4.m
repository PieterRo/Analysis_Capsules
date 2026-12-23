function OUT = Compare_attention_color_decoders_to_CCA_V1_V4(varargin)
%COMPARE_ATTENTION_COLOR_DECODERS_TO_CCA_V1_V4 Decoder/CCA overlap.
%
% Constructs the effective attention and color decoder vector for every
% quartet, including its RF-on-curve mask and canonical sign. Vectors are
% transformed to the standardized coordinates used to fit ridge CCA, then
% projected onto the nested spans of canonical components 1:k.

p = inputParser;
p.addParameter('AreaPair', {'V1','V4'}, ...
    @(x) iscell(x) && numel(x) == 2 && ...
    ismember(x{1}, {'V1','V4'}) && ismember(x{2}, {'V4','IT'}));
p.addParameter('CCAResponseWindow', [300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [1 2]) && ...
    all(isfinite(x)) && x(1) < x(2));
p.addParameter('NumPermutations', 1000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
p.addParameter('RandomSeed', 140927, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) ischar(x) || (isstring(x) && isscalar(x)));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
opt.CCAResponseWindow = double(opt.CCAResponseWindow);
areaNames = opt.AreaPair;
assert(~strcmp(areaNames{1}, areaNames{2}), 'Areas must differ.');
itSelection = lower(string(opt.ITSelection));
assert(ismember(itSelection, ["functional", "visual"]), ...
    'ITSelection must be ''functional'' or ''visual''.');

cfg = config();
ccaFile = fullfile(cfg.resultsDir, ...
    [ccaResultStem(opt.CCAResponseWindow, areaNames, itSelection) '.mat']);
attentionFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
colorFile = fullfile(cfg.resultsDir, ...
    'Color_configuration_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
featureFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
if itSelection == "functional"
    itAttentionName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_N.mat'];
    itColorName = [ ...
        'Color_configuration_decoder_elastic_net_CV_IT_' ...
        'combined_ITfunctional_N.mat'];
else
    itAttentionName = [ ...
        'Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_respSNR0p7_N.mat'];
    itColorName = [ ...
        'Color_configuration_decoder_elastic_net_CV_IT_' ...
        'combined_respSNR0p7_N.mat'];
end
itAttentionFile = fullfile(cfg.resultsDir, itAttentionName);
itColorFile = fullfile(cfg.resultsDir, itColorName);
assert(isfile(ccaFile), 'Missing CCA result %s.', ccaFile);
assert(isfile(attentionFile), 'Missing attention decoder %s.', attentionFile);
assert(isfile(colorFile), 'Missing color decoder %s.', colorFile);
assert(isfile(featureFile), 'Missing decoder feature source %s.', featureFile);

C = load(ccaFile, 'OUT');
A = load(attentionFile, 'OUT');
K = load(colorFile, 'OUT');
F = load(featureFile, 'OUT');
cca = C.OUT;
attention = A.OUT;
color = K.OUT;
feature = F.OUT;
if strcmp(areaNames{2}, 'IT')
    assert(isfile(itAttentionFile) && isfile(itColorFile), ...
        'Missing one or both IT decoder results.');
    savedITAttention = load(itAttentionFile, 'OUT');
    savedITColor = load(itColorFile, 'OUT');
    attention.IT = savedITAttention.OUT.IT;
    color.IT = savedITColor.OUT.IT;
end
assert(isequal(double(cca.responseWindow), opt.CCAResponseWindow), ...
    'Loaded CCA result does not use the requested response window.');
assert(isequal(double(attention.responseWindow), double(color.responseWindow)), ...
    'Attention and color decoder response windows differ.');
if isfield(cca, 'areaPair')
    assert(isequal(cca.areaPair, areaNames), ...
        'CCA area pair differs from request.');
else
    assert(isequal(areaNames, {'V1','V4'}), ...
        'Legacy CCA results without areaPair are V1-V4 only.');
end

quartet = unique(double(cca.quartet(:)), 'sorted');
area = struct();
for areaIdx = 1:numel(areaNames)
    name = areaNames{areaIdx};
    if strcmp(name, 'IT')
        area.(name) = analyzeITArea(quartet, cca, attention.IT, color.IT, ...
            opt, opt.RandomSeed + 1000 * areaIdx);
    else
        area.(name) = analyzeArea(name, quartet, cca, attention.(name), ...
            color.(name), feature.(name), opt, opt.RandomSeed + 1000 * areaIdx);
    end
end

summaryDimensions = unique([1 5 10 ...
    min(cca.numComponentsAboveShuffled95Contiguous, ...
    numel(cca.crossValidatedCorrelation))]);
summaryTable = makeSummaryTable(area, areaNames, summaryDimensions);
comparisonTable = makeComparisonTable(area, areaNames, summaryDimensions);

OUT = struct();
OUT.description = ['Quartet-wise geometric overlap of effective attention ' ...
    'and color decoder vectors with paired ridge-CCA spaces.'];
OUT.monkey = cca.monkey;
OUT.areaPair = areaNames;
OUT.responseWindow = cca.responseWindow;
OUT.ccaResponseWindow = cca.responseWindow;
OUT.decoderResponseWindow = attention.responseWindow;
OUT.coordinateSystem = ['CCA-standardized residual-response coordinates. ' ...
    'A decoder vector in normalized-response units is multiplied by the ' ...
    'CCA site standard deviation before projection.'];
OUT.decoderVectorDefinition = ['V1/V4: final coefficient times RF mask and ' ...
    'canonical sign. IT: final coefficient times saved continuous ' ...
    'quartet-specific tuning alignment.'];
OUT.overlapDefinition = 'norm(U(:,1:k)'' * w)^2 / norm(w)^2';
OUT.nullDefinition = ['Within each area, site identities of each complete ' ...
    'quartet-vector family are permuted together. This preserves decoder ' ...
    'weights, sparsity, masks, and attention-color pairing.'];
OUT.inferenceNote = ['Full-data decoder and CCA axes are used; overlap is ' ...
    'descriptive. Permutation p-values are pointwise and uncorrected across k.'];
OUT.ccaFile = ccaFile;
OUT.attentionFile = attentionFile;
OUT.colorFile = colorFile;
OUT.itAttentionFile = itAttentionFile;
OUT.itColorFile = itColorFile;
OUT.ITSelection = char(itSelection);
OUT.featureFile = featureFile;
OUT.quartet = quartet;
OUT.numQuartets = numel(quartet);
OUT.numPermutations = opt.NumPermutations;
OUT.randomSeed = opt.RandomSeed;
OUT.summaryDimensions = summaryDimensions;
for idx = 1:numel(areaNames)
    OUT.(areaNames{idx}) = area.(areaNames{idx});
end
OUT.summaryTable = summaryTable;
OUT.attentionVsColorTable = comparisonTable;

stem = resultStem(OUT.ccaResponseWindow, OUT.decoderResponseWindow, ...
    areaNames, itSelection);
resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
figureFile = fullfile(cfg.resultsDir, [stem '.png']);
summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
comparisonFile = fullfile(cfg.resultsDir, [stem '_attention_vs_color.csv']);
OUT.resultFile = resultFile;
OUT.figureFile = figureFile;
OUT.summaryFile = summaryFile;
OUT.comparisonFile = comparisonFile;

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT);
end
if opt.SaveOutputs
    save(resultFile, 'OUT', '-v7.3');
    writetable(summaryTable, summaryFile);
    writetable(comparisonTable, comparisonFile);
    if ~isempty(fig)
        print(fig, figureFile, '-dpng', '-r180');
    end
    fprintf('Saved %s\n', resultFile);
    fprintf('Saved %s\n', summaryFile);
    fprintf('Saved %s\n', comparisonFile);
    if ~isempty(fig)
        fprintf('Saved %s\n', figureFile);
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end

fprintf('\nDecoder overlap with %s-%s CCA spaces\n', ...
    areaNames{1}, areaNames{2});
disp(summaryTable);
fprintf('\nPaired attention minus color overlap\n');
disp(comparisonTable);
end

function stem = ccaResultStem(responseWindow, areaPair, itSelection)
stem = sprintf('Communication_subspace_ridge_CCA_%s_%s_stimulusResidual', ...
    areaPair{1}, areaPair{2});
if ~isequal(responseWindow, [300 500])
    stem = sprintf('%s_%gto%gms', stem, responseWindow(1), responseWindow(2));
end
if any(strcmp(areaPair, 'IT')) && itSelection == "functional"
    stem = [stem '_ITfunctional'];
end
stem = [stem '_N'];
end

function stem = resultStem(ccaWindow, decoderWindow, areaPair, itSelection)
stem = sprintf('Attention_color_decoder_overlap_CCA_%s_%s_stimulusResidual', ...
    areaPair{1}, areaPair{2});
if isequal(areaPair, {'V1','V4'}) && ...
        isequal(ccaWindow, decoderWindow) && isequal(ccaWindow, [300 500])
    stem = [stem '_N'];
elseif isequal(areaPair, {'V1','V4'})
    stem = sprintf('Decoder_overlap_CCA%gto%gms_decoders%gto%gms_N', ...
        ccaWindow(1), ccaWindow(2), decoderWindow(1), decoderWindow(2));
else
    stem = sprintf('Decoder_overlap_%s_%s_CCA%gto%gms_N', ...
        areaPair{1}, areaPair{2}, ccaWindow(1), ccaWindow(2));
end
if any(strcmp(areaPair, 'IT')) && itSelection == "functional"
    stem = [stem(1:end-2) '_ITfunctional_N'];
end
end

function R = analyzeITArea(quartet, cca, attention, color, opt, seed)
name = 'IT';
ccaCoefficient = double(cca.finalCanonicalCoefficientStandardizedIT);
ccaScale = double(cca.fullDataStandardizationScaleIT(:));
ccaSites = double(cca.siteIndexGlobalIT(:));
assert(isequal(ccaSites, double(attention.siteIndexGlobal(:))) && ...
    isequal(ccaSites, double(color.siteIndexGlobal(:))), ...
    'IT site identities/order differ between CCA and decoders.');
assert(isequal(double(attention.trialIndex(:)), ...
    double(color.trialIndex(:))), 'IT decoder trials differ.');
assert(isequal(double(attention.stimulus(:)), ...
    double(color.stimulus(:))), 'IT decoder stimuli differ.');

attentionAlignment = double(attention.fullDataAlignmentByQuartetSite);
colorAlignment = double(color.fullDataAlignmentByQuartetSite);
assert(size(attentionAlignment, 1) >= max(quartet) && ...
    size(colorAlignment, 1) >= max(quartet), ...
    'IT decoder alignments do not cover CCA quartets.');
attentionVector = attentionAlignment(quartet, :) .* ...
    double(attention.finalCoefficient(:))';
colorVector = colorAlignment(quartet, :) .* ...
    double(color.finalCoefficient(:))';
R = analyzeEffectiveVectors(name, quartet, ccaSites, ccaCoefficient, ...
    ccaScale, attentionVector, colorVector, opt, seed);
end

function R = analyzeArea(name, quartet, cca, attention, color, feature, opt, seed)
switch name
    case 'V1'
        ccaCoefficient = double(cca.finalCanonicalCoefficientStandardizedV1);
        ccaScale = double(cca.fullDataStandardizationScaleV1(:));
        ccaSites = double(cca.siteIndexGlobalV1(:));
    case 'V4'
        ccaCoefficient = double(cca.finalCanonicalCoefficientStandardizedV4);
        ccaScale = double(cca.fullDataStandardizationScaleV4(:));
        ccaSites = double(cca.siteIndexGlobalV4(:));
    otherwise
        error('Unknown area %s.', name);
end
assert(isequal(ccaSites, double(attention.siteIndexGlobal(:))) && ...
    isequal(ccaSites, double(color.siteIndexGlobal(:))) && ...
    isequal(ccaSites, double(feature.siteIndexGlobal(:))), ...
    '%s site identities/order differ between CCA and decoders.', name);
assert(numel(ccaScale) == numel(ccaSites), ...
    '%s CCA scale/site dimensions differ.', name);

nQuartets = numel(quartet);
nSites = numel(ccaSites);
attentionVector = nan(nQuartets, nSites);
colorVector = nan(nQuartets, nSites);
colorSign = double(color.classLabel(:)) .* double(color.colorRole);
colorSign(~logical(color.availability)) = 0;

for quartetIdx = 1:nQuartets
    value = quartet(quartetIdx);
    attentionRows = find(double(feature.quartet(:)) == value);
    colorRows = find(double(color.quartet(:)) == value);
    assert(~isempty(attentionRows) && ~isempty(colorRows), ...
        '%s quartet %d is absent from a decoder.', name, value);
    attentionCanonical = constantRows( ...
        double(feature.canonicalSign(attentionRows, :)), name, value, 'attention');
    colorCanonical = constantRows( ...
        colorSign(colorRows, :), name, value, 'color');
    attentionVector(quartetIdx, :) = ...
        attentionCanonical .* double(attention.finalCoefficient(:))';
    colorVector(quartetIdx, :) = ...
        colorCanonical .* double(color.finalCoefficient(:))';
end

R = analyzeEffectiveVectors(name, quartet, ccaSites, ccaCoefficient, ...
    ccaScale, attentionVector, colorVector, opt, seed);
end

function R = analyzeEffectiveVectors(name, quartet, ccaSites, ...
        ccaCoefficient, ccaScale, attentionVector, colorVector, opt, seed)
nQuartets = numel(quartet);
nSites = numel(ccaSites);
nComponents = size(ccaCoefficient, 2);
assert(all(isfinite(attentionVector(:))) && all(isfinite(colorVector(:))), ...
    '%s decoder vectors contain non-finite values.', name);
attentionVectorStandardized = attentionVector .* ccaScale';
colorVectorStandardized = colorVector .* ccaScale';
assert(all(vecnorm(attentionVectorStandardized, 2, 2) > 0) && ...
    all(vecnorm(colorVectorStandardized, 2, 2) > 0), ...
    '%s contains a zero effective decoder vector.', name);

[basis, ~] = qr(ccaCoefficient, 0);
attentionOverlap = cumulativeOverlap(attentionVectorStandardized, basis);
colorOverlap = cumulativeOverlap(colorVectorStandardized, basis);
[nullAttentionMedian, nullColorMedian] = sitePermutationNull( ...
    attentionVectorStandardized, colorVectorStandardized, basis, ...
    opt.NumPermutations, seed);

medianAttention = median(attentionOverlap, 1);
medianColor = median(colorOverlap, 1);
if opt.NumPermutations > 0
    pAttention = (1 + sum(nullAttentionMedian >= medianAttention, 1)) ./ ...
        (opt.NumPermutations + 1);
    pColor = (1 + sum(nullColorMedian >= medianColor, 1)) ./ ...
        (opt.NumPermutations + 1);
else
    pAttention = nan(1, nComponents);
    pColor = nan(1, nComponents);
end

R = struct();
R.area = name;
R.quartet = quartet;
R.siteIndexGlobal = ccaSites;
R.numSites = nSites;
R.numComponents = nComponents;
R.orthonormalCCABasisStandardized = basis;
R.attentionVectorResponseUnits = attentionVector;
R.colorVectorResponseUnits = colorVector;
R.attentionVectorStandardized = attentionVectorStandardized;
R.colorVectorStandardized = colorVectorStandardized;
R.attentionOverlap = attentionOverlap;
R.colorOverlap = colorOverlap;
R.medianAttentionOverlap = medianAttention;
R.medianColorOverlap = medianColor;
R.attentionIQR = prctile(attentionOverlap, [25 75], 1);
R.colorIQR = prctile(colorOverlap, [25 75], 1);
R.nullAttentionMedian = nullAttentionMedian;
R.nullColorMedian = nullColorMedian;
R.nullAttentionMedian95 = prctile(nullAttentionMedian, [2.5 97.5], 1);
R.nullColorMedian95 = prctile(nullColorMedian, [2.5 97.5], 1);
R.permutationPAttention = pAttention;
R.permutationPColor = pColor;
R.isotropicChance = (1:nComponents) / nSites;
R.medianAttentionMinusColor = median(attentionOverlap - colorOverlap, 1);
R.signrankPAttentionGreaterColor = nan(1, nComponents);
for component = 1:nComponents
    R.signrankPAttentionGreaterColor(component) = signrank( ...
        attentionOverlap(:, component), colorOverlap(:, component), ...
        'tail', 'right');
end

fprintf(['%s: %d quartets, %d sites; at k=%d, median overlap ' ...
    'attention %.3f, color %.3f.\n'], name, nQuartets, nSites, ...
    nComponents, medianAttention(nComponents), medianColor(nComponents));
end

function value = constantRows(matrix, area, quartet, decoder)
value = matrix(1, :);
assert(all(all(matrix == value, 2)), ...
    '%s %s effective sign/mask varies within quartet %d.', ...
    area, decoder, quartet);
end

function overlap = cumulativeOverlap(vector, basis)
projectionCoordinate = vector * basis;
denominator = sum(vector .^ 2, 2);
overlap = cumsum(projectionCoordinate .^ 2, 2) ./ denominator;
assert(all(overlap(:) >= -1e-12 & overlap(:) <= 1 + 1e-10), ...
    'Projection overlap is outside [0,1].');
overlap = min(1, max(0, overlap));
end

function [nullAttentionMedian, nullColorMedian] = sitePermutationNull( ...
        attentionVector, colorVector, basis, nPermutations, seed)
nComponents = size(basis, 2);
if nPermutations == 0
    nullAttentionMedian = zeros(0, nComponents);
    nullColorMedian = zeros(0, nComponents);
    return;
end
previousState = rng;
cleanup = onCleanup(@() rng(previousState));
rng(seed, 'twister');
nSites = size(attentionVector, 2);
nullAttentionMedian = nan(nPermutations, nComponents);
nullColorMedian = nan(nPermutations, nComponents);
for permutation = 1:nPermutations
    siteOrder = randperm(nSites);
    nullAttentionMedian(permutation, :) = median( ...
        cumulativeOverlap(attentionVector(:, siteOrder), basis), 1);
    nullColorMedian(permutation, :) = median( ...
        cumulativeOverlap(colorVector(:, siteOrder), basis), 1);
end
end

function T = makeSummaryTable(area, areaNames, dimensions)
nRows = numel(areaNames) * 2 * numel(dimensions);
areaColumn = strings(nRows, 1);
decoderColumn = strings(nRows, 1);
component = zeros(nRows, 1);
medianOverlap = nan(nRows, 1);
meanOverlap = nan(nRows, 1);
iqrLow = nan(nRows, 1);
iqrHigh = nan(nRows, 1);
isotropicChance = nan(nRows, 1);
permutationMedian = nan(nRows, 1);
permutationP = nan(nRows, 1);
row = 0;
for areaIdx = 1:numel(areaNames)
    name = areaNames{areaIdx};
    R = area.(name);
    for decoderIdx = 1:2
        if decoderIdx == 1
            decoderName = "Attention";
            overlap = R.attentionOverlap;
            nullMedian = R.nullAttentionMedian;
            pValue = R.permutationPAttention;
        else
            decoderName = "Color";
            overlap = R.colorOverlap;
            nullMedian = R.nullColorMedian;
            pValue = R.permutationPColor;
        end
        for dimensionIdx = 1:numel(dimensions)
            row = row + 1;
            k = dimensions(dimensionIdx);
            areaColumn(row) = string(name);
            decoderColumn(row) = decoderName;
            component(row) = k;
            medianOverlap(row) = median(overlap(:, k));
            meanOverlap(row) = mean(overlap(:, k));
            interval = prctile(overlap(:, k), [25 75]);
            iqrLow(row) = interval(1);
            iqrHigh(row) = interval(2);
            isotropicChance(row) = k / R.numSites;
            if isempty(nullMedian)
                permutationMedian(row) = NaN;
            else
                permutationMedian(row) = median(nullMedian(:, k));
            end
            permutationP(row) = pValue(k);
        end
    end
end
T = table(areaColumn, decoderColumn, component, medianOverlap, ...
    meanOverlap, iqrLow, iqrHigh, isotropicChance, permutationMedian, ...
    permutationP, 'VariableNames', {'Area','Decoder','Components', ...
    'MedianOverlap','MeanOverlap','IQRLow','IQRHigh','IsotropicChance', ...
    'SitePermutationMedian','SitePermutationP'});
end

function T = makeComparisonTable(area, areaNames, dimensions)
nRows = numel(areaNames) * numel(dimensions);
areaColumn = strings(nRows, 1);
component = zeros(nRows, 1);
medianAttentionMinusColor = nan(nRows, 1);
attentionGreaterColorP = nan(nRows, 1);
row = 0;
for areaIdx = 1:numel(areaNames)
    name = areaNames{areaIdx};
    R = area.(name);
    for dimensionIdx = 1:numel(dimensions)
        row = row + 1;
        k = dimensions(dimensionIdx);
        areaColumn(row) = string(name);
        component(row) = k;
        medianAttentionMinusColor(row) = ...
            median(R.attentionOverlap(:, k) - R.colorOverlap(:, k));
        attentionGreaterColorP(row) = ...
            R.signrankPAttentionGreaterColor(k);
    end
end
T = table(areaColumn, component, medianAttentionMinusColor, ...
    attentionGreaterColorP, 'VariableNames', {'Area','Components', ...
    'MedianAttentionMinusColor','SignrankPAttentionGreaterColor'});
end

function fig = makeFigure(OUT)
firstName = OUT.areaPair{1};
secondName = OUT.areaPair{2};
first = OUT.(firstName);
second = OUT.(secondName);
attentionColor = [0.80 0.20 0.16];
colorColor = [0.48 0.31 0.65];
fig = figure('Color', 'w', 'Position', [80 80 1400 860]);

subplot(2, 2, 1);
plotAreaCurves(first, attentionColor, colorColor);
title(sprintf('%s side of CCA (%d sites)', firstName, first.numSites));

subplot(2, 2, 2);
plotAreaCurves(second, attentionColor, colorColor);
title(sprintf('%s side of CCA (%d sites)', secondName, second.numSites));

subplot(2, 2, 3);
component = 1:first.numComponents;
plot(component, first.medianAttentionMinusColor, '-', ...
    'Color', [0.16 0.45 0.72], 'LineWidth', 2, 'DisplayName', firstName);
hold on;
plot(component, second.medianAttentionMinusColor, '-', ...
    'Color', [0.13 0.55 0.39], 'LineWidth', 2, 'DisplayName', secondName);
yline(0, ':', 'Color', [0.55 0.55 0.55], 'HandleVisibility', 'off');
xline(OUT.summaryDimensions(end), '--', 'Color', [0.45 0.45 0.45], ...
    'HandleVisibility', 'off');
xlabel('Number of CCA components, k');
ylabel('Median overlap: attention - color');
legend('Location', 'best');
title('Matched quartet difference');
formatAxes(gca);

subplot(2, 2, 4);
k = OUT.summaryDimensions(end);
values = {first.attentionOverlap(:, k), first.colorOverlap(:, k), ...
    second.attentionOverlap(:, k), second.colorOverlap(:, k)};
groupColor = [attentionColor; colorColor; attentionColor; colorColor];
for group = 1:numel(values)
    y = values{group};
    jitter = linspace(-0.16, 0.16, numel(y))';
    scatter(group + jitter, y, 18, groupColor(group, :), 'filled', ...
        'MarkerFaceAlpha', 0.35, 'MarkerEdgeAlpha', 0.12);
    hold on;
    plot(group + [-0.24 0.24], median(y) * [1 1], '-', ...
        'Color', groupColor(group, :), 'LineWidth', 3);
end
set(gca, 'XTick', 1:4, ...
    'XTickLabel', {sprintf('%s attention', firstName), ...
    sprintf('%s color', firstName), sprintf('%s attention', secondName), ...
    sprintf('%s color', secondName)});
xlim([0.5 4.5]);
ylim([0 0.6]);
ylabel(sprintf('Overlap with first %d components', k));
title(sprintf(['At k=%d: %s p_{A>C}=%.3g; ' ...
    '%s p_{A>C}=%.3g'], k, firstName, ...
    first.signrankPAttentionGreaterColor(k), secondName, ...
    second.signrankPAttentionGreaterColor(k)));
formatAxes(gca);

sgtitle(sprintf(['Nilson fixed %g-%g ms decoders in the %s-%s ' ...
    '%g-%g ms CCA spaces (%d matched quartets; IT %s inclusion)'], ...
    OUT.decoderResponseWindow(1), OUT.decoderResponseWindow(2), ...
    firstName, secondName, OUT.ccaResponseWindow(1), ...
    OUT.ccaResponseWindow(2), OUT.numQuartets, OUT.ITSelection), ...
    'FontWeight', 'bold');
end

function plotAreaCurves(R, attentionColor, colorColor)
component = 1:R.numComponents;
plotIQR(component, R.medianAttentionOverlap, R.attentionIQR, ...
    attentionColor, 'Attention');
hold on;
plotIQR(component, R.medianColorOverlap, R.colorIQR, ...
    colorColor, 'Color');
plot(component, median(R.nullAttentionMedian, 1), '--', ...
    'Color', lighten(attentionColor), 'LineWidth', 1.3, ...
    'DisplayName', 'Attention site-permutation');
plot(component, median(R.nullColorMedian, 1), '--', ...
    'Color', lighten(colorColor), 'LineWidth', 1.3, ...
    'DisplayName', 'Color site-permutation');
plot(component, R.isotropicChance, ':', 'Color', [0.25 0.25 0.25], ...
    'LineWidth', 1.3, 'DisplayName', 'k / number of sites');
xlabel('Number of CCA components, k');
ylabel('Fraction of decoder vector in CCA space');
xlim([1 R.numComponents]);
ylim([0 0.5]);
legend('Location', 'northwest');
formatAxes(gca);
end

function plotIQR(x, center, interval, color, label)
fill([x fliplr(x)], [interval(1, :) fliplr(interval(2, :))], color, ...
    'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
hold on;
plot(x, center, '-', 'Color', color, 'LineWidth', 2.2, ...
    'DisplayName', label);
end

function value = lighten(color)
value = color + 0.48 * (1 - color);
end

function formatAxes(ax)
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 11, 'Layer', 'top');
end
