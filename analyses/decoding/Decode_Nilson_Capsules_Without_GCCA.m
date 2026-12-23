function [OUT, inputs] = Decode_Nilson_Capsules_Without_GCCA(outputDir, maxComponents, nRandom, fitWindow)
% In-sample ablation of the joint GCCA subspace, with fixed capsule decoders.
% The readouts mode returns the underlying inputs without fitting or exporting.
cfg = config();
inputs = [];
if nargin < 2 || isempty(maxComponents); maxComponents = 10; end
validateattributes(maxComponents, {'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
if nargin < 3 || isempty(nRandom); nRandom = 0; end
validateattributes(nRandom, {'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
if nargin < 4 || isempty(fitWindow); fitWindow = 'late'; end
fitWindow = validatestring(fitWindow, {'late','prestimulus','readouts'});
readoutsOnly = strcmp(fitWindow, 'readouts');
if readoutsOnly
    inputs = struct('sites',{cell(1,3)}, 'rawScale',{cell(1,3)}, ...
        'models',{cell(2,3)}, 'late',{cell(1,3)});
end
if nargin < 1 || isempty(outputDir)
    folder = 'nilson_capsule_gcca_ablation';
    if maxComponents ~= 10
        folder = sprintf('%s_K%d', folder, maxComponents);
    end
    if nRandom > 0
        folder = sprintf('%s_random%d', folder, nRandom);
    end
    if strcmp(fitWindow, 'prestimulus')
        folder = [folder '_prestimulus'];
    end
    outputDir = fullfile(cfg.repoRoot, 'tmp', folder);
end
g = loadResult(cfg, 'Communication_subspace_ridge_GCCA_V1_V4_IT_300to500ms_K10_N');
feature = loadResult(cfg, ...
    'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N');
attention = loadResult(cfg, ...
    'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N');
color = loadResult(cfg, ...
    'Color_configuration_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N');
itAttention = loadResult(cfg, ...
    'Attention_decoder_elastic_net_CV_IT_combined_nearestCurve_ITfunctional_N');
itColor = loadResult(cfg, ...
    'Color_configuration_decoder_elastic_net_CV_IT_combined_ITfunctional_N');
assert(isequal(g.responseWindow, [300 500]));
assert(isequal(attention.responseWindow, g.responseWindow) && ...
    isequal(color.responseWindow, g.responseWindow) && ...
    isequal(itAttention.responseWindow, g.responseWindow) && ...
    isequal(itColor.responseWindow, g.responseWindow));
assert(~isfield(itAttention, 'absPeakCorrected') || ~itAttention.absPeakCorrected);
assert(~isfield(itColor, 'absPeakCorrected') || ~itColor.absPeakCorrected);
attention.IT = itAttention.IT;
color.IT = itColor.IT;

areas = {'V1','V4','IT'};
trial = g.trialIndex(:);
for a = 1:numel(areas)
    name = areas{a};
    trial = intersect(trial, attention.(name).trialIndex(:), 'stable');
    trial = intersect(trial, color.(name).trialIndex(:), 'stable');
end
[~, gRows] = ismember(trial, g.trialIndex);
stimulus = g.stimulus(gRows);
quartet = g.quartet(gRows);
removed = 0:maxComponents;
OUT = struct('responseWindow', g.responseWindow, 'trial', trial, ...
    'stimulus', stimulus, 'quartet', quartet, 'removed', removed);
OUT.runs = {'Attention','Color'};
OUT.nRandom = nRandom;
OUT.randomSeed = 281126;
OUT.fitWindow = fitWindow;
OUT.method = ['Full-data GCCA axis removal in standardized site coordinates ' ...
    'on each decoder''s quartet-centered data before alignment; fixed weights ' ...
    'and intercepts, original archived decoder fits, common in-sample trials.'];
itSites = g.siteIndexGlobalIT(:);
[itScale, itBaseline] = readITNormalization(cfg, itSites);
if strcmp(fitWindow, 'prestimulus')
    sitesByArea = cell(1,3);
    rawScale = cell(1,3);
    for a = 1:3
        name = areas{a};
        sitesByArea{a} = g.(['siteIndexGlobal' name])(:);
        if a == 3
            decoderScale = itScale;
        else
            F = feature.(name);
            assert(isequal(sitesByArea{a}, F.siteIndexGlobal(:)));
            decoderScale = F.responseScale(F.siteIndexLocal);
        end
        lateScale = g.(['fullDataStandardizationScale' name]);
        rawScale{a} = double(decoderScale(:)) .* lateScale(:);
    end
    [prestimCoefficients, OUT.eigenvalue, OUT.prestimulus] = ...
        fit_capsule_prestimulus_gcca(fullfile(cfg.dataRoot, 'Mr Nilson'), ...
        11, trial, sitesByArea, rawScale, g.finalRidge, maxComponents, []);
    OUT.ridge = g.finalRidge;
end
summary = table();
for a = 1:numel(areas)
    name = areas{a};
    A = attention.(name);
    C = color.(name);
    sites = g.(['siteIndexGlobal' name])(:);
    assert(isequal(sites, A.siteIndexGlobal(:), C.siteIndexGlobal(:)));
    scale = g.(['fullDataStandardizationScale' name]);
    scale = scale(:)';
    if readoutsOnly
        coefficients = zeros(numel(sites), 0);
    elseif strcmp(fitWindow, 'prestimulus')
        coefficients = prestimCoefficients{a};
    else
        coefficients = g.(['finalGCCACoefficientStandardized' name]);
    end
    k = maxComponents;
    if readoutsOnly; k = 0; end
    assert(k <= size(coefficients, 2), ...
        'Requested %d GCCA components but the saved %s fit only has %d.', ...
        maxComponents, name, size(coefficients, 2));
    if k > 0
        [basis, R] = qr(coefficients(:, 1:k), 0);
        assert(rank(R) == k);
    else
        basis = coefficients;
    end
    assert(norm(basis' * basis - eye(k), 'fro') < 1e-10);

    aRows = matchedRows(A, trial, stimulus, quartet);
    cRows = matchedRows(C, trial, stimulus, quartet);
    if strcmp(name, 'IT')
        X = readResponse(cfg, sites, trial, g.responseWindow, itScale, itBaseline);
        aCenter = A.fullDataQuartetMeanResponse(quartet, :);
        cCenter = C.fullDataQuartetMeanResponse(quartet, :);
        aAlignment = A.fullDataAlignmentByQuartetSite(quartet, :);
        cAlignment = C.fullDataAlignmentByQuartetSite(quartet, :);
    else
        F = feature.(name);
        assert(isequal(sites, F.siteIndexGlobal(:)));
        fRows = matchedRows(F, trial, stimulus, quartet);
        X = F.normalizedResponse(fRows, :);
        aCenter = groupMeans(F.normalizedResponse, F.quartet, quartet);
        aAlignment = F.canonicalSign(fRows, :) .* F.availability(fRows, :);
        cAlignment = C.classLabel(cRows) .* C.colorRole(cRows, :) .* ...
            C.availability(cRows, :);
        [found, cFeatureRows] = ismember(C.trialIndex(:), F.trialIndex(:));
        if all(found)
            colorResponse = F.normalizedResponse(cFeatureRows, :);
        else
            colorResponse = readResponse(cfg, sites, C.trialIndex(:), ...
                g.responseWindow, F.responseScale(F.siteIndexLocal), ...
                F.baseline(F.siteIndexLocal));
        end
        % Color training gives equal weight to the four cells of each quartet.
        cCell = 4 * (C.quartet(:) - 1) + ...
            2 * (C.classLabel(:) == 1) + (C.targetColor(:) == 1) + 1;
        cCenter = zeros(size(X));
        for cellIdx = 1:4
            cCenter = cCenter + groupMeans(colorResponse, cCell, ...
                4 * (quartet - 1) + cellIdx) / 4;
        end
    end

    [aAccuracy, aScore, aError, aModel] = ablate(A, aRows, X - aCenter, ...
        aAlignment, scale, basis);
    [cAccuracy, cScore, cError, cModel] = ablate(C, cRows, X - cCenter, ...
        cAlignment, scale, basis);
    if readoutsOnly
        if a == 3
            decoderScale = itScale;
        else
            decoderScale = F.responseScale(F.siteIndexLocal);
        end
        inputs.sites{a} = sites;
        inputs.rawScale{a} = double(decoderScale(:)) .* scale(:);
        inputs.models(:,a) = {aModel; cModel};
        inputs.late{a} = (g.(['fullDataResidual' name])(gRows,:) - ...
            g.(['fullDataStandardizationMean' name])) ./ scale;
        continue;
    end
    fprintf('%s: %d sites, %d trials; baseline reconstruction %.3g, %.3g\n', ...
        name, numel(sites), numel(trial), aError, cError);
    aLoss = aAccuracy(1) - aAccuracy;
    cLoss = cAccuracy(1) - cAccuracy;
    OUT.(name) = struct('sites', sites, 'attentionScore', aScore, ...
        'colorScore', cScore, 'attentionLabel', A.classLabel(aRows), ...
        'colorLabel', C.classLabel(cRows), 'basis', basis, ...
        'reconstructionError', [aError cError]);
    rows = table(repmat({name}, numel(removed), 1), removed(:), ...
        100 * aAccuracy(:), 100 * cAccuracy(:), ...
        100 * aLoss(:), 100 * cLoss(:), 100 * (aLoss(:) - cLoss(:)), ...
        'VariableNames', {'Area','ComponentsRemoved','AttentionAccuracyPct', ...
        'ColorAccuracyPct','AttentionLossPP','ColorLossPP','ExcessAttentionLossPP'});
    if nRandom > 0
        [rows, aRandom, cRandom] = capsule_gcca_random_control(rows, ...
            aModel, cModel, quartet, nRandom, OUT.randomSeed + a);
        OUT.(name).randomAttentionAccuracy = aRandom;
        OUT.(name).randomColorAccuracy = cRandom;
    end
    summary = [summary; rows]; %#ok<AGROW>
end
if readoutsOnly; return; end
OUT.summary = summary;
fprintf('%d common trials, %d stimuli, %d quartets.\n', ...
    numel(trial), numel(unique(stimulus)), numel(unique(quartet)));
disp(summary);

if ~isfolder(outputDir); mkdir(outputDir); end
stem = fullfile(outputDir, 'Nilson_capsules_GCCA_ablation');
writetable(summary, [stem '.csv']);
save([stem '.mat'], 'OUT');
fig = plot_capsule_gcca_ablation(OUT, areas, 'Nilson');
print(fig, [stem '.png'], '-dpng', '-r175');
print(fig, [stem '.svg'], '-dsvg', '-painters');
close(fig);
end

function result = loadResult(cfg, stem)
data = load(fullfile(cfg.resultsDir, [stem '.mat']), 'OUT');
result = data.OUT;
end

function rows = matchedRows(D, trial, stimulus, quartet)
[found, rows] = ismember(trial, D.trialIndex(:));
assert(all(found));
assert(isequal(D.stimulus(rows), stimulus) && isequal(D.quartet(rows), quartet));
end

function means = groupMeans(X, group, select)
keys = unique(select(:))';
means = zeros(numel(select), size(X, 2));
for key = keys
    use = group == key;
    assert(any(use), 'Missing group %d in original decoder trials.', key);
    means(select == key, :) = repmat(mean(X(use, :), 1, 'omitnan'), ...
        nnz(select == key), 1);
end
end

function [scale, baseline] = readITNormalization(cfg, sites)
addpath(fullfile(cfg.repoRoot, 'core', 'snr'));
G = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), 'Tall_IT', 'RFrange');
S = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
snr = compute_snr_per_color_region(S.R, G.Tall_IT, G.RFrange);
[found, loc] = ismember(sites, G.RFrange(:));
assert(all(found));
scale = snr.sdSpont(loc);
baseline = snr.muSpont(loc);
end

function X = readResponse(cfg, sites, trial, window, scale, offset)
fprintf('Reading original normalized responses for %d sites, %d trials.\n', ...
    numel(sites), numel(trial));
folder = fullfile(cfg.dataRoot, 'Mr Nilson');
info = load(fullfile(folder, 'ObjAtt_lines_MUA_trials.mat'), 'tb');
samples = find(info.tb >= window(1) & info.tb <= window(2));
m = matfile(fullfile(folder, 'ObjAtt_lines_normMUA.mat'));
assert(all(scale > 0 & isfinite(scale)));
X = nan(numel(trial), numel(sites));
siteRange = min(sites):max(sites);
for first = min(trial):64:max(trial)
    use = trial >= first & trial < first + 64;
    if ~any(use); continue; end
    rg = first:min(first + 63, max(trial));
    raw = double(m.normMUA(siteRange, rg, samples));
    avg = mean(raw(sites - siteRange(1) + 1, trial(use) - first + 1, :), ...
        3, 'omitnan');
    X(use, :) = ((avg - offset(:)) ./ scale(:))';
end
end

function [accuracy, score, error0, model] = ablate(D, rows, X, align, scale, basis)
assert(all(isfinite(X(:))) && all(isfinite(align(:))) && all(scale > 0));
weights = align .* D.finalCoefficient(:)';
Z = X ./ scale;
baseScore = sum(X .* weights, 2) + D.finalIntercept;
error0 = max(abs(baseScore - D.finalClassScore(rows)));
assert(error0 < 1e-5, 'Baseline did not reproduce the saved scores: %.4g.', error0);

% Each orthonormal direction contributes a separate term to the projected score.
standardWeights = weights .* scale;
score = subtractDirections(baseScore, Z * basis, standardWeights * basis);
projected = (Z - (Z * basis) * basis') .* scale;
assert(max(abs(sum(projected .* weights, 2) + D.finalIntercept - score(:,end))) < 1e-9);
label = D.classLabel(rows);
assert(isequal(unique(label), [-1; 1]));
accuracy = balancedAccuracy(score, label);
model = struct('Z', Z, 'weights', standardWeights, 'score', baseScore, 'label', label);
end

function score = subtractDirections(baseline, responseAlong, weightAlong)
score = baseline - [zeros(size(baseline)), cumsum(responseAlong .* weightAlong, 2)];
end

function accuracy = balancedAccuracy(score, label)
accuracy = 0.5 * (mean(score(label == 1, :) >= 0, 1) + ...
    mean(score(label == -1, :) < 0, 1));
end
