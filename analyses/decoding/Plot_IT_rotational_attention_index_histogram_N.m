function OUT = Plot_IT_rotational_attention_index_histogram_N(varargin)
%PLOT_IT_ROTATIONAL_ATTENTION_INDEX_HISTOGRAM_N IT direction-attention index.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('DirectionHalfWidthDeg', 30, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 90);
p.addParameter('MinQuartets', 8, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('ResponseThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('TopKQuartets', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('IndexClip', 2, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('NumBins', 30, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 5 && x == floor(x));
p.addParameter('EpsilonDenominator', 1e-6, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
rotationFile = fullfile(cfg.resultsDir, ...
    ['Attention_rotation_compatibility_noise_V1_V4_IT_' ...
    '300to500ms_ITfunctional_N.mat']);
responseFile = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
geometryFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
attentionGeometryFile = fullfile(cfg.matDir, ...
    'Attention_TargetSide_DistanceControl_IT_N.mat');
assert(isfile(rotationFile), 'Missing %s.', rotationFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(attentionGeometryFile), 'Missing %s.', attentionGeometryFile);

rotationData = load(rotationFile, 'OUT');
responseData = load(responseFile, 'R');
geometryData = load(geometryFile, 'Tall_IT', 'RFrange');
attentionGeometry = load(attentionGeometryFile, 'OUT');

rotation = rotationData.OUT.ITRotation;
R = responseData.R;
Tall = geometryData.Tall_IT;
sites = double(geometryData.RFrange(:));
nSites = numel(sites);
assert(nSites == 256 && isequal(double(rotation.siteIndexGlobal(:)), sites), ...
    'Expected the all-site IT rotation fit in Tall_IT row order.');
assert(size(R.meanAct, 2) == 384 && numel(Tall) == 384, ...
    'Expected 384 stimuli in response and IT geometry data.');

lateWindow = find(all(abs(double(R.timeWindows) - [300 500]) < 1e-9, 2), 1);
earlyWindow = find(all(abs(double(R.timeWindows) - [40 240]) < 1e-9, 2), 1);
assert(~isempty(lateWindow) && ~isempty(earlyWindow), ...
    'Expected 40-240 and 300-500 ms response windows.');

snr = compute_snr_per_color_region(R, Tall, sites);
baseline = double(snr.muSpont(:));
scale = max([double(snr.muYellowEarly(:)), ...
    double(snr.muYellowLate(:)), double(snr.muPurpleEarly(:)), ...
    double(snr.muPurpleLate(:))], [], 2) - baseline;
scale(~isfinite(scale) | scale <= 0) = NaN;

lateResponse = reshape(double(R.meanAct(sites, :, lateWindow)), ...
    nSites, 384);
lateResponse = (lateResponse - baseline) ./ scale;
earlyResponse = reshape(double(R.meanAct(sites, :, earlyWindow)), ...
    nSites, 384);

thetaA = double(attentionGeometry.OUT.QuartetTable.targetDirDeg(:));
assert(numel(thetaA) == 96, 'Expected one target direction per quartet.');
preference = double(rotation.preferenceDeg(:));
pValue = double(rotation.pValue(:));
nTrials = double(R.nTrials);

preferredMean = nan(nSites, 1);
oppositeMean = nan(nSites, 1);
attentionIndex = nan(nSites, 1);
nQuartetsUsed = zeros(nSites, 1);
for site = 1:nSites
    if ~isfinite(preference(site))
        continue;
    end
    if isvector(nTrials)
        siteTrials = double(nTrials(:))';
    else
        siteTrials = double(nTrials(sites(site), :));
    end
    errorDeg = angleDifference(thetaA, preference(site));
    pairAPreferred = abs(errorDeg) <= opt.DirectionHalfWidthDeg;
    pairBPreferred = abs(abs(errorDeg) - 180) <= ...
        opt.DirectionHalfWidthDeg;
    [preferredMean(site), oppositeMean(site), nQuartetsUsed(site)] = ...
        conditionMeans(lateResponse(site, :), siteTrials, ...
        pairAPreferred, pairBPreferred);
    denominator = abs((preferredMean(site) + oppositeMean(site)) / 2);
    if isfinite(denominator)
        denominator = max(denominator, opt.EpsilonDenominator);
        attentionIndex(site) = ...
            (preferredMean(site) - oppositeMean(site)) / denominator;
    end
end

topKAbsQuartetEarly = earlyResponsiveness(earlyResponse, nTrials, ...
    sites, baseline, double(snr.sdSpont(:)), opt.TopKQuartets);
validFit = isfinite(preference) & isfinite(pValue);
responsive = isfinite(topKAbsQuartetEarly) & ...
    topKAbsQuartetEarly > opt.ResponseThreshold;
enoughQuartets = nQuartetsUsed >= opt.MinQuartets;
included = validFit & responsive & enoughQuartets & ...
    isfinite(attentionIndex);
significant = included & pValue < opt.Alpha;

allRaw = attentionIndex(included);
significantRaw = attentionIndex(significant);
allShown = max(min(allRaw, opt.IndexClip), -opt.IndexClip);
significantShown = max(min(significantRaw, opt.IndexClip), -opt.IndexClip);

fprintf('IT rotational attention-index histogram (Nilson)\n');
fprintf('  Valid rotational fits: %d / %d.\n', nnz(validFit), nSites);
fprintf('  Early responsive (top-%d abs > %.2f): %d / %d.\n', ...
    opt.TopKQuartets, opt.ResponseThreshold, nnz(responsive), nSites);
fprintf('  Included after all gates: %d / %d.\n', nnz(included), nSites);
fprintf('  Significant rotation (p < %.3f): %d / %d included.\n', ...
    opt.Alpha, nnz(significant), nnz(included));
fprintf('  Median index: all %.3f; significant %.3f.\n', ...
    median(allRaw, 'omitnan'), median(significantRaw, 'omitnan'));
fprintf('  Values clipped for display: all %d; significant %d.\n', ...
    nnz(abs(allRaw) > opt.IndexClip), ...
    nnz(abs(significantRaw) > opt.IndexClip));

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = makeFigure(allShown, significantShown, opt, visibility);

stem = 'IT_rotational_attention_index_histogram_300to500ms_N';
OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.earlyResponsivenessWindow = [40 240];
OUT.globalSites = sites;
OUT.preferenceDeg = preference;
OUT.rotationPValue = pValue;
OUT.preferredMean = preferredMean;
OUT.oppositeMean = oppositeMean;
OUT.attentionIndex = attentionIndex;
OUT.nQuartetsUsed = nQuartetsUsed;
OUT.topKAbsQuartetEarly = topKAbsQuartetEarly;
OUT.validFit = validFit;
OUT.responsive = responsive;
OUT.included = included;
OUT.significant = significant;
OUT.options = opt;
OUT.indexDefinition = ['(preferred - opposite) / abs(mean(preferred, ' ...
    'opposite)), using equally weighted quartet means after spontaneous ' ...
    'baseline subtraction and established per-site response scaling.'];
OUT.conditionDefinition = sprintf(['Preferred and opposite conditions ' ...
    'fall within +/-%g degrees of the fitted target-direction preference ' ...
    'or its 180-degree opposite. The two colors are averaged equally ' ...
    'within each quartet.'], opt.DirectionHalfWidthDeg);
OUT.significanceDefinition = ['Uncorrected p-value from the weighted ' ...
    'nested F-test for adding target-direction sine and cosine terms; RF ' ...
    'proximity is included as a covariate only when an RF center exists.'];
OUT.selectionDefinition = sprintf(['Finite rotational fit, at least %d ' ...
    'selected quartets, and early top-%d absolute quartet response > %.2f. ' ...
    'No RF-center criterion is imposed.'], opt.MinQuartets, ...
    opt.TopKQuartets, opt.ResponseThreshold);
OUT.circularityCaveat = ['The preferred direction and descriptive index ' ...
    'are estimated from the same 300-500 ms responses, so the index ' ...
    'distribution is expected to be shifted positively.'];
OUT.sourceFiles = {rotationFile, responseFile, geometryFile, ...
    attentionGeometryFile};
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

if opt.SaveOutputs
    save(OUT.resultFile, 'OUT');
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10.5 6.8], ...
        'PaperSize', [10.5 6.8]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\n', OUT.resultFile, ...
        OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
end

function [preferred, opposite, nUsed] = conditionMeans( ...
        response, nTrials, pairAPreferred, pairBPreferred)
preferredByQuartet = nan(numel(pairAPreferred), 1);
oppositeByQuartet = nan(numel(pairAPreferred), 1);
for quartet = find(pairAPreferred(:) | pairBPreferred(:))'
    members = quartetMembers(quartet);
    if any(~isfinite(response(members))) || any(nTrials(members) <= 0)
        continue;
    end
    pairA = members([1 3]);
    pairB = members([2 4]);
    if pairAPreferred(quartet)
        preferredByQuartet(quartet) = mean(response(pairA));
        oppositeByQuartet(quartet) = mean(response(pairB));
    else
        preferredByQuartet(quartet) = mean(response(pairB));
        oppositeByQuartet(quartet) = mean(response(pairA));
    end
end
use = isfinite(preferredByQuartet) & isfinite(oppositeByQuartet);
nUsed = nnz(use);
preferred = mean(preferredByQuartet(use), 'omitnan');
opposite = mean(oppositeByQuartet(use), 'omitnan');
end

function score = earlyResponsiveness(response, nTrialsAll, globalSites, ...
        baseline, noiseSD, topK)
nSites = size(response, 1);
score = nan(nSites, 1);
for site = 1:nSites
    if ~(isfinite(noiseSD(site)) && noiseSD(site) > 0)
        continue;
    end
    if isvector(nTrialsAll)
        nTrials = double(nTrialsAll(:))';
    else
        nTrials = double(nTrialsAll(globalSites(site), :));
    end
    quartetResponse = nan(96, 1);
    for quartet = 1:96
        members = quartetMembers(quartet);
        use = isfinite(response(site, members)) & ...
            isfinite(nTrials(members)) & nTrials(members) > 0;
        if any(use)
            weight = nTrials(members(use));
            quartetResponse(quartet) = ...
                sum(weight .* response(site, members(use))) / sum(weight);
        end
    end
    values = abs((quartetResponse - baseline(site)) / noiseSD(site));
    values = sort(values(isfinite(values)), 'descend');
    if ~isempty(values)
        score(site) = mean(values(1:min(topK, numel(values))));
    end
end
end

function members = quartetMembers(quartet)
block = floor((quartet - 1) / 2);
if mod(quartet, 2) == 1
    offsets = [1 2 5 6];
else
    offsets = [3 4 7 8];
end
members = 8 * block + offsets;
end

function difference = angleDifference(angle, reference)
difference = mod(angle - reference + 180, 360) - 180;
end

function fig = makeFigure(allValues, significantValues, opt, visibility)
fig = figure('Color', 'w', 'Position', [80 80 1150 740], ...
    'Visible', visibility, 'Name', 'IT rotational attention index', ...
    'NumberTitle', 'off');
ax = axes('Parent', fig, 'Position', [0.11 0.18 0.84 0.70]);
hold(ax, 'on');
edges = linspace(-opt.IndexClip, opt.IndexClip, opt.NumBins + 1);
hAll = histogram(ax, allValues, edges, 'FaceColor', [0.78 0.80 0.80], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.95);
hSignificant = histogram(ax, significantValues, edges, ...
    'FaceColor', [0.10 0.58 0.30], 'EdgeColor', 'none', ...
    'FaceAlpha', 0.90);
xline(ax, 0, '-', 'Color', [0.32 0.34 0.35], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
xlabel(ax, 'Rotational attention index', 'FontSize', 17, ...
    'FontWeight', 'bold');
ylabel(ax, 'Number of IT sites', 'FontSize', 17, ...
    'FontWeight', 'bold');
title(ax, {'IT rotational attention effects, 300-500 ms', ...
    'Preferred target direction versus the opposite direction'}, ...
    'FontSize', 20, 'FontWeight', 'bold');
legend(ax, [hAll hSignificant], ...
    {sprintf('All responsive sites (N=%d)', numel(allValues)), ...
    sprintf('Significant rotation, p < %.2f (N=%d)', ...
    opt.Alpha, numel(significantValues))}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', 14);
grid(ax, 'on');
ax.GridAlpha = 0.14;
ax.LineWidth = 1.1;
ax.FontSize = 14;
ax.Box = 'off';
xlim(ax, [-opt.IndexClip opt.IndexClip]);
annotation(fig, 'textbox', [0.10 0.035 0.86 0.075], ...
    'String', sprintf(['Index = (preferred - opposite) / |mean|; ' ...
    'preferred = +/-%.0f deg around the fitted axis. Gray: all sites ' ...
    'passing the early response criterion. Green: uncorrected rotational ' ...
    'F-test p < %.2f. The fitted axis and index use the same late window.'], ...
    opt.DirectionHalfWidthDeg, opt.Alpha), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11.5, 'Color', [0.30 0.32 0.33]);
end
