function OUT = Compare_attention_rotation_compatibility_lower_groups_N(varargin)
%COMPARE_ATTENTION_ROTATION_COMPATIBILITY_LOWER_GROUPS_N Compare lower sites.
%
% Tests whether the 300-500 ms V1/V4-IT compatibility slope differs
% between lower-area sites with significant versus non-significant
% attentional modulation. Group labels are permuted at the lower-site level.

p = inputParser;
p.addParameter('NumPermutations', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('NumBootstraps', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 170926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
significantData = load(fullfile(cfg.resultsDir, ...
    'Attention_rotation_compatibility_noise_V1_V4_IT_300to500ms_N.mat'), ...
    'OUT');
nonsignificantData = load(fullfile(cfg.resultsDir, ...
    ['Attention_rotation_compatibility_noise_V1_V4_IT_300to500ms_' ...
    'lowerAttentionNonsignificant_N.mat']), 'OUT');
v1AttentionData = load(fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_3bin_timeIdx3.mat'), 'OUT');
v4AttentionData = load(fullfile(cfg.resultsDir, ...
    'OUT_attention_modulation_V4_N_3bin_timeIdx3.mat'), 'OUT');

S = significantData.OUT;
N = nonsignificantData.OUT;
assert(isequal(double(S.responseWindow), [300 500]) && ...
    isequal(double(N.responseWindow), [300 500]), ...
    'Both source analyses must use the 300-500 ms window.');
assert(isequal(double(S.selectedITSites(:)), ...
    double(N.selectedITSites(:))), ...
    'The two analyses do not use the same IT sites.');

attention = {v1AttentionData.OUT, v4AttentionData.OUT};
areaNames = {'V1', 'V4'};
result = repmat(struct(), 2, 1);
for area = 1:2
    fprintf('Comparing %s lower-area attention groups.\n', areaNames{area});
    sig = siteSufficientStatistics(S.area(area).condition);
    nonsig = siteSufficientStatistics(N.area(area).condition);
    assert(isempty(intersect(sig.sites, nonsig.sites)), ...
        '%s site groups overlap.', areaNames{area});

    sites = [sig.sites; nonsig.sites];
    A = cat(3, sig.A, nonsig.A);
    b = [sig.b, nonsig.b];
    nSig = numel(sig.sites);
    nNonsig = numel(nonsig.sites);
    isSignificant = [true(nSig, 1); false(nNonsig, 1)];
    betaSig = solveFromCounts(A, b, double(isSignificant));
    betaNonsig = solveFromCounts(A, b, double(~isSignificant));
    observedDelta = betaSig(3) - betaNonsig(3);
    assert(abs(betaSig(3) - S.area(area).fit.beta(3)) < 1e-8 && ...
        abs(betaNonsig(3) - N.area(area).fit.beta(3)) < 1e-8, ...
        'Sufficient-statistic reconstruction failed for %s.', areaNames{area});

    rng(opt.RandomSeed + area, 'twister');
    nullDelta = nan(opt.NumPermutations, 1);
    timer = tic;
    lastReport = 0;
    for permutation = 1:opt.NumPermutations
        shuffled = randperm(nSig + nNonsig, nSig);
        group = false(nSig + nNonsig, 1);
        group(shuffled) = true;
        permSig = solveFromCounts(A, b, double(group));
        permNonsig = solveFromCounts(A, b, double(~group));
        nullDelta(permutation) = permSig(3) - permNonsig(3);
        elapsed = toc(timer);
        if elapsed - lastReport >= 20 || permutation == opt.NumPermutations
            remaining = elapsed * (opt.NumPermutations / permutation - 1);
            fprintf('  Label permutations %d/%d; ETA %.0f s.\n', ...
                permutation, opt.NumPermutations, remaining);
            lastReport = elapsed;
        end
    end
    deltaP = (1 + nnz(abs(nullDelta) >= abs(observedDelta))) / ...
        (opt.NumPermutations + 1);

    bootSig = nan(opt.NumBootstraps, 1);
    bootNonsig = nan(opt.NumBootstraps, 1);
    bootDelta = nan(opt.NumBootstraps, 1);
    for bootstrap = 1:opt.NumBootstraps
        sigCounts = accumarray(randi(nSig, nSig, 1), 1, [nSig 1]);
        nonsigCounts = accumarray(randi(nNonsig, nNonsig, 1), 1, ...
            [nNonsig 1]);
        groupSig = solveFromCounts(sig.A, sig.b, sigCounts);
        groupNonsig = solveFromCounts(nonsig.A, nonsig.b, nonsigCounts);
        bootSig(bootstrap) = groupSig(3);
        bootNonsig(bootstrap) = groupNonsig(3);
        bootDelta(bootstrap) = groupSig(3) - groupNonsig(3);
    end

    localSites = sites;
    if area == 2
        localSites = sites - 512;
    end
    attentionDprime = double(attention{area}.dprime(localSites));
    assert(all(isfinite(attentionDprime)), ...
        'A selected %s site lacks a finite attention d-prime.', areaNames{area});
    zDprime = (attentionDprime - mean(attentionDprime)) ./ ...
        std(attentionDprime);
    moderator = solveModeration(A, b, zDprime, ones(size(zDprime)));
    observedModerator = moderator(6);
    nullModerator = nan(opt.NumPermutations, 1);
    for permutation = 1:opt.NumPermutations
        shuffledDprime = zDprime(randperm(numel(zDprime)));
        fit = solveModeration(A, b, shuffledDprime, ...
            ones(size(shuffledDprime)));
        nullModerator(permutation) = fit(6);
    end
    moderatorP = (1 + nnz(abs(nullModerator) >= ...
        abs(observedModerator))) / (opt.NumPermutations + 1);
    bootModerator = nan(opt.NumBootstraps, 1);
    for bootstrap = 1:opt.NumBootstraps
        index = randi(numel(sites), numel(sites), 1);
        counts = accumarray(index, 1, [numel(sites) 1]);
        fit = solveModeration(A, b, zDprime, counts);
        bootModerator(bootstrap) = fit(6);
    end

    result(area).name = areaNames{area};
    result(area).sites = sites;
    result(area).isSignificant = isSignificant;
    result(area).attentionDprime = attentionDprime;
    result(area).nSignificant = nSig;
    result(area).nNonsignificant = nNonsig;
    result(area).betaSignificant = betaSig(3);
    result(area).betaNonsignificant = betaNonsig(3);
    result(area).betaSignificantCI = percentile(bootSig, [2.5 97.5]);
    result(area).betaNonsignificantCI = ...
        percentile(bootNonsig, [2.5 97.5]);
    result(area).deltaBeta = observedDelta;
    result(area).deltaBetaCI = percentile(bootDelta, [2.5 97.5]);
    result(area).deltaPermutationP = deltaP;
    result(area).nullDelta = nullDelta;
    result(area).dprimeModerator = observedModerator;
    result(area).dprimeModeratorCI = ...
        percentile(bootModerator, [2.5 97.5]);
    result(area).dprimeModeratorPermutationP = moderatorP;
    fprintf(['  %s delta beta %.5f, label-permutation p %.4g; ' ...
        'd-prime moderator %.5f, p %.4g.\n'], areaNames{area}, ...
        observedDelta, deltaP, observedModerator, moderatorP);
end

deltaP = arrayfun(@(x) x.deltaPermutationP, result)';
moderatorP = arrayfun(@(x) x.dprimeModeratorPermutationP, result)';
deltaHolmP = holmAdjust(deltaP);
moderatorHolmP = holmAdjust(moderatorP);
for area = 1:2
    result(area).deltaHolmP = deltaHolmP(area);
    result(area).dprimeModeratorHolmP = moderatorHolmP(area);
end

summary = makeSummary(result);
OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.ITSelection = S.selectionDefinition;
OUT.groupDefinition = ['Significant: lower-area p(T-D)<0.05 and T>D; ' ...
    'non-significant: lower-area p(T-D)>=0.05.'];
OUT.primaryTest = ['Difference in compatibility beta; group labels shuffled ' ...
    'at the lower-area site level with group sizes fixed.'];
OUT.secondaryTest = ['Compatibility-slope moderation by standardized ' ...
    'attention d-prime; d-prime values shuffled at the lower-site level.'];
OUT.inferenceScope = ['IT sites are fixed; bootstrap confidence intervals ' ...
    'resample lower-area sites within groups.'];
OUT.options = opt;
OUT.area = result;
OUT.summary = summary;

stem = ['Attention_rotation_compatibility_lower_group_difference_' ...
    '300to500ms_N'];
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, opt);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    if ~isempty(fig)
        set(fig, 'PaperUnits', 'inches', ...
            'PaperPosition', [0 0 11.5 5.8], 'PaperSize', [11.5 5.8]);
        print(fig, OUT.figureFile, '-dpng', '-r220');
        print(fig, OUT.figurePdf, '-dpdf', '-painters');
    end
    fprintf('Saved %s\nSaved %s\n', OUT.resultFile, OUT.summaryFile);
    if ~isempty(fig)
        fprintf('Saved %s\nSaved %s\n', OUT.figureFile, OUT.figurePdf);
    end
end
if ~isempty(fig) && ~opt.Visible
    close(fig);
elseif ~isempty(fig)
    OUT.figure = fig;
end
end

function S = siteSufficientStatistics(condition)
T = condition.data;
y = double(T.residualProduct);
X = [double(T.rfRole), double(T.itAlignment), double(T.compatibility)];
w = double(T.nTrials);
pair = double(T.pairID);
[yc, Xc] = withinPairCenter(y, X, w, pair);
sites = unique(double(T.lowerSite));
A = zeros(3, 3, numel(sites));
b = zeros(3, numel(sites));
for index = 1:numel(sites)
    use = double(T.lowerSite) == sites(index);
    weightedX = Xc(use, :) .* w(use);
    A(:, :, index) = Xc(use, :)' * weightedX;
    b(:, index) = Xc(use, :)' * (w(use) .* yc(use));
end
S = struct('sites', sites, 'A', A, 'b', b);
end

function [yc, Xc] = withinPairCenter(y, X, w, pair)
nPair = max(pair);
sumWeight = accumarray(pair, w, [nPair 1], @sum, 0);
meanY = accumarray(pair, w .* y, [nPair 1], @sum, 0) ./ sumWeight;
yc = y - meanY(pair);
Xc = nan(size(X));
for column = 1:size(X, 2)
    meanX = accumarray(pair, w .* X(:, column), ...
        [nPair 1], @sum, 0) ./ sumWeight;
    Xc(:, column) = X(:, column) - meanX(pair);
end
end

function beta = solveFromCounts(A, b, counts)
counts = double(counts(:));
normalMatrix = sum(A .* reshape(counts, 1, 1, []), 3);
normalVector = b * counts;
beta = normalMatrix \ normalVector;
end

function beta = solveModeration(A, b, z, counts)
z = double(z(:));
counts = double(counts(:));
A0 = sum(A .* reshape(counts, 1, 1, []), 3);
A1 = sum(A .* reshape(counts .* z, 1, 1, []), 3);
A2 = sum(A .* reshape(counts .* z.^2, 1, 1, []), 3);
b0 = b * counts;
b1 = b * (counts .* z);
beta = [A0 A1; A1 A2] \ [b0; b1];
end

function q = percentile(x, requested)
x = sort(double(x(isfinite(x))));
assert(~isempty(x), 'Cannot compute a percentile of an empty vector.');
q = nan(size(requested));
for index = 1:numel(requested)
    position = 1 + (numel(x) - 1) * requested(index) / 100;
    lower = floor(position);
    upper = ceil(position);
    fraction = position - lower;
    q(index) = x(lower) * (1 - fraction) + x(upper) * fraction;
end
end

function adjusted = holmAdjust(pValue)
[sorted, order] = sort(double(pValue(:)));
m = numel(sorted);
sortedAdjusted = zeros(m, 1);
for index = 1:m
    sortedAdjusted(index) = min(1, (m - index + 1) * sorted(index));
end
sortedAdjusted = cummax(sortedAdjusted);
adjusted = nan(m, 1);
adjusted(order) = sortedAdjusted;
end

function T = makeSummary(result)
Area = string({result.name})';
NSignificant = [result.nSignificant]';
NNonsignificant = [result.nNonsignificant]';
BetaSignificant = [result.betaSignificant]';
BetaSignificantCILow = arrayfun(@(x) x.betaSignificantCI(1), result);
BetaSignificantCIHigh = arrayfun(@(x) x.betaSignificantCI(2), result);
BetaNonsignificant = [result.betaNonsignificant]';
BetaNonsignificantCILow = ...
    arrayfun(@(x) x.betaNonsignificantCI(1), result);
BetaNonsignificantCIHigh = ...
    arrayfun(@(x) x.betaNonsignificantCI(2), result);
DeltaBeta = [result.deltaBeta]';
DeltaBetaCILow = arrayfun(@(x) x.deltaBetaCI(1), result);
DeltaBetaCIHigh = arrayfun(@(x) x.deltaBetaCI(2), result);
DeltaPermutationP = [result.deltaPermutationP]';
DeltaHolmP = [result.deltaHolmP]';
DprimeModerator = [result.dprimeModerator]';
DprimeModeratorCILow = ...
    arrayfun(@(x) x.dprimeModeratorCI(1), result);
DprimeModeratorCIHigh = ...
    arrayfun(@(x) x.dprimeModeratorCI(2), result);
DprimeModeratorPermutationP = ...
    [result.dprimeModeratorPermutationP]';
DprimeModeratorHolmP = [result.dprimeModeratorHolmP]';
T = table(Area, NSignificant, NNonsignificant, BetaSignificant, ...
    BetaSignificantCILow, BetaSignificantCIHigh, BetaNonsignificant, ...
    BetaNonsignificantCILow, BetaNonsignificantCIHigh, DeltaBeta, ...
    DeltaBetaCILow, DeltaBetaCIHigh, DeltaPermutationP, DeltaHolmP, ...
    DprimeModerator, DprimeModeratorCILow, DprimeModeratorCIHigh, ...
    DprimeModeratorPermutationP, DprimeModeratorHolmP);
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Position', [100 100 1150 580], ...
    'Visible', visibility);
colors = [0.80 0.25 0.13; 0.26 0.48 0.72];
for area = 1:2
    R = OUT.area(area);
    ax = subplot(1, 2, area);
    hold(ax, 'on');
    beta = [R.betaSignificant R.betaNonsignificant];
    ci = [R.betaSignificantCI; R.betaNonsignificantCI];
    for group = 1:2
        errorbar(ax, group, beta(group), ...
            beta(group) - ci(group, 1), ci(group, 2) - beta(group), ...
            'o', 'Color', colors(group, :), ...
            'MarkerFaceColor', colors(group, :), ...
            'MarkerEdgeColor', 'w', 'MarkerSize', 11, ...
            'LineWidth', 2.2, 'CapSize', 14);
    end
    yline(ax, 0, ':', 'Color', [0.48 0.50 0.51]);
    xlim(ax, [0.5 2.5]);
    xticks(ax, [1 2]);
    xticklabels(ax, {sprintf('p < 0.05 (N=%d)', R.nSignificant), ...
        sprintf('p >= 0.05 (N=%d)', R.nNonsignificant)});
    ylabel(ax, 'Compatibility beta');
    title(ax, sprintf(['%s-IT: delta beta = %.4f\n' ...
        'site-label permutation p = %.3g (Holm %.3g)'], ...
        R.name, R.deltaBeta, R.deltaPermutationP, R.deltaHolmP));
    text(ax, 1.5, min(ylim(ax)) + 0.08 * range(ylim(ax)), ...
        sprintf(['Continuous d-prime moderation: %.4f per SD\n' ...
        'p = %.3g (Holm %.3g)'], R.dprimeModerator, ...
        R.dprimeModeratorPermutationP, R.dprimeModeratorHolmP), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 10, 'Color', [0.25 0.27 0.28]);
    grid(ax, 'on');
    box(ax, 'off');
    set(ax, 'FontSize', 12, 'Layer', 'top');
end
sgtitle(fig, 'Compatibility by lower-area attention modulation, 300-500 ms', ...
    'FontSize', 18, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.08 0.015 0.84 0.05], ...
    'String', sprintf(['Points = compatibility beta; whiskers = 95%% ' ...
    'lower-site bootstrap CI. Group labels shuffled by site (%d ' ...
    'permutations); the same 60 rotational IT sites are fixed.'], ...
    OUT.options.NumPermutations), 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 11, ...
    'Color', [0.25 0.27 0.28]);
end
