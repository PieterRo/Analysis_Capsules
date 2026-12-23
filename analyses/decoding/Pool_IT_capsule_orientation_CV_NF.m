function OUT = Pool_IT_capsule_orientation_CV_NF(nilsonBroadFile, figaroBroadFile, ...
        nilsonTimeFile, figaroTimeFile, varargin)
%POOL_IT_CAPSULE_ORIENTATION_CV_NF Pool already cross-validated site metrics.
% Fits remain separate within each monkey. Primary summaries weight sites
% equally; the control uses a weighted median with 50% mass per monkey.

p = inputParser;
p.addParameter('OutputDir', fullfile(pwd, 'tmp', 'it_orientation_pooled'), ...
    @(x) ischar(x) || isstring(x));
p.addParameter('BootstrapSamples', 5000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('BroadBootstrapSamples', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('ClusterPermutations', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 10000 && x == floor(x));
p.addParameter('RandomSeed', 210926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.parse(varargin{:});
opt = p.Results;
files = {char(nilsonBroadFile), char(figaroBroadFile), ...
    char(nilsonTimeFile), char(figaroTimeFile)};
for k = 1:4
    assert(isfile(files{k}), 'Missing %s.', files{k});
end
B = cell(1, 2);
T = cell(1, 2);
names = {'Mr Nilson', 'Figaro'};
n = zeros(1, 2);
for k = 1:2
    loaded = load(files{k}, 'OUT');
    B{k} = loaded.OUT;
    loaded = load(files{k+2}, 'OUT');
    T{k} = loaded.OUT;
    assert(strcmp(B{k}.monkey, names{k}) && strcmp(T{k}.monkey, names{k}), ...
        'Monkey/source order differs.');
    assert(isequal(B{k}.primarySiteIndexGlobal, T{k}.siteIndexGlobal), ...
        'Broad-window and time-course site selections differ.');
    assert(contains(T{k}.uniqueContributionDefinition, 'Held-out'), ...
        'Only held-out cross-validated contributions may be pooled here.');
    n(k) = numel(T{k}.siteIndexGlobal);
    assert(numel(unique(T{k}.siteIndexGlobal)) == n(k));
    assert(isequal(T{k}.targetMinusDistractorUniqueR2, ...
        T{k}.targetUniqueR2 - T{k}.distractorUniqueR2));
    assert(all(isfinite(T{k}.targetUniqueR2(:))) && ...
        all(isfinite(T{k}.distractorUniqueR2(:))));
    assert(T{k}.numFolds == 10 && T{k}.numRepeats == 5);
end
assert(isequal(T{1}.timeWindowsMs, T{2}.timeWindowsMs) && ...
    isequal(T{1}.timeCentersMs, T{2}.timeCentersMs), 'Time bins differ.');
assert(strcmp(T{1}.modelDefinition, T{2}.modelDefinition), 'Models differ.');

monkeyIndex = [ones(n(1), 1); 2 * ones(n(2), 1)];
sites = [double(T{1}.siteIndexGlobal(:)); double(T{2}.siteIndexGlobal(:))];
assert(size(unique([monkeyIndex sites], 'rows'), 1) == sum(n), ...
    'Combined identities must use monkey plus global site ID.');
target = [T{1}.targetUniqueR2; T{2}.targetUniqueR2];
distractor = [T{1}.distractorUniqueR2; T{2}.distractorUniqueR2];
delta = target - distractor;
weights = [repmat(0.5/n(1), n(1), 1); repmat(0.5/n(2), n(2), 1)];
assert(abs(sum(weights(monkeyIndex == 1)) - 0.5) < 1e-12 && ...
    abs(sum(weights(monkeyIndex == 2)) - 0.5) < 1e-12);

summary = pointSummary(target, distractor, delta, []);
equalMonkey = pointSummary(target, distractor, delta, weights);
[summary, equalMonkey] = timeBootstrap(target, distractor, delta, n, ...
    weights, summary, equalMonkey, opt);
clusterOpt = struct('ClusterFormingAlpha', 0.05, 'ClusterAlpha', 0.05, ...
    'ClusterPermutations', opt.ClusterPermutations, 'RandomSeed', opt.RandomSeed);
cluster = positiveClusterSignFlip(delta, T{1}.timeWindowsMs, clusterOpt);

OUT = struct();
OUT.description = ['Pooled cross-validated IT capsule-orientation site ' ...
    'contributions from Nilson and Figaro; fits remain monkey-specific.'];
OUT.sourceFiles = files;
OUT.monkeyNames = names;
OUT.monkeyIndex = monkeyIndex;
OUT.siteIndexGlobal = sites;
OUT.nSitesByMonkey = n;
OUT.nSites = sum(n);
OUT.siteSelection = {T{1}.siteSelection, T{2}.siteSelection};
OUT.siteSelectionCaveat = {T{1}.siteSelectionCaveat, T{2}.siteSelectionCaveat};
OUT.modelDefinition = T{1}.modelDefinition;
OUT.uniqueContributionDefinition = T{1}.uniqueContributionDefinition;
OUT.timeWindowsMs = T{1}.timeWindowsMs;
OUT.timeCentersMs = T{1}.timeCentersMs;
OUT.targetUniqueR2 = target;
OUT.distractorUniqueR2 = distractor;
OUT.targetMinusDistractorUniqueR2 = delta;
OUT.fullR2 = [T{1}.fullR2; T{2}.fullR2];
OUT.summary = summary;
OUT.equalMonkeySummary = equalMonkey;
OUT.equalMonkeySiteWeights = weights;
OUT.equalMonkeyDefinition = ['Weighted median of site outcomes, with each ' ...
    'monkey carrying 0.5 total weight; same within-monkey bootstrap draws.'];
OUT.clusterInference = cluster;
OUT.inferenceScope = ['Site-level summaries conditional on these two ' ...
    'monkeys and their fixed functional inclusion. Site bootstraps retain ' ...
    'the observed sample sizes within each monkey; monkeys are not resampled. ' ...
    'Cluster inference uses the previous site-level sign-flip assumptions.'];
OUT.options = opt;
for name = {'model180', 'model360'}
    field = name{1};
    targetBroad = [B{1}.(field).cvTargetUniqueR2; B{2}.(field).cvTargetUniqueR2];
    distractorBroad = [B{1}.(field).cvDistractorUniqueR2; B{2}.(field).cvDistractorUniqueR2];
    M = struct('siteIndexGlobal', sites, 'monkeyIndex', monkeyIndex, ...
        'cvTargetUniqueR2', targetBroad, 'cvDistractorUniqueR2', distractorBroad, ...
        'cvTargetMinusDistractorUniqueR2', targetBroad - distractorBroad, ...
        'beta', [B{1}.(field).beta; B{2}.(field).beta]);
    M.statistics = broadStatistics(targetBroad, distractorBroad, n, weights, opt);
    OUT.(field) = M;
end
[~, peak] = max(summary.deltaMedian);
OUT.peak = struct('windowMs', OUT.timeWindowsMs(peak, :), ...
    'deltaMedian', summary.deltaMedian(peak), ...
    'deltaBootstrap95CI', summary.deltaBootstrap95CI(:, peak)');
OUT.weightingControlMaxAbsoluteDifference = ...
    max(abs(summary.deltaMedian - equalMonkey.deltaMedian));
outDir = char(opt.OutputDir);
if ~isfolder(outDir)
    mkdir(outDir);
end
OUT.resultFile = fullfile(outDir, 'IT_orientation_CV_pooled_NF.mat');
assert(~isfile(OUT.resultFile), 'Refusing to overwrite %s.', OUT.resultFile);
save(OUT.resultFile, 'OUT', '-v7.3');
fprintf('Pooled %d Nilson + %d Figaro = %d distinct sites.\n', n(1), n(2), sum(n));
fprintf('Peak pooled median T-D %.6f at %g-%g ms.\n', OUT.peak.deltaMedian, OUT.peak.windowMs);
fprintf('Equal-monkey weighted-median control: max time-course difference %.6f.\n', ...
    OUT.weightingControlMaxAbsoluteDifference);
for k = 1:numel(cluster.observed)
    C = cluster.observed(k);
    fprintf('Cluster %g-%g ms: corrected p %.8g; significant %d.\n', ...
        C.startMs, C.endMs, C.correctedP, C.significant);
end
end

function S = pointSummary(target, distractor, delta, weights)
if isempty(weights)
    S.targetMedian = median(target, 1);
    S.distractorMedian = median(distractor, 1);
    S.deltaMedian = median(delta, 1);
else
    S.targetMedian = weightedMedian(target, weights);
    S.distractorMedian = weightedMedian(distractor, weights);
    S.deltaMedian = weightedMedian(delta, weights);
end
end

function value = weightedMedian(data, weights)
[sorted, order] = sort(data, 1);
weights = weights(:) / sum(weights);
orderedWeights = reshape(weights(order), size(order));
cumulative = cumsum(orderedWeights, 1);
row = sum(cumulative < 0.5 - 1e-12, 1) + 1;
index = sub2ind(size(sorted), row, 1:size(sorted, 2));
value = sorted(index);
boundary = abs(cumulative(index) - 0.5) < 1e-12 & row < size(sorted, 1);
value(boundary) = (sorted(index(boundary)) + sorted(index(boundary)+1)) / 2;
end

function [S, E] = timeBootstrap(target, distractor, delta, n, weights, S, E, opt)
rng(opt.RandomSeed + 10000, 'twister');
data = {target, distractor, delta};
keys = {'targetBootstrap95CI', 'distractorBootstrap95CI', 'deltaBootstrap95CI'};
primary = cell(1, 3);
control = cell(1, 3);
for k = 1:3
    primary{k} = zeros(opt.BootstrapSamples, size(target, 2));
    control{k} = primary{k};
end
for b = 1:opt.BootstrapSamples
    rows = [randi(n(1), n(1), 1); n(1) + randi(n(2), n(2), 1)];
    for k = 1:3
        sampled = data{k}(rows, :);
        primary{k}(b, :) = median(sampled, 1);
        control{k}(b, :) = weightedMedian(sampled, weights);
    end
end
for k = 1:3
    S.(keys{k}) = prctile(primary{k}, [2.5 97.5], 1);
    E.(keys{k}) = prctile(control{k}, [2.5 97.5], 1);
end
S.bootstrapSamples = opt.BootstrapSamples;
S.bootstrapUnit = 'Sites sampled within each monkey; complete paired time trajectories retained.';
E.bootstrapSamples = opt.BootstrapSamples;
E.bootstrapUnit = S.bootstrapUnit;
end

function S = broadStatistics(target, distractor, n, weights, opt)
delta = target - distractor;
assert(all(isfinite(delta)) && numel(delta) == sum(n));
S = struct('nSites', numel(delta), 'targetMedian', median(target), ...
    'distractorMedian', median(distractor), 'differenceMedian', median(delta), ...
    'signrankP', signrank(target, distractor), ...
    'equalMonkeyDifferenceMedian', weightedMedian(delta, weights));
rng(opt.RandomSeed + 30000, 'twister');
boot = zeros(opt.BroadBootstrapSamples, 2);
for b = 1:opt.BroadBootstrapSamples
    rows = [randi(n(1), n(1), 1); n(1) + randi(n(2), n(2), 1)];
    boot(b, :) = [median(delta(rows)), weightedMedian(delta(rows), weights)];
end
S.differenceBootstrap95CI = prctile(boot(:, 1), [2.5 97.5]);
S.equalMonkeyDifferenceBootstrap95CI = prctile(boot(:, 2), [2.5 97.5]);
end

function C = positiveClusterSignFlip(delta, timeWindows, opt)
nSites = size(delta, 1);
observedT = oneSampleT(delta);
threshold = tinv(1 - opt.ClusterFormingAlpha, nSites - 1);
[starts, ends, masses] = findPositiveClusters(observedT, threshold);

rng(opt.RandomSeed + 20000, 'twister');
maxMassNull = zeros(opt.ClusterPermutations, 1);
for permutation = 1:opt.ClusterPermutations
    signs = 2 * (rand(nSites, 1) >= 0.5) - 1;
    permutedT = oneSampleT(delta .* signs);
    [~, ~, permutedMasses] = findPositiveClusters(permutedT, threshold);
    if ~isempty(permutedMasses)
        maxMassNull(permutation) = max(permutedMasses);
    end
end

template = struct('startBin', [], 'endBin', [], 'startMs', [], ...
    'endMs', [], 'mass', [], 'correctedP', [], 'significant', []);
observed = repmat(template, numel(starts), 1);
for index = 1:numel(starts)
    observed(index).startBin = starts(index);
    observed(index).endBin = ends(index);
    observed(index).startMs = timeWindows(starts(index), 1);
    observed(index).endMs = timeWindows(ends(index), 2);
    observed(index).mass = masses(index);
    observed(index).correctedP = ...
        (1 + nnz(maxMassNull >= masses(index))) / ...
        (opt.ClusterPermutations + 1);
    observed(index).significant = ...
        observed(index).correctedP < opt.ClusterAlpha;
end

C = struct();
C.test = ['One-sided one-sample t cluster-mass sign-flip test; each ' ...
    'site receives one sign across its complete 70-bin trajectory.'];
C.clusterFormingAlpha = opt.ClusterFormingAlpha;
C.clusterFormingThresholdT = threshold;
C.familywiseAlpha = opt.ClusterAlpha;
C.permutations = opt.ClusterPermutations;
C.observedT = observedT;
C.observed = observed;
C.maxPositiveClusterMassNull = maxMassNull;
C.hasSignificantPrestimulusCluster = any(arrayfun(@(x) ...
    x.significant && x.endMs <= 0, observed));
C.hasSignificantClusterOverlappingPrestimulus = any(arrayfun(@(x) ...
    x.significant && x.startMs < 0, observed));
end

function statistic = oneSampleT(data)
n = size(data, 1);
standardError = std(data, 0, 1) / sqrt(n);
statistic = mean(data, 1) ./ standardError;
statistic(~isfinite(statistic)) = 0;
end

function [starts, ends, masses] = findPositiveClusters(statistic, threshold)
mask = statistic > threshold;
transitions = diff([false mask false]);
starts = find(transitions == 1);
ends = find(transitions == -1) - 1;
masses = zeros(size(starts));
for index = 1:numel(starts)
    masses(index) = sum(statistic(starts(index):ends(index)));
end
end
