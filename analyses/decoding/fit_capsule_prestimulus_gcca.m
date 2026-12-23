function [coefficient, eigenvalue, info, Z] = fit_capsule_prestimulus_gcca( ...
        folder, dayColumn, trial, sites, scale, ridge, nComponents, correction)
% Fit block-centered prestimulus activity in the same site units as late GCCA.
window = [-200 0];
log = load(fullfile(folder, 'ObjAtt_lines_MUA_trials.mat'), 'ALLMAT', 'tb');
samples = find(log.tb >= window(1) & log.tb < window(2));
assert(~isempty(samples));
day = double(log.ALLMAT(trial,dayColumn));
assert(all(isfinite(day)));
[days,~,block] = unique(day);
counts = accumarray(block, 1);
assert(all(counts >= 2));
allSites = sort(vertcat(sites{:}));
assert(numel(unique(allSites)) == numel(allSites));
fprintf('Reading prestimulus means: %d sites, %d trials, sampled %g to %g ms.\n', ...
    numel(allSites), numel(trial), log.tb(samples(1)), log.tb(samples(end)));
raw = read_capsule_trial_means(fullfile(folder, 'ObjAtt_lines_normMUA.mat'), ...
    allSites, trial, samples);
Z = cell(size(sites));
for a = 1:numel(sites)
    [found, col] = ismember(sites{a}, allSites);
    assert(all(found));
    X = raw(:,col);
    if a == 3 && ~isempty(correction)
        [found, corrCol] = ismember(day, correction.dayIds);
        assert(all(found));
        X = X .* double(correction.factor(sites{a},corrCol))';
    end
    s = scale{a}(:)';
    assert(all(isfinite(X(:))) && all(isfinite(s) & s > 0));
    for k = 1:numel(days)
        use = block == k;
        X(use,:) = X(use,:) - mean(X(use,:), 1);
    end
    Z{a} = X ./ s;
end
if nComponents > 0
    [coefficient, eigenvalue] = fit_capsule_ridge_gcca(Z, ridge, nComponents);
else
    coefficient = [];
    eigenvalue = [];
end
info = struct('window',window, 'sampledWindow',log.tb(samples([1 end])), ...
    'day',day, 'blocks',days, 'trialsPerBlock',counts, ...
    'centering','Recording-block means only', ...
    'scale','Same site scaling as the late ablation');
end
