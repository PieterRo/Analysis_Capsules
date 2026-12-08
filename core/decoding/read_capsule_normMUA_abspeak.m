function X = read_capsule_normMUA_abspeak(normalizedMat, sites, trials, samples, C, dayByTrial)
% Read legacy capsule trials with the verified site/day absolute-peak correction.
% C is produced by Build_Capsule_AbsPeak_Correction; dayByTrial is ALLMAT(:,end).

sites = double(sites(:));
trials = double(trials(:)');
samples = double(samples(:)');
assert(~isempty(sites) && ~isempty(trials) && ~isempty(samples), ...
    'Site, trial, and sample selections must be nonempty.');
assert(all(sites >= 1 & sites == floor(sites)) && ...
    all(trials >= 1 & trials == floor(trials)) && ...
    all(samples >= 1 & samples == floor(samples)), ...
    'Invalid site, trial, or sample index.');
assert(all(diff(trials) > 0) && ...
    (numel(trials) <= 2 || all(diff(trials) == trials(2)-trials(1))), ...
    'Trial indices must be regularly spaced for MatFile reads.');
assert(numel(dayByTrial) >= max(trials), 'Missing trial day labels.');
assert(max(sites) <= size(C.factor,1), 'Correction lacks requested site.');
[found, dayColumn] = ismember(dayByTrial(trials), C.dayIds);
assert(all(found), 'Correction lacks a requested recording day.');
scales = C.factor(sites, dayColumn);
assert(all(isfinite(scales(:))), 'Invalid absolute-peak correction factor.');
siteRange = min(sites):max(sites);
sampleRange = min(samples):max(samples);
X = double(normalizedMat.normMUA(siteRange, trials, sampleRange));
X = X(sites - siteRange(1) + 1, :, samples - sampleRange(1) + 1);
X = bsxfun(@times, X, reshape(scales, [numel(sites) numel(trials) 1]));
end
