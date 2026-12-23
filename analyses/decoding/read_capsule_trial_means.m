function X = read_capsule_trial_means(path, sites, trial, samples)
% Average the requested window without loading the full trial data file.
m = matfile(path);
X = nan(numel(trial), numel(sites));
cols = sites - min(sites) + 1;
for first = min(trial):64:max(trial)
    use = trial >= first & trial < first + 64;
    if ~any(use); continue; end
    chunk = first:min(first + 63, max(trial));
    raw = m.normMUA(min(sites):max(sites), chunk, samples);
    X(use,:) = mean(double(raw(cols, trial(use)-first+1, :)), 3, 'omitnan')';
end
end
