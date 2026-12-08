function maxRelativeError = Validate_Capsule_AbsPeak_Correction(monkey, correctionPath)
% Compare corrected legacy trials with direct raw-data renormalization.

S = load(correctionPath, 'C');
C = S.C;
assert(strcmpi(char(C.monkey), char(monkey)), ...
    'Correction file belongs to a different monkey.');
cfg = config();
if strcmpi(char(monkey), 'Nilson')
    folder = 'Mr Nilson';
else
    folder = 'Figaro';
end
raw = matfile(fullfile(cfg.dataRoot, folder, 'ObjAtt_lines_MUA_trials.mat'));
old = matfile(fullfile(cfg.dataRoot, folder, 'ObjAtt_lines_normMUA.mat'));
ALLMAT = double(raw.ALLMAT);
dayByTrial = ALLMAT(:, end);
[~, smallestFactors] = sort(abs(C.factor(:)));
[smallSites, ~] = ind2sub(size(C.factor), smallestFactors(1:3));
sites = unique([1; 512; 513; 768; 769; 873; 1024; smallSites(:)]);
samples = [1 100 200 300 400 500 600 700];
rawSize = size(raw, 'ALLMUA');
samples = samples(samples <= rawSize(3));
maxRelativeError = 0;
for j = 1:numel(C.dayIds)
    trials = find(dayByTrial == C.dayIds(j));
    trials = trials(1:3);
    corrected = read_capsule_normMUA_abspeak( ...
        old, sites, trials, samples, C, dayByTrial);
    siteRange = min(sites):max(sites);
    sampleRange = min(samples):max(samples);
    rawValues = double(raw.ALLMUA(siteRange, trials, sampleRange));
    rawValues = rawValues(sites - siteRange(1) + 1, :, ...
        samples - sampleRange(1) + 1);
    expected = bsxfun(@rdivide, bsxfun(@minus, rawValues, ...
        reshape(C.baseline(sites,j), [], 1, 1)), ...
        reshape(C.absScale(sites,j), [], 1, 1));
    errorValues = abs(corrected(:) - expected(:)) ./ ...
        max(1, abs(expected(:)));
    errorValues = errorValues(isfinite(errorValues));
    assert(~isempty(errorValues), 'No finite trials to validate.');
    maxRelativeError = max(maxRelativeError, max(errorValues));
end
assert(maxRelativeError < 1e-5, ...
    'Corrected trials do not match direct raw-data renormalization.');
fprintf('%s: corrected trials match raw renormalization (max relative error %.3g).\n', ...
    monkey, maxRelativeError);
end
