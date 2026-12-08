function C = Build_Capsule_AbsPeak_Correction(monkey, outputDir)
% Reproduce the original site/day normalization and save only scale factors.
% The large trial files are read-only; no normalized trial array is copied.

if nargin < 1 || isempty(monkey)
    error('Specify ''Nilson'' or ''Figaro''.');
end
if nargin < 2 || isempty(outputDir)
    cfg = config();
    outputDir = fullfile(cfg.resultsDir, 'Capsule_abspeak_normalization');
end
monkey = char(monkey);
switch lower(monkey)
    case 'nilson'
        folder = 'Mr Nilson';
    case 'figaro'
        folder = 'Figaro';
    otherwise
        error('Unknown monkey: %s', monkey);
end
cfg = config();
rawPath = fullfile(cfg.dataRoot, folder, 'ObjAtt_lines_MUA_trials.mat');
normalizedPath = fullfile(cfg.dataRoot, folder, 'ObjAtt_lines_normMUA.mat');
assert(isfile(rawPath) && isfile(normalizedPath), 'Missing capsule trial input.');
raw = matfile(rawPath);
old = matfile(normalizedPath);
ALLMAT = double(raw.ALLMAT);
tb = double(raw.tb);
dayByTrial = ALLMAT(:, end);
dayIds = unique(dayByTrial, 'stable')';
assert(isequal(dayIds, sort(dayIds)), 'Original normalization sorts days.');
[nSites, nTrials, nTimes] = size(raw, 'ALLMUA');
assert(isequal(size(old, 'normMUA'), [nSites nTrials nTimes]), ...
    'Raw and normalized capsule dimensions differ.');
assert(numel(tb) == nTimes && numel(dayByTrial) == nTrials);
baseT = tb > -150 & tb <= 0;
postT = tb > 0.02;
assert(any(baseT) && any(postT), 'Normalization windows are empty.');

nDays = numel(dayIds);
base = nan(nSites, nDays);
oldScale = base;
absScale = base;
noise = base;
factor = base;
for j = 1:nDays
    idx = find(dayByTrial == dayIds(j));
    assert(all(diff(idx) == 1), 'Day trials are not contiguous.');
    fprintf('%s day %g: %d trials\n', monkey, dayIds(j), numel(idx));
    for firstSite = 1:11:nSites
        sites = firstSite:min(firstSite + 10, nSites);
        x = double(raw.ALLMUA(sites, idx(1):idx(end), :));
        trialBase = nanmean(x(:,:,baseT), 3);
        base(sites,j) = nanmean(trialBase, 2);
        noise(sites,j) = nanstd(trialBase, 0, 2);
        meanPost = reshape(nanmean(x(:,:,postT), 2), ...
            [numel(sites), nnz(postT)]);
        for k = 1:numel(sites)
            site = sites(k);
            signal = smooth(meanPost(k,:)' - base(site,j), 25, 'lowess');
            oldScale(site,j) = max(signal);
            absScale(site,j) = max(abs(signal));
            if isfinite(oldScale(site,j)) && oldScale(site,j) ~= 0 && ...
                    isfinite(absScale(site,j)) && absScale(site,j) > 0
                factor(site,j) = oldScale(site,j) / absScale(site,j);
            end
        end
        if mod(firstSite - 1, 132) == 0
            fprintf('  %d/%d sites\n', sites(end), nSites);
        end
    end
end

% SNR is stored by day in the original file, with signed max(signal).
savedSNR = double(old.SNR);
assert(isequal(size(savedSNR), size(oldScale)), ...
    'Saved SNR dimensions differ from the reproduced day-specific scales.');
reproducedSNR = oldScale ./ noise;
snrError = abs(savedSNR - reproducedSNR);
snrError(~isfinite(savedSNR) & ~isfinite(reproducedSNR)) = 0;
assert(all(snrError(:) < 1e-6), ...
    'Original SNR was not reproduced; do not use these factors.');
assert(all(isfinite(factor(:))), ...
    'An old scale is zero or invalid; raw-data fallback is required.');

C = struct();
C.monkey = monkey;
C.dayIds = dayIds;
C.factor = factor;
C.oldScale = oldScale;
C.absScale = absScale;
C.baseline = base;
C.noise = noise;
C.oldSNR = savedSNR;
C.absPeakSNR = absScale ./ noise;
C.rawPath = rawPath;
C.normalizedPath = normalizedPath;
C.definition = ['Per site and recording day: original baseline subtraction ' ...
    'unchanged; corrected normMUA = stored normMUA * ' ...
    'max(smoothed response) / max(abs(smoothed response)). ' ...
    'Smoothing is MATLAB smooth(...,25,''lowess'') over tb>0.02.'];
C.maxOriginalSNRReproductionError = max(snrError(:));
if ~exist(outputDir, 'dir'); mkdir(outputDir); end
save(fullfile(outputDir, ['ObjAtt_lines_abspeak_factors_' monkey '.mat']), 'C');
fprintf('%s: %d/%d site-days changed; %d had negative old scale. Max SNR error %.3g.\n', ...
    monkey, nnz(abs(factor(:) - 1) > 1e-12), numel(factor), ...
    nnz(oldScale(:) < 0), C.maxOriginalSNRReproductionError);
end
