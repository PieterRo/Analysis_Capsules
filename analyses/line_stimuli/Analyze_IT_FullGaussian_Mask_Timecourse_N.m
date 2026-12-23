function OUT = Analyze_IT_FullGaussian_Mask_Timecourse_N(normalizeMaskArea, outputDir)
% Nilson IT: full-library visible-capsule Gaussian and time-resolved fit.
% The late-window Gaussian is selected separately within each training fold.
% At every time point, target-only, distractor-only, and joint models use
% that same spatial field and are evaluated on held-out stimulus groups.
% Pass false to use unit-integral Gaussian mass instead of area averages.

if nargin < 1
    normalizeMaskArea = true;
end
validateattributes(normalizeMaskArea, {'logical'}, {'scalar'});

P = struct();
P.minStimuli = 80;
P.nFolds = 5;
P.minGaussianSupportFraction = 0.05;
P.varianceFloorFraction = 1e-3;
P.progressEvery = 20;
P.normalizeMaskArea = normalizeMaskArea;

cfg = config();
basePath = fullfile(cfg.repoRoot, 'results', 'it_spatial_tuning_nilson');
if nargin < 2
    outputDir = basePath;
end
pilotPath = fullfile(basePath, 'target_distractor_gaussian_ramp_N.mat');
fitPath = fullfile(cfg.matDir, 'GaussianOccupancy_Tuning_IT_N.mat');
libraryPath = fullfile(cfg.matDir, 'GaussianOccupancy_Library_IT_N.mat');
responsePath = fullfile(cfg.matDir, 'Resp_capsules_N_d12.mat');
summaryPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
geometryPath = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
assert(exist(pilotPath, 'file') == 2, ...
    'Run Compare_IT_Target_Distractor_Spatial_Tuning_N first for visible-mask areas.');
assert(exist(fitPath, 'file') == 2 && exist(libraryPath, 'file') == 2 && ...
    exist(responsePath, 'file') == 2 && exist(summaryPath, 'file') == 2 && ...
    exist(geometryPath, 'file') == 2, ...
    'One or more Nilson IT inputs are missing.');

S = load(pilotPath, 'OUT');
F = load(fitPath, 'OUT');
C = load(libraryPath, 'Library', 'overlapYellow', 'overlapPurple');
G = load(geometryPath, 'RTAB384', 'RFrange');
pilot = S.OUT;
old = F.OUT;
response = load_capsules_struct_exclusion_aware(responsePath, 'N', 'cfg', cfg);
summary = load_capsules_struct_exclusion_aware(summaryPath, 'N', 'cfg', cfg);
nStim = size(summary.meanAct, 2);
nSites = numel(old.RFrange);
nTimes = size(response.meanAct, 3);
assert(nStim == 384 && nSites == 256 && nTimes == 70, ...
    'Unexpected Nilson site, stimulus, or time dimensions.');
assert(isequal(double(old.RFrange(:)), double(pilot.siteIds(:))) && ...
    isequal(double(old.RFrange(:)), double(G.RFrange(:))), ...
    'IT site row assignments do not match.');
assert(isequal(double(C.Library.sigmaPx(:)), double(old.Library.sigmaPx(:))), ...
    'The response cache and full Gaussian library do not match.');
assert(isequal(double(summary.timeWindows(3, :)), [300 500]), ...
    'The late fit must use the established 300-500 ms window.');
assert(isequal(size(summary.nTrials), size(response.nTrials)) && ...
    isequaln(double(summary.nTrials), double(response.nTrials)), ...
    'Late summaries and time-resolved responses use different trial sets.');
assert(all(pilot.areaTarget > 0 & pilot.areaDistractor > 0), ...
    'Missing visible-mask areas.');
assert(isequal(size(C.overlapYellow), size(C.overlapPurple)) && ...
    size(C.overlapYellow, 1) == nStim, 'Invalid overlap matrices.');

targetYellow = G.RTAB384(:, 8) == 2;
assert(all(ismember(G.RTAB384(:, 8), [1 2])), 'Unexpected color assignment.');
yellow = double(C.overlapYellow);
purple = double(C.overlapPurple);
T = purple;
D = yellow;
T(targetYellow, :) = yellow(targetYellow, :);
D(targetYellow, :) = purple(targetYellow, :);
if normalizeMaskArea
    T = 1e6 * bsxfun(@rdivide, T, pilot.areaTarget);
    D = 1e6 * bsxfun(@rdivide, D, pilot.areaDistractor);
    outputStem = 'full_gaussian_mask_timecourse_N';
else
    assert(all(T(:) >= 0 & T(:) <= 1 + 1e-4) && ...
        all(D(:) >= 0 & D(:) <= 1 + 1e-4), 'Invalid Gaussian overlap mass.');
    outputStem = 'full_gaussian_mass_timecourse_N';
end
clear yellow purple C F S G

Z = [ones(nStim, 1), double(targetYellow)];
fold = mod(ceil((1:nStim).' / 8) - 1, P.nFolds) + 1;
assert(isequal(fold, pilot.fold), 'Pilot and full-library fold assignments differ.');
timeMs = mean(double(response.timeWindows), 2);
assert(numel(timeMs) == nTimes && all(diff(timeMs) > 0), ...
    'Time windows must be ordered.');

lateR2 = nan(nSites, 3);
timeR2 = nan(nSites, nTimes, 3);
bestGaussianFull = nan(nSites, 1);
bestGaussianByFold = nan(nSites, P.nFolds);
fullGains = nan(nSites, 2);
validStimulusCount = zeros(nSites, 1);
fprintf('Fitting %d Nilson IT sites with all %d Gaussian templates\n', nSites, size(T, 2));

for iSite = 1:nSites
    siteGlobal = double(old.RFrange(iSite));
    yLate = squeeze(double(summary.meanAct(siteGlobal, :, 3))).';
    ySqLate = squeeze(double(summary.meanSqAct(siteGlobal, :, 3))).';
    if isvector(summary.nTrials)
        lateTrials = double(summary.nTrials(:));
    else
        lateTrials = double(summary.nTrials(siteGlobal, :)).';
    end
    vLate = max(0, ySqLate - yLate.^2) ./ max(lateTrials - 1, 1);
    vLate(lateTrials <= 1) = NaN;
    validLate = isfinite(yLate) & isfinite(vLate) & vLate > 0;
    validStimulusCount(iSite) = nnz(validLate);
    if nnz(validLate) < P.minStimuli
        continue;
    end
    wLate = precision_weights(vLate, validLate, P.varianceFloorFraction);

    best = select_joint_gaussian(yLate(validLate), wLate(validLate), Z(validLate, :), ...
        T(validLate, :), D(validLate, :), P.minGaussianSupportFraction);
    bestGaussianFull(iSite) = best;
    Xfull = [Z(validLate, :) T(validLate, best) D(validLate, best)];
    fullGains(iSite, :) = joint_gains(yLate(validLate), wLate(validLate), Xfull);

    yTime = squeeze(double(response.meanAct(siteGlobal, :, :)));
    ySqTime = squeeze(double(response.meanSqAct(siteGlobal, :, :)));
    if isvector(response.nTrials)
        trials = double(response.nTrials(:));
    else
        trials = double(response.nTrials(siteGlobal, :)).';
    end
    assert(isequal(size(yTime), [nStim nTimes]) && numel(trials) == nStim, ...
        'Time-resolved response dimensions do not match stimulus data.');
    vTime = bsxfun(@rdivide, max(0, ySqTime - yTime.^2), max(trials - 1, 1));
    vTime(trials <= 1, :) = NaN;

    lateSSE = zeros(1, 3);
    lateSSE0 = 0;
    timeSSE = zeros(nTimes, 3);
    timeSSE0 = zeros(nTimes, 1);
    for iFold = 1:P.nFolds
        trainLate = validLate & fold ~= iFold;
        testLate = validLate & fold == iFold;
        if nnz(trainLate) < P.minStimuli / 2 || ~any(testLate)
            continue;
        end
        j = select_joint_gaussian(yLate(trainLate), wLate(trainLate), Z(trainLate, :), ...
            T(trainLate, :), D(trainLate, :), P.minGaussianSupportFraction);
        bestGaussianByFold(iSite, iFold) = j;
        [ss, ss0] = model_sse(yLate, wLate, Z, T(:, j), D(:, j), trainLate, testLate);
        lateSSE = lateSSE + ss;
        lateSSE0 = lateSSE0 + ss0;

        for iTime = 1:nTimes
            y = yTime(:, iTime);
            v = vTime(:, iTime);
            validTime = isfinite(y) & isfinite(v) & v > 0;
            train = validTime & fold ~= iFold;
            test = validTime & fold == iFold;
            if nnz(train) < P.minStimuli / 2 || ~any(test)
                continue;
            end
            w = precision_weights(v, validTime, P.varianceFloorFraction);
            [ss, ss0] = model_sse(y, w, Z, T(:, j), D(:, j), train, test);
            timeSSE(iTime, :) = timeSSE(iTime, :) + ss;
            timeSSE0(iTime) = timeSSE0(iTime) + ss0;
        end
    end
    if lateSSE0 > 0
        lateR2(iSite, :) = 1 - lateSSE ./ lateSSE0;
    end
    for iTime = 1:nTimes
        if timeSSE0(iTime) > 0
            timeR2(iSite, iTime, :) = 1 - timeSSE(iTime, :) ./ timeSSE0(iTime);
        end
    end
    if mod(iSite, P.progressEvery) == 0 || iSite == nSites
        fprintf('  Site %d/%d\n', iSite, nSites);
    end
end

OUT = struct();
OUT.settings = P;
OUT.siteIds = old.RFrange(:);
OUT.gaussianCenterX = double(old.Library.centerX(:));
OUT.gaussianCenterY = double(old.Library.centerY(:));
OUT.gaussianSigmaPx = double(old.Library.sigmaPx(:));
OUT.fold = fold;
OUT.timeMs = timeMs;
OUT.modelNames = {'targetOnly', 'distractorOnly', 'joint'};
OUT.validStimulusCount = validStimulusCount;
OUT.bestGaussianFull = bestGaussianFull;
OUT.bestGaussianByFold = bestGaussianByFold;
OUT.fullGains = fullGains;
OUT.lateR2 = lateR2;
OUT.timeR2 = timeR2;
OUT.timeDifferenceR2 = timeR2(:, :, 1) - timeR2(:, :, 2);

if exist(outputDir, 'dir') ~= 7
    mkdir(outputDir);
end
outPath = fullfile(outputDir, [outputStem '.mat']);
save(outPath, 'OUT', '-v7.3');
plot_timecourse(OUT, fullfile(outputDir, [outputStem '.png']));
print_summary(OUT);
fprintf('Saved %s\n', outPath);
end

function w = precision_weights(v, valid, floorFraction)
w = nan(size(v));
floorValue = max(median(v(valid)) * floorFraction, 1e-6);
w(valid) = 1 ./ max(v(valid), floorValue);
end

function j = select_joint_gaussian(y, w, Z, T, D, minSupportFraction)
n = numel(y);
minSupport = ceil(minSupportFraction * n);
supportT = sum(bsxfun(@gt, T, 0.1 * max(T, [], 1)), 1) >= minSupport;
supportD = sum(bsxfun(@gt, D, 0.1 * max(D, [], 1)), 1) >= minSupport;
A = Z' * bsxfun(@times, Z, w);
yr = y - Z * (A \ (Z' * (w .* y)));
Tr = T - Z * (A \ (Z' * bsxfun(@times, T, w)));
Dr = D - Z * (A \ (Z' * bsxfun(@times, D, w)));
tt = sum(bsxfun(@times, Tr.^2, w), 1);
dd = sum(bsxfun(@times, Dr.^2, w), 1);
td = sum(bsxfun(@times, Tr .* Dr, w), 1);
ty = (w .* yr)' * Tr;
dy = (w .* yr)' * Dr;
determinant = tt .* dd - td.^2;
good = supportT & supportD & tt > max(tt) * 1e-12 & ...
    dd > max(dd) * 1e-12 & determinant > 1e-4 * tt .* dd;
assert(any(good), 'No estimable joint Gaussian candidate.');
improvement = -inf(1, size(T, 2));
improvement(good) = (dd(good) .* ty(good).^2 + ...
    tt(good) .* dy(good).^2 - 2 * td(good) .* ty(good) .* dy(good)) ...
    ./ determinant(good);
[~, j] = max(improvement);
end

function gains = joint_gains(y, w, X)
coef = weighted_coefficients(y, w, X);
gains = coef(end-1:end).';
end

function [ss, ss0] = model_sse(y, w, Z, T, D, train, test)
zt = Z(train, :);
ze = Z(test, :);
wt = w(train);
we = w(test);
yTrain = y(train);
yTest = y(test);
baseline = ze * weighted_coefficients(yTrain, wt, zt);
ss0 = sum(we .* (yTest - baseline).^2);
dataTrain = {[zt T(train)], [zt D(train)], [zt T(train) D(train)]};
dataTest = {[ze T(test)], [ze D(test)], [ze T(test) D(test)]};
ss = zeros(1, 3);
for iModel = 1:3
    coef = weighted_coefficients(yTrain, wt, dataTrain{iModel});
    estimate = dataTest{iModel} * coef;
    ss(iModel) = sum(we .* (yTest - estimate).^2);
end
end

function coef = weighted_coefficients(y, w, X)
rootW = sqrt(w);
coef = bsxfun(@times, X, rootW) \ (rootW .* y);
end

function plot_timecourse(OUT, path)
timeMs = OUT.timeMs;
scores = OUT.timeR2;
med = nan(numel(timeMs), 3);
for iModel = 1:3
    for iTime = 1:numel(timeMs)
        x = scores(:, iTime, iModel);
        med(iTime, iModel) = median(x(isfinite(x)));
    end
end
diffMed = nan(numel(timeMs), 1);
for iTime = 1:numel(timeMs)
    x = OUT.timeDifferenceR2(:, iTime);
    diffMed(iTime) = median(x(isfinite(x)));
end

f = figure('Color', 'w', 'Position', [100 100 1000 710], 'Visible', 'off');
ax1 = subplot(2, 1, 1);
plot(ax1, timeMs, med(:, 1), 'b-', 'LineWidth', 2);
hold(ax1, 'on');
plot(ax1, timeMs, med(:, 2), 'r-', 'LineWidth', 2);
plot(ax1, timeMs, med(:, 3), 'k-', 'LineWidth', 1.4);
xline(ax1, 0, 'k:');
yline(ax1, 0, 'k:');
xlim(ax1, [timeMs(1) timeMs(end)]);
ylabel(ax1, 'Median held-out R^2');
title(ax1, sprintf('Nilson IT | full Gaussian mask library | %d sites', numel(OUT.siteIds)));
legend(ax1, {'Target only', 'Distractor only', 'Joint'}, 'Location', 'northwest');
grid(ax1, 'on');

ax2 = subplot(2, 1, 2);
plot(ax2, timeMs, diffMed, 'Color', [0.2 0.4 0.7], 'LineWidth', 2);
hold(ax2, 'on');
xline(ax2, 0, 'k:');
yline(ax2, 0, 'k:');
xlim(ax2, [timeMs(1) timeMs(end)]);
xlabel(ax2, 'Time from stimulus onset (ms; 10-ms windows)');
ylabel(ax2, 'Median target minus distractor R^2');
grid(ax2, 'on');
print(f, path, '-dpng', '-r150');
close(f);
end

function print_summary(OUT)
good = all(isfinite(OUT.lateR2), 2);
late = OUT.lateR2(good, :);
fprintf('Late full-grid held-out R2: N=%d | median T=%.3f D=%.3f joint=%.3f | T>D %d/%d\n', ...
    nnz(good), median(late(:, 1)), median(late(:, 2)), median(late(:, 3)), ...
    nnz(late(:, 1) > late(:, 2)), nnz(good));
fprintf('Full-data winning Gaussian sigma: median %.1f px\n', ...
    median(OUT.gaussianSigmaPx(OUT.bestGaussianFull(isfinite(OUT.bestGaussianFull)))));
end
