function OUT = Analyze_IT_FullGaussian_Mask_Timecourse_F(normalizeMaskArea, outputDir)
% Figaro IT visible target/distractor tuning with circular Gaussian fields.
% Mirrors the Nilson held-out fit and timecourse, using Figaro's 216 stimuli.
% Pass false to use unit-integral Gaussian mass instead of area averages.

if nargin < 1
    normalizeMaskArea = true;
end
validateattributes(normalizeMaskArea, {'logical'}, {'scalar'});

P = struct();
P.sigmaPx = [15 22 32 47 69 101 149 219 322 475];
P.centerStepFrac = 0.5;
P.bboxPadFraction = 0.05;
P.maskDownsample = 4;
P.minStimuli = 80;
P.minGaussianSupportFraction = 0.05;
P.varianceFloorFraction = 1e-3;
P.nFolds = 5;
P.kernelBatchSize = 32;
P.normalizeMaskArea = normalizeMaskArea;

cfg = config();
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
addpath(fullfile(cfg.repoRoot, 'core', 'render'));
geometryPath = fullfile(fileparts(cfg.resultsRoot), 'Figaro files', ...
    'Tall_IT_lines_F.mat');
summaryPath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
responsePath = fullfile(cfg.resultsDir, 'Resp_capsules_F_d12.mat');
assert(exist(geometryPath, 'file') == 2 && exist(summaryPath, 'file') == 2 && ...
    exist(responsePath, 'file') == 2, 'Missing Figaro capsule geometry or responses.');
resultDir = fullfile(cfg.repoRoot, 'results', 'it_spatial_tuning_figaro');
if nargin < 2
    outputDir = resultDir;
end
if exist(resultDir, 'dir') ~= 7
    mkdir(resultDir);
end
G = load(geometryPath, 'ALLCOORDS', 'ALLTAB', 'RFrange');
late = load_capsules_struct_exclusion_aware(summaryPath, 'F', 'cfg', cfg, ...
    'expectedMaxStim', 216);
response = load_capsules_struct_exclusion_aware(responsePath, 'F', 'cfg', cfg, ...
    'expectedMaxStim', 216);
nStim = size(G.ALLTAB, 1);
nSites = numel(G.RFrange);
nTimes = size(response.meanAct, 3);
assert(nStim == 216 && nSites == 320 && nTimes == 70);
assert(isequal(size(late.meanAct), [1024 nStim 3]) && ...
    isequal(double(late.timeWindows(3, :)), [300 500]));
assert(isequal(size(late.nTrials), size(response.nTrials)) && ...
    isequaln(double(late.nTrials), double(response.nTrials)), ...
    'Figaro late and time-resolved responses have different trial sets.');
assert(all(ismember(G.ALLTAB(:, 8), [1 2])));

libraryPath = fullfile(resultDir, 'circular_mask_library_F.mat');
useCachedLibrary = false;
if exist(libraryPath, 'file') == 2
    S = load(libraryPath, 'Library', 'targetOverlap', 'distractorOverlap', ...
        'areaTarget', 'areaDistractor', 'downsample', 'cacheSettings', 'stimulusTable');
    useCachedLibrary = isfield(S, 'cacheSettings') && isfield(S, 'stimulusTable') && ...
        S.downsample == P.maskDownsample && ...
        isequal(S.cacheSettings.sigmaPx, P.sigmaPx) && ...
        S.cacheSettings.centerStepFrac == P.centerStepFrac && ...
        S.cacheSettings.bboxPadFraction == P.bboxPadFraction && ...
        isequal(S.stimulusTable, G.ALLTAB) && ...
        size(S.targetOverlap, 1) == nStim && ...
        isequal(size(S.targetOverlap), size(S.distractorOverlap));
end
if useCachedLibrary
    Library = S.Library;
    T = double(S.targetOverlap);
    D = double(S.distractorOverlap);
    areaTarget = S.areaTarget;
    areaDistractor = S.areaDistractor;
else
    [Library, T, D, areaTarget, areaDistractor] = ...
        build_mask_library(G.ALLCOORDS, G.ALLTAB, P);
    targetOverlap = single(T);
    distractorOverlap = single(D);
    downsample = P.maskDownsample;
    cacheSettings = struct('sigmaPx', P.sigmaPx, ...
        'centerStepFrac', P.centerStepFrac, ...
        'bboxPadFraction', P.bboxPadFraction);
    stimulusTable = G.ALLTAB;
    save(libraryPath, 'Library', 'targetOverlap', 'distractorOverlap', ...
        'areaTarget', 'areaDistractor', 'downsample', ...
        'cacheSettings', 'stimulusTable', '-v7.3');
end
if normalizeMaskArea
    outputStem = 'full_gaussian_mask_timecourse_F';
else
    % The geometry cache stores mass divided by area, times 1e6.
    T = bsxfun(@times, T, areaTarget / 1e6);
    D = bsxfun(@times, D, areaDistractor / 1e6);
    assert(all(T(:) >= 0 & T(:) <= 1 + 1e-4) && ...
        all(D(:) >= 0 & D(:) <= 1 + 1e-4), 'Invalid Gaussian overlap mass.');
    outputStem = 'full_gaussian_mass_timecourse_F';
end
fprintf('Figaro IT: %d sites, %d stimuli, %d circular Gaussian fields\n', ...
    nSites, nStim, numel(Library.sigmaPx));

targetYellow = G.ALLTAB(:, 8) == 2;
Z = [ones(nStim, 1) double(targetYellow)];
fold = mod(ceil((1:nStim).' / 8) - 1, P.nFolds) + 1;
assert(isequal(fold(1:8:end), fold(8:8:end)), ...
    'Complementary eight-stimulus groups must remain intact.');
timeMs = mean(double(response.timeWindows), 2);
assert(numel(timeMs) == nTimes && all(diff(timeMs) > 0));

lateR2 = nan(nSites, 3);
spontaneousR2 = nan(nSites, 3);
timeR2 = nan(nSites, nTimes, 3);
bestGaussianFull = nan(nSites, 1);
bestGaussianByFold = nan(nSites, P.nFolds);
fullGains = nan(nSites, 2);
validStimulusCount = zeros(nSites, 1);
for iSite = 1:nSites
    siteId = double(G.RFrange(iSite));
    yLate = squeeze(double(late.meanAct(siteId, :, 3))).';
    sqLate = squeeze(double(late.meanSqAct(siteId, :, 3))).';
    lateTrials = site_trials(late.nTrials, siteId);
    vLate = max(0, sqLate - yLate.^2) ./ max(lateTrials - 1, 1);
    vLate(lateTrials <= 1) = NaN;
    validLate = isfinite(yLate) & isfinite(vLate) & vLate > 0;
    validStimulusCount(iSite) = nnz(validLate);
    if nnz(validLate) < P.minStimuli
        continue;
    end
    wLate = precision_weights(vLate, validLate, P.varianceFloorFraction);
    ySpont = squeeze(double(late.meanAct(siteId, :, 1))).';
    sqSpont = squeeze(double(late.meanSqAct(siteId, :, 1))).';
    vSpont = max(0, sqSpont - ySpont.^2) ./ max(lateTrials - 1, 1);
    vSpont(lateTrials <= 1) = NaN;
    validSpont = isfinite(ySpont) & isfinite(vSpont) & vSpont > 0;
    wSpont = precision_weights(vSpont, validSpont, P.varianceFloorFraction);
    j = select_joint_gaussian(yLate(validLate), wLate(validLate), ...
        Z(validLate, :), T(validLate, :), D(validLate, :), ...
        P.minGaussianSupportFraction);
    bestGaussianFull(iSite) = j;
    Xfull = [Z(validLate, :) T(validLate, j) D(validLate, j)];
    Xweighted = bsxfun(@times, Xfull, sqrt(wLate(validLate)));
    if rank(Xweighted) == size(Xweighted, 2)
        coeff = weighted_coefficients(yLate(validLate), wLate(validLate), Xfull);
        fullGains(iSite, :) = coeff(end-1:end).';
    end

    yTime = squeeze(double(response.meanAct(siteId, :, :)));
    sqTime = squeeze(double(response.meanSqAct(siteId, :, :)));
    timeTrials = site_trials(response.nTrials, siteId);
    assert(isequal(size(yTime), [nStim nTimes]));
    vTime = bsxfun(@rdivide, max(0, sqTime - yTime.^2), max(timeTrials - 1, 1));
    vTime(timeTrials <= 1, :) = NaN;
    lateSSE = zeros(1, 3);
    lateSSE0 = 0;
    spontSSE = zeros(1, 3);
    spontSSE0 = 0;
    timeSSE = zeros(nTimes, 3);
    timeSSE0 = zeros(nTimes, 1);
    for iFold = 1:P.nFolds
        trainLate = validLate & fold ~= iFold;
        testLate = validLate & fold == iFold;
        if nnz(trainLate) < P.minStimuli / 2 || ~any(testLate)
            continue;
        end
        j = select_joint_gaussian(yLate(trainLate), wLate(trainLate), ...
            Z(trainLate, :), T(trainLate, :), D(trainLate, :), ...
            P.minGaussianSupportFraction);
        bestGaussianByFold(iSite, iFold) = j;
        [ss, ss0] = model_sse(yLate, wLate, Z, T(:, j), D(:, j), ...
            trainLate, testLate);
        lateSSE = lateSSE + ss;
        lateSSE0 = lateSSE0 + ss0;
        trainSpont = validSpont & fold ~= iFold;
        testSpont = validSpont & fold == iFold;
        if nnz(trainSpont) >= P.minStimuli / 2 && any(testSpont)
            [ss, ss0] = model_sse(ySpont, wSpont, Z, T(:, j), D(:, j), ...
                trainSpont, testSpont);
            spontSSE = spontSSE + ss;
            spontSSE0 = spontSSE0 + ss0;
        end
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
    if spontSSE0 > 0
        spontaneousR2(iSite, :) = 1 - spontSSE ./ spontSSE0;
    end
    for iTime = 1:nTimes
        if timeSSE0(iTime) > 0
            timeR2(iSite, iTime, :) = 1 - timeSSE(iTime, :) ./ timeSSE0(iTime);
        end
    end
    if mod(iSite, 20) == 0 || iSite == nSites
        fprintf('  Site %d/%d\n', iSite, nSites);
    end
end

OUT = struct();
OUT.settings = P;
OUT.siteIds = G.RFrange(:);
OUT.fold = fold;
OUT.timeMs = timeMs;
OUT.modelNames = {'targetOnly', 'distractorOnly', 'joint'};
OUT.gaussianCenterX = Library.centerX(:);
OUT.gaussianCenterY = Library.centerY(:);
OUT.gaussianSigmaPx = Library.sigmaPx(:);
OUT.areaTarget = areaTarget;
OUT.areaDistractor = areaDistractor;
OUT.validStimulusCount = validStimulusCount;
OUT.bestGaussianFull = bestGaussianFull;
OUT.bestGaussianByFold = bestGaussianByFold;
OUT.fullGains = fullGains;
OUT.lateR2 = lateR2;
OUT.spontaneousR2 = spontaneousR2;
OUT.timeR2 = timeR2;
OUT.timeDifferenceR2 = timeR2(:, :, 1) - timeR2(:, :, 2);
if exist(outputDir, 'dir') ~= 7
    mkdir(outputDir);
end
outPath = fullfile(outputDir, [outputStem '.mat']);
save(outPath, 'OUT', '-v7.3');
plot_timecourse(OUT, fullfile(outputDir, [outputStem '.png']));
good = all(isfinite(lateR2), 2);
fprintf('Late Figaro held-out R2: N=%d, median T=%.3f D=%.3f joint=%.3f, T>D %d/%d\n', ...
    nnz(good), median(lateR2(good, 1)), median(lateR2(good, 2)), ...
    median(lateR2(good, 3)), nnz(lateR2(good, 1) > lateR2(good, 2)), nnz(good));
spontGood = all(isfinite(spontaneousR2), 2);
fprintf('Spontaneous 200-ms control R2: N=%d, median T=%.3f D=%.3f joint=%.3f\n', ...
    nnz(spontGood), median(spontaneousR2(spontGood, 1)), ...
    median(spontaneousR2(spontGood, 2)), median(spontaneousR2(spontGood, 3)));
fprintf('Saved %s\n', outPath);
end

function [Library, T, D, areaT, areaD] = build_mask_library(coords, table, P)
W = 1024;
H = 768;
step = P.maskDownsample;
nStim = size(table, 1);
nPixel = (W / step) * (H / step);
xBlock = (1 + (step - 1) / 2:step:W) - W / 2;
yBlock = H / 2 - (1 + (step - 1) / 2:step:H);
[xx, yy] = meshgrid(xBlock, yBlock);
rowsT = cell(nStim, 1);
colsT = cell(nStim, 1);
valuesT = cell(nStim, 1);
rowsD = cell(nStim, 1);
colsD = cell(nStim, 1);
valuesD = cell(nStim, 1);
areaT = zeros(nStim, 1);
areaD = zeros(nStim, 1);
bbox = [W 1 H 1]; % minimum/maximum column and row
for stim = 1:nStim
    [~, masks] = render_stim_with_masks2(coords, table, stim, ...
        'ImageSize', [W H], 'DrawDots', false);
    if table(stim, 8) == 2
        targetMask = masks.yellowArm;
        distractorMask = masks.purple;
    else
        targetMask = masks.purple;
        distractorMask = masks.yellowArm;
    end
    areaT(stim) = nnz(targetMask);
    areaD(stim) = nnz(distractorMask);
    assert(areaT(stim) > 0 && areaD(stim) > 0);
    [row, col] = find(targetMask | distractorMask);
    bbox = [min(bbox(1), min(col)) max(bbox(2), max(col)) ...
        min(bbox(3), min(row)) max(bbox(4), max(row))];
    targetBlock = block_average(targetMask, step, H, W);
    distractorBlock = block_average(distractorMask, step, H, W);
    [colsT{stim}, ~, valuesT{stim}] = find(targetBlock(:));
    [colsD{stim}, ~, valuesD{stim}] = find(distractorBlock(:));
    rowsT{stim} = repmat(stim, numel(colsT{stim}), 1);
    rowsD{stim} = repmat(stim, numel(colsD{stim}), 1);
end
maskT = sparse(vertcat(rowsT{:}), vertcat(colsT{:}), vertcat(valuesT{:}), ...
    nStim, nPixel);
maskD = sparse(vertcat(rowsD{:}), vertcat(colsD{:}), vertcat(valuesD{:}), ...
    nStim, nPixel);
padCol = max(1, round(P.bboxPadFraction * (bbox(2) - bbox(1) + 1)));
padRow = max(1, round(P.bboxPadFraction * (bbox(4) - bbox(3) + 1)));
bbox = [max(1, bbox(1) - padCol) min(W, bbox(2) + padCol) ...
    max(1, bbox(3) - padRow) min(H, bbox(4) + padRow)];
centersCol = [];
centersRow = [];
widths = [];
for sigma = P.sigmaPx
    col = unique(round(bbox(1):P.centerStepFrac*sigma:bbox(2)));
    row = unique(round(bbox(3):P.centerStepFrac*sigma:bbox(4)));
    [c, r] = meshgrid(col, row);
    centersCol = [centersCol; c(:)]; %#ok<AGROW>
    centersRow = [centersRow; r(:)]; %#ok<AGROW>
    widths = [widths; repmat(sigma, numel(c), 1)]; %#ok<AGROW>
end
Library = struct('centerX', centersCol - W/2, ...
    'centerY', H/2 - centersRow, 'sigmaPx', widths, ...
    'imageSize', [W H], 'bbox', bbox);
nGaussian = numel(widths);
T = zeros(nStim, nGaussian, 'single');
D = zeros(nStim, nGaussian, 'single');
for first = 1:P.kernelBatchSize:nGaussian
    idx = first:min(nGaussian, first + P.kernelBatchSize - 1);
    dx = bsxfun(@minus, xx(:), Library.centerX(idx).');
    dy = bsxfun(@minus, yy(:), Library.centerY(idx).');
    kernel = exp(-0.5 * bsxfun(@rdivide, dx.^2 + dy.^2, ...
        Library.sigmaPx(idx).'.^2));
    factor = step^2 * 1e6 ./ (2 * pi * Library.sigmaPx(idx).'.^2);
    T(:, idx) = single(bsxfun(@rdivide, ...
        bsxfun(@times, maskT * kernel, factor), areaT));
    D(:, idx) = single(bsxfun(@rdivide, ...
        bsxfun(@times, maskD * kernel, factor), areaD));
    if mod(ceil(first / P.kernelBatchSize), 100) == 0 || idx(end) == nGaussian
        fprintf('  Circular Gaussian %d/%d\n', idx(end), nGaussian);
    end
end
end

function block = block_average(mask, step, H, W)
pixels = reshape(double(mask), step, H / step, step, W / step);
block = squeeze(mean(mean(pixels, 1), 3));
end

function trials = site_trials(nTrials, siteId)
if isvector(nTrials)
    trials = double(nTrials(:));
else
    trials = double(nTrials(siteId, :)).';
end
end

function w = precision_weights(v, valid, floorFraction)
w = nan(size(v));
floorValue = max(median(v(valid)) * floorFraction, 1e-6);
w(valid) = 1 ./ max(v(valid), floorValue);
end

function j = select_joint_gaussian(y, w, Z, T, D, minSupportFraction)
minSupport = ceil(minSupportFraction * numel(y));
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
assert(any(good), 'No estimable Figaro joint Gaussian.');
improvement = -inf(1, size(T, 2));
improvement(good) = (dd(good) .* ty(good).^2 + ...
    tt(good) .* dy(good).^2 - 2 * td(good) .* ty(good) .* dy(good)) ...
    ./ determinant(good);
[~, j] = max(improvement);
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
diffMed = nan(numel(timeMs), 1);
for iTime = 1:numel(timeMs)
    for iModel = 1:3
        x = scores(:, iTime, iModel);
        med(iTime, iModel) = median(x(isfinite(x)));
    end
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
title(ax1, sprintf('Figaro IT | circular Gaussian visible-mask library | %d sites', ...
    numel(OUT.siteIds)));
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
