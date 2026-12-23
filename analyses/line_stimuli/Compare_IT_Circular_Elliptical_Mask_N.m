function OUT = Compare_IT_Circular_Elliptical_Mask_N()
% Pilot: screen-fixed elliptical visible-mask fields around CV-selected circles.

cfg = config();
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
addpath(fullfile(cfg.repoRoot, 'core', 'render'));
resultDir = fullfile(cfg.repoRoot, 'results', 'it_spatial_tuning_nilson');
S = load(fullfile(resultDir, 'full_gaussian_mask_timecourse_N.mat'), 'OUT');
P = load(fullfile(resultDir, 'target_distractor_gaussian_ramp_N.mat'), 'OUT');
C = load(fullfile(cfg.matDir, 'GaussianOccupancy_Library_IT_N.mat'), ...
    'overlapYellow', 'overlapPurple');
G = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), 'ALLCOORDS', 'RTAB384');
R = load_capsules_struct_exclusion_aware( ...
    fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'N', 'cfg', cfg);
base = S.OUT;
assert(isequal(base.siteIds(:), P.OUT.siteIds(:)) && ...
    isequal(double(R.timeWindows(3, :)), [300 500]));
assert(isequal(size(C.overlapYellow), size(C.overlapPurple)));

ratios = [1.5 2];
anglesDeg = [0 45 90 135];
candidateRatio = repelem(ratios(:), numel(anglesDeg));
candidateAngle = repmat(anglesDeg(:), numel(ratios), 1);
nEllipse = numel(candidateRatio);
nStim = size(G.RTAB384, 1);
nSites = numel(base.siteIds);
nFolds = size(base.bestGaussianByFold, 2);
assert(nStim == 384 && nSites == 256 && nFolds == 5);
targetYellow = G.RTAB384(:, 8) == 2;
assert(all(ismember(G.RTAB384(:, 8), [1 2])));

% Average 4-by-4 pixel blocks before evaluating the candidate ellipses.
% A sparse matrix is efficient because visible capsule masks occupy few blocks.
downsample = 4;
W = 1024;
H = 768;
assert(mod(W, downsample) == 0 && mod(H, downsample) == 0);
xBlock = (1 + (downsample - 1) / 2:downsample:W) - W / 2;
yBlock = H / 2 - (1 + (downsample - 1) / 2:downsample:H);
[xx, yy] = meshgrid(xBlock, yBlock);
nPixels = numel(xx);
rowsT = cell(nStim, 1);
colsT = cell(nStim, 1);
valuesT = cell(nStim, 1);
rowsD = cell(nStim, 1);
colsD = cell(nStim, 1);
valuesD = cell(nStim, 1);
for stim = 1:nStim
    [~, masks] = render_stim_with_masks2(G.ALLCOORDS, G.RTAB384, stim, ...
        'ImageSize', [W H], 'DrawDots', false);
    if targetYellow(stim)
        maskT = masks.yellowArm;
        maskD = masks.purple;
    else
        maskT = masks.purple;
        maskD = masks.yellowArm;
    end
    blockT = block_average(maskT, downsample, H, W);
    blockD = block_average(maskD, downsample, H, W);
    [colsT{stim}, ~, valuesT{stim}] = find(blockT(:));
    [colsD{stim}, ~, valuesD{stim}] = find(blockD(:));
    rowsT{stim} = repmat(stim, numel(colsT{stim}), 1);
    rowsD{stim} = repmat(stim, numel(colsD{stim}), 1);
end
maskT = sparse(vertcat(rowsT{:}), vertcat(colsT{:}), vertcat(valuesT{:}), ...
    nStim, nPixels);
maskD = sparse(vertcat(rowsD{:}), vertcat(colsD{:}), vertcat(valuesD{:}), ...
    nStim, nPixels);
clear rowsT colsT valuesT rowsD colsD valuesD

uniqueCircle = unique(base.bestGaussianByFold(:));
assert(all(isfinite(uniqueCircle)) && all(uniqueCircle >= 1));
nCircle = numel(uniqueCircle);
ellipseT = zeros(nStim, nEllipse, nCircle, 'single');
ellipseD = zeros(nStim, nEllipse, nCircle, 'single');
circleTApprox = zeros(nStim, nCircle, 'single');
circleDApprox = zeros(nStim, nCircle, 'single');
fprintf('Nilson IT ellipse pilot: %d unique fold-selected circles, %d ellipse shapes each\n', ...
    nCircle, nEllipse);
for iCircle = 1:nCircle
    j = uniqueCircle(iCircle);
    cx = base.gaussianCenterX(j);
    cy = base.gaussianCenterY(j);
    sigma = base.gaussianSigmaPx(j);
    dx = xx(:) - cx;
    dy = yy(:) - cy;
    K = zeros(nPixels, 1 + nEllipse);
    K(:, 1) = exp(-0.5 * (dx.^2 + dy.^2) / sigma^2);
    for k = 1:nEllipse
        theta = deg2rad(candidateAngle(k));
        u = cos(theta) * dx + sin(theta) * dy;
        v = -sin(theta) * dx + cos(theta) * dy;
        major = sigma * sqrt(candidateRatio(k));
        minor = sigma / sqrt(candidateRatio(k));
        K(:, k + 1) = exp(-0.5 * ((u / major).^2 + (v / minor).^2));
    end
    factor = downsample^2 * 1e6 / (2 * pi * sigma^2);
    featureT = bsxfun(@rdivide, factor * (maskT * K), P.OUT.areaTarget);
    featureD = bsxfun(@rdivide, factor * (maskD * K), P.OUT.areaDistractor);
    circleTApprox(:, iCircle) = single(featureT(:, 1));
    circleDApprox(:, iCircle) = single(featureD(:, 1));
    ellipseT(:, :, iCircle) = single(featureT(:, 2:end));
    ellipseD(:, :, iCircle) = single(featureD(:, 2:end));
    if mod(iCircle, 100) == 0 || iCircle == nCircle
        fprintf('  Gaussian center %d/%d\n', iCircle, nCircle);
    end
end
clear maskT maskD K

circleT = double(C.overlapPurple);
circleD = double(C.overlapYellow);
circleT(targetYellow, :) = double(C.overlapYellow(targetYellow, :));
circleD(targetYellow, :) = double(C.overlapPurple(targetYellow, :));
circleT = 1e6 * bsxfun(@rdivide, circleT, P.OUT.areaTarget);
circleD = 1e6 * bsxfun(@rdivide, circleD, P.OUT.areaDistractor);
approxError = [];
for iCircle = 1:nCircle
    j = uniqueCircle(iCircle);
    refT = circleT(:, j);
    refD = circleD(:, j);
    hasT = refT > 0.05 * max(refT);
    hasD = refD > 0.05 * max(refD);
    approxError = [approxError; ...
        abs(double(circleTApprox(hasT, iCircle)) - refT(hasT)) ./ refT(hasT); ...
        abs(double(circleDApprox(hasD, iCircle)) - refD(hasD)) ./ refD(hasD)]; %#ok<AGROW>
end
approxError = sort(approxError(isfinite(approxError)));
approxMedian = median(approxError);
approxP95 = approxError(max(1, ceil(0.95 * numel(approxError))));
fprintf('Circle overlap approximation: median relative error %.2f%%, 95th percentile %.2f%%\n', ...
    100 * approxMedian, 100 * approxP95);

Z = [ones(nStim, 1) double(targetYellow)];
circleSSE = zeros(nSites, 3);
flexSSE = zeros(nSites, 3);
baselineSSE = zeros(nSites, 1);
chosenShape = zeros(nSites, nFolds); % 0 = circle, 1..8 = ellipse
for iSite = 1:nSites
    siteId = double(base.siteIds(iSite));
    y = squeeze(double(R.meanAct(siteId, :, 3))).';
    ySq = squeeze(double(R.meanSqAct(siteId, :, 3))).';
    if isvector(R.nTrials)
        trials = double(R.nTrials(:));
    else
        trials = double(R.nTrials(siteId, :)).';
    end
    variance = max(0, ySq - y.^2) ./ max(trials - 1, 1);
    variance(trials <= 1) = NaN;
    valid = isfinite(y) & isfinite(variance) & variance > 0;
    assert(nnz(valid) >= 80, 'An existing fit site lacks sufficient responses.');
    floorValue = max(median(variance(valid)) * 1e-3, 1e-6);
    weights = nan(nStim, 1);
    weights(valid) = 1 ./ max(variance(valid), floorValue);
    for iFold = 1:nFolds
        train = valid & base.fold ~= iFold;
        test = valid & base.fold == iFold;
        j = base.bestGaussianByFold(iSite, iFold);
        iCircle = find(uniqueCircle == j, 1);
        tCircle = circleT(:, j);
        dCircle = circleD(:, j);
        [circlePart, circleTrainJoint] = model_sse( ...
            y, weights, Z, tCircle, dCircle, train, test);
        circleSSE(iSite, :) = circleSSE(iSite, :) + circlePart;
        selectedTrainSSE = circleTrainJoint;
        selected = 0;
        for k = 1:nEllipse
            [~, trainJoint] = model_sse(y, weights, Z, ...
                double(ellipseT(:, k, iCircle)), double(ellipseD(:, k, iCircle)), ...
                train, test);
            if trainJoint < selectedTrainSSE
                selectedTrainSSE = trainJoint;
                selected = k;
            end
        end
        chosenShape(iSite, iFold) = selected;
        if selected == 0
            flexPart = circlePart;
        else
            flexPart = model_sse(y, weights, Z, ...
                double(ellipseT(:, selected, iCircle)), ...
                double(ellipseD(:, selected, iCircle)), train, test);
        end
        flexSSE(iSite, :) = flexSSE(iSite, :) + flexPart;
        baselineSSE(iSite) = baselineSSE(iSite) + baseline_sse(y, weights, Z, train, test);
    end
end

circleR2 = 1 - bsxfun(@rdivide, circleSSE, baselineSSE);
flexR2 = 1 - bsxfun(@rdivide, flexSSE, baselineSSE);
assert(max(abs(circleR2(:) - base.lateR2(:))) < 1e-8, ...
    'Circular baseline does not reproduce the original full-grid analysis.');
deltaR2 = flexR2 - circleR2;
OUT = struct();
OUT.siteIds = base.siteIds;
OUT.fold = base.fold;
OUT.settings = struct('downsamplePx', downsample, 'axisRatios', ratios, ...
    'anglesDeg', anglesDeg, 'centersFixedWithinFold', true);
OUT.circleR2 = circleR2;
OUT.ellipseOrCircleR2 = flexR2;
OUT.deltaR2 = deltaR2;
OUT.chosenShape = chosenShape;
OUT.candidateRatio = candidateRatio;
OUT.candidateAngleDeg = candidateAngle;
OUT.circleApproxMedianRelativeError = approxMedian;
OUT.circleApproxP95RelativeError = approxP95;
save(fullfile(resultDir, 'ellipse_mask_pilot_N.mat'), 'OUT', '-v7.3');
plot_summary(OUT, fullfile(resultDir, 'ellipse_mask_pilot_N.png'));
fprintf('Target-only held-out R2: circle median %.3f, ellipse-or-circle median %.3f, median paired delta %.4f; improved %d/%d sites\n', ...
    median(circleR2(:, 1)), median(flexR2(:, 1)), median(deltaR2(:, 1)), ...
    nnz(deltaR2(:, 1) > 0), nSites);
fprintf('Joint held-out R2: circle median %.3f, ellipse-or-circle median %.3f, median paired delta %.4f; improved %d/%d sites\n', ...
    median(circleR2(:, 3)), median(flexR2(:, 3)), median(deltaR2(:, 3)), ...
    nnz(deltaR2(:, 3) > 0), nSites);
fprintf('Ellipse selected in %d/%d training folds\n', nnz(chosenShape), numel(chosenShape));
end

function block = block_average(mask, step, H, W)
pixels = reshape(double(mask), step, H / step, step, W / step);
block = squeeze(mean(mean(pixels, 1), 3));
end

function ss = baseline_sse(y, w, Z, train, test)
coef = weighted_coefficients(y(train), w(train), Z(train, :));
residual = y(test) - Z(test, :) * coef;
ss = sum(w(test) .* residual.^2);
end

function [testSSE, trainJointSSE] = model_sse(y, w, Z, t, d, train, test)
X = {[Z t], [Z d], [Z t d]};
testSSE = zeros(1, 3);
for iModel = 1:3
    coef = weighted_coefficients(y(train), w(train), X{iModel}(train, :));
    residual = y(test) - X{iModel}(test, :) * coef;
    testSSE(iModel) = sum(w(test) .* residual.^2);
    if iModel == 3
        trainResidual = y(train) - X{iModel}(train, :) * coef;
        trainJointSSE = sum(w(train) .* trainResidual.^2);
    end
end
end

function coef = weighted_coefficients(y, w, X)
rootW = sqrt(w);
coef = bsxfun(@times, X, rootW) \ (rootW .* y);
end

function plot_summary(OUT, outPath)
f = figure('Color', 'w', 'Position', [100 100 1200 510], 'Visible', 'off');
labels = {'Target-only', 'Joint target + distractor'};
modelCols = [1 3];
for panel = 1:2
    col = modelCols(panel);
    ax = subplot(1, 2, panel);
    hold(ax, 'on');
    lim = [-0.15 0.65];
    shown = OUT.circleR2(:, col) >= lim(1) & OUT.circleR2(:, col) <= lim(2) & ...
        OUT.ellipseOrCircleR2(:, col) >= lim(1) & ...
        OUT.ellipseOrCircleR2(:, col) <= lim(2);
    scatter(ax, OUT.circleR2(shown, col), OUT.ellipseOrCircleR2(shown, col), ...
        25, [0.16 0.47 0.69], 'filled', 'MarkerFaceAlpha', 0.65);
    plot(ax, lim, lim, 'k:', 'LineWidth', 1.3);
    xlim(ax, lim);
    ylim(ax, lim);
    axis(ax, 'square');
    grid(ax, 'on');
    xlabel(ax, 'Circle: held-out R^2');
    ylabel(ax, 'Circle or ellipse: held-out R^2');
    title(ax, labels{panel});
    text(ax, 0.04, 0.96, sprintf(['Median paired change = %.4f\n' ...
        'Improved: %d/%d sites\nShown: %d/%d; full sample used for statistics'], ...
        median(OUT.deltaR2(:, col)), nnz(OUT.deltaR2(:, col) > 0), ...
        numel(OUT.siteIds), nnz(shown), numel(OUT.siteIds)), ...
        'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'BackgroundColor', 'w', 'Margin', 3);
end
print(f, outPath, '-dpng', '-r160');
close(f);
end
