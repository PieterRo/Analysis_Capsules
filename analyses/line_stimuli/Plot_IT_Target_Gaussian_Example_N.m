function INFO = Plot_IT_Target_Gaussian_Example_N()
% Show a well-predicted Nilson IT site and a target-overlapping stimulus.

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
O = S.OUT;

siteId = 934;
stimId = 244;
siteRow = find(O.siteIds == siteId);
assert(isscalar(siteRow) && isequal(double(R.timeWindows(3, :)), [300 500]));
assert(isequal(O.siteIds(:), P.OUT.siteIds(:)));
stimCount = size(G.RTAB384, 1);
targetYellow = G.RTAB384(:, 8) == 2;
assert(stimCount == 384 && all(ismember(G.RTAB384(:, 8), [1 2])));

targetOverlap = double(C.overlapPurple);
targetOverlap(targetYellow, :) = double(C.overlapYellow(targetYellow, :));
targetOverlap = 1e6 * bsxfun(@rdivide, targetOverlap, P.OUT.areaTarget);
distractorOverlap = double(C.overlapYellow);
distractorOverlap(targetYellow, :) = double(C.overlapPurple(targetYellow, :));
distractorOverlap = 1e6 * bsxfun(@rdivide, distractorOverlap, P.OUT.areaDistractor);

jFull = O.bestGaussianFull(siteRow);
jStimFold = O.bestGaussianByFold(siteRow, O.fold(stimId));
assert(jFull == jStimFold, 'Example stimulus fold uses another Gaussian.');
assert(targetOverlap(stimId, jFull) > distractorOverlap(stimId, jFull), ...
    'Example stimulus does not favor target overlap.');

y = squeeze(double(R.meanAct(siteId, :, 3))).';
ySq = squeeze(double(R.meanSqAct(siteId, :, 3))).';
if isvector(R.nTrials)
    trials = double(R.nTrials(:));
else
    trials = double(R.nTrials(siteId, :)).';
end
v = max(0, ySq - y.^2) ./ max(trials - 1, 1);
v(trials <= 1) = NaN;
valid = isfinite(y) & isfinite(v) & v > 0;
w = nan(stimCount, 1);
varianceFloor = max(median(v(valid)) * 1e-3, 1e-6);
w(valid) = 1 ./ max(v(valid), varianceFloor);
Z = [ones(stimCount, 1) double(targetYellow)];
predicted = nan(stimCount, 1);
baseline = nan(stimCount, 1);
for foldId = 1:5
    train = valid & O.fold ~= foldId;
    test = valid & O.fold == foldId;
    j = O.bestGaussianByFold(siteRow, foldId);
    X = [Z targetOverlap(:, j)];
    rootW = sqrt(w(train));
    coef = bsxfun(@times, X(train, :), rootW) \ (rootW .* y(train));
    baseCoef = bsxfun(@times, Z(train, :), rootW) \ (rootW .* y(train));
    predicted(test) = X(test, :) * coef;
    baseline(test) = Z(test, :) * baseCoef;
end
sse = sum(w(valid) .* (y(valid) - predicted(valid)).^2);
sse0 = sum(w(valid) .* (y(valid) - baseline(valid)).^2);
heldOutR2 = 1 - sse / sse0;
assert(abs(heldOutR2 - O.lateR2(siteRow, 1)) < 1e-8, ...
    'Example fit does not reproduce the stored held-out R-squared.');

W = 1024;
H = 768;
[bitmap, masks] = render_stim_with_masks2(G.ALLCOORDS, G.RTAB384, stimId, ...
    'ImageSize', [W H], 'DrawDots', false);
if targetYellow(stimId)
    targetMask = masks.yellowArm;
    distractorMask = masks.purple;
    targetColor = 'yellow';
    distractorColor = 'purple';
else
    targetMask = masks.purple;
    distractorMask = masks.yellowArm;
    targetColor = 'purple';
    distractorColor = 'yellow';
end
x = (1:W) - W / 2;
yy = H / 2 - (1:H);
[xx, yGrid] = meshgrid(x, yy);
cx = O.gaussianCenterX(jFull);
cy = O.gaussianCenterY(jFull);
sigma = O.gaussianSigmaPx(jFull);
gaussian = exp(-((xx - cx).^2 + (yGrid - cy).^2) / (2 * sigma^2));
targetFraction = sum(gaussian(targetMask)) / sum(gaussian(:));
distractorFraction = sum(gaussian(distractorMask)) / sum(gaussian(:));
assert(targetFraction > distractorFraction);

figureHandle = figure('Color', 'w', 'Position', [100 100 1250 560], 'Visible', 'off');
axFit = subplot(1, 2, 1);
hold(axFit, 'on');
scatter(axFit, predicted(valid), y(valid), 16, [0.60 0.65 0.69], 'filled', ...
    'MarkerFaceAlpha', 0.5);
lims = [min([predicted(valid); y(valid)]) max([predicted(valid); y(valid)])];
pad = 0.05 * diff(lims);
lims = lims + [-pad pad];
plot(axFit, lims, lims, '-', 'Color', [0.22 0.31 0.35], 'LineWidth', 1);
scatter(axFit, predicted(stimId), y(stimId), 110, [0.35 0.14 0.62], ...
    'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 1.2);
xlim(axFit, lims);
ylim(axFit, lims);
axis(axFit, 'square');
grid(axFit, 'on');
xlabel(axFit, 'Held-out model prediction (normalized MUA)');
ylabel(axFit, 'Measured response (normalized MUA)');
title(axFit, sprintf('Site %d | target-only held-out R^2 = %.3f', siteId, heldOutR2));
text(axFit, 0.03, 0.96, sprintf('300-500 ms; N = %d stimuli', nnz(valid)), ...
    'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10);
text(axFit, 0.97, 0.04, sprintf('Purple point: stimulus %d', stimId), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 10, ...
    'Color', [0.35 0.14 0.62]);

axStim = subplot(1, 2, 2);
hold(axStim, 'on');
image(axStim, [x(1) x(end)], [yy(1) yy(end)], bitmap);
angle = linspace(0, 2*pi, 360);
plot(axStim, cx + sigma * cos(angle), cy + sigma * sin(angle), ...
    '-', 'Color', [1 1 1], 'LineWidth', 4);
plot(axStim, cx + sigma * cos(angle), cy + sigma * sin(angle), ...
    '-', 'Color', [0.02 0.29 0.75], 'LineWidth', 2.5);
plot(axStim, cx, cy, '+', 'Color', [0.01 0.20 0.42], ...
    'MarkerSize', 11, 'LineWidth', 2);
allMask = targetMask | distractorMask;
[row, col] = find(allMask);
margin = 70;
axis(axStim, 'image');
xlim(axStim, [max(x(1), min(x(col)) - margin) min(x(end), max(x(col)) + margin)]);
ylim(axStim, [max(yy(end), min(min(yy(row)) - margin, cy - sigma - 25)) ...
    min(yy(1), max(max(yy(row)) + margin, cy + sigma + 25))]);
set(axStim, 'YDir', 'normal');
xlabel(axStim, 'Screen x (pixels from center)');
ylabel(axStim, 'Screen y (pixels from center)');
title(axStim, sprintf('Stimulus %d | target %s, distractor %s', ...
    stimId, targetColor, distractorColor));
text(axStim, 0.03, 0.97, sprintf('Fitted 1-SD circle (radius = %d px)', sigma), ...
    'Units', 'normalized', 'VerticalAlignment', 'top', ...
    'Color', [0.01 0.13 0.27], 'BackgroundColor', 'w', ...
    'Margin', 4, 'FontWeight', 'bold', 'FontSize', 10);

pngPath = fullfile(resultDir, sprintf('target_gaussian_example_site_%d.png', siteId));
svgPath = fullfile(resultDir, sprintf('target_gaussian_example_site_%d.svg', siteId));
print(figureHandle, pngPath, '-dpng', '-r180');
print(figureHandle, svgPath, '-dsvg');
close(figureHandle);

INFO = struct('siteId', siteId, 'stimulusId', stimId, ...
    'heldOutR2', heldOutR2, 'sigmaPx', sigma, ...
    'centerXY', [cx cy], 'targetGaussianMass', targetFraction, ...
    'distractorGaussianMass', distractorFraction, ...
    'pngPath', pngPath, 'svgPath', svgPath);
fprintf('IT site %d, stimulus %d: held-out R2 %.3f; Gaussian mass T %.3f, D %.3f\n', ...
    siteId, stimId, heldOutR2, targetFraction, distractorFraction);
fprintf('Saved %s and %s\n', pngPath, svgPath);
end
