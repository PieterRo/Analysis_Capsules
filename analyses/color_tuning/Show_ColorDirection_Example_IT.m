function OUT = Show_ColorDirection_Example_IT(varargin)
%SHOW_COLORDIRECTION_EXAMPLE_IT Illustrate one strong IT color-direction site.
%
% The five panels show the complementary color arrangements with the
% largest late response difference among arrangements near the fitted
% preferred direction. Responses are averaged across the two target
% assignments before the color-direction contrast is computed.

p = inputParser;
p.addParameter('SiteGlobal', [], ...
    @(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x)));
p.addParameter('NExamples', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('MaxPreferenceOffsetDeg', 60, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x <= 180);
p.addParameter('SaveFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
resultFile = fullfile(cfg.resultsDir, ...
    'Color_direction_tuning_IT_respSNR0p7_N.mat');
geometryFile = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
assert(isfile(resultFile), 'Missing %s. Run Color_direction_tuning_IT first.', ...
    resultFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);

S = load(resultFile, 'OUT');
C = S.OUT;
G = load(geometryFile, 'ALLCOORDS', 'RTAB384', 'RFrange', 'Tall_IT');
globalSites = double(G.RFrange(:));

if isempty(opt.SiteGlobal)
    candidates = find(C.late.significantFDR & ...
        isfinite(C.late.partialRSquaredPct));
    assert(~isempty(candidates), 'No late FDR-significant sites are available.');
    [~, best] = max(C.late.partialRSquaredPct(candidates));
    siteLocal = candidates(best);
    selectionLabel = 'highest late partial R^2 among FDR-significant sites';
else
    siteLocal = find(globalSites == opt.SiteGlobal, 1);
    assert(~isempty(siteLocal), 'Global site %g is not in the IT site range.', ...
        opt.SiteGlobal);
    assert(C.late.includedSite(siteLocal), ...
        'Global site %g was not included in the color-direction fit.', ...
        opt.SiteGlobal);
    selectionLabel = 'requested site';
end

responseRow = find(C.siteIndexLocal == siteLocal, 1);
assert(~isempty(responseRow), ...
    'No stored target-balanced response was found for local site %d.', siteLocal);

pairA = C.complementaryConfigurations(:, 1);
pairB = C.complementaryConfigurations(:, 2);
responseLate = squeeze(double(C.configurationResponse(responseRow, :, 3)));
responseLate = responseLate(:);
delta = responseLate(pairA) - responseLate(pairB);
thetaA = double(C.configurationThetaDeg(pairA));
candidateDirection = mod(thetaA, 360);
candidateDirection(delta < 0) = mod(candidateDirection(delta < 0) + 180, 360);
preferenceOffset = abs(angleDifference(candidateDirection, ...
    C.late.preferredDirectionDeg(siteLocal)));
valid = isfinite(delta) & isfinite(thetaA) & ...
    preferenceOffset <= opt.MaxPreferenceOffsetDeg;
assert(nnz(valid) >= opt.NExamples, ...
    ['Only %d configurations lie within %.1f deg of the fitted preference; ' ...
    'reduce NExamples or increase MaxPreferenceOffsetDeg.'], ...
    nnz(valid), opt.MaxPreferenceOffsetDeg);
[~, order] = sort(abs(delta(valid)), 'descend');
validPairs = find(valid);
selectedPairs = validPairs(order(1:min(opt.NExamples, numel(order))));

nExamples = numel(selectedPairs);
shownConfiguration = nan(nExamples, 1);
oppositeConfiguration = nan(nExamples, 1);
shownDirectionDeg = nan(nExamples, 1);
shownResponse = nan(nExamples, 1);
oppositeResponse = nan(nExamples, 1);
shownDelta = nan(nExamples, 1);
stimShown = nan(nExamples, 1);
rfXpx = nan(nExamples, 1);
rfYpx = nan(nExamples, 1);

for example = 1:nExamples
    pair = selectedPairs(example);
    if delta(pair) >= 0
        shownConfiguration(example) = pairA(pair);
        oppositeConfiguration(example) = pairB(pair);
        shownDirectionDeg(example) = mod(thetaA(pair), 360);
        shownDelta(example) = delta(pair);
    else
        shownConfiguration(example) = pairB(pair);
        oppositeConfiguration(example) = pairA(pair);
        shownDirectionDeg(example) = mod(thetaA(pair) + 180, 360);
        shownDelta(example) = -delta(pair);
    end
    shownResponse(example) = responseLate(shownConfiguration(example));
    oppositeResponse(example) = responseLate(oppositeConfiguration(example));
    stimShown(example) = C.configurationStimuli(shownConfiguration(example), 1);
    rfXpx(example) = G.Tall_IT(stimShown(example)).T.x_px(siteLocal);
    rfYpx(example) = G.Tall_IT(stimShown(example)).T.y_px(siteLocal);
end

[~, shownOrder] = sort(shownDirectionDeg);
shownConfiguration = shownConfiguration(shownOrder);
oppositeConfiguration = oppositeConfiguration(shownOrder);
shownDirectionDeg = shownDirectionDeg(shownOrder);
shownResponse = shownResponse(shownOrder);
oppositeResponse = oppositeResponse(shownOrder);
shownDelta = shownDelta(shownOrder);
stimShown = stimShown(shownOrder);
rfXpx = rfXpx(shownOrder);
rfYpx = rfYpx(shownOrder);

OUT = struct();
OUT.siteLocal = siteLocal;
OUT.siteGlobal = globalSites(siteLocal);
OUT.selectionLabel = selectionLabel;
OUT.preferredDirectionDeg = C.late.preferredDirectionDeg(siteLocal);
OUT.partialRSquaredPct = C.late.partialRSquaredPct(siteLocal);
OUT.pValue = C.late.pValue(siteLocal);
OUT.maxPreferenceOffsetDeg = opt.MaxPreferenceOffsetDeg;
OUT.shownConfiguration = shownConfiguration;
OUT.oppositeConfiguration = oppositeConfiguration;
OUT.stimShown = stimShown;
OUT.shownDirectionDeg = shownDirectionDeg;
OUT.shownResponse = shownResponse;
OUT.oppositeResponse = oppositeResponse;
OUT.shownDelta = shownDelta;
OUT.directionDefinition = 'angle from the purple capsule center to yellow';
OUT.responseDefinition = ['mean response across both target assignments, ' ...
    'in spontaneous-SD units'];

fig = makeSiteFigure(G, C, OUT, rfXpx, rfYpx, thetaA, delta);
OUT.figure = fig;
OUT.figureFile = fullfile(cfg.resultsDir, sprintf( ...
    'Color_direction_example_IT_site_%d_N.png', OUT.siteGlobal));
if opt.SaveFigure
    print(fig, OUT.figureFile, '-dpng', '-r180');
    fprintf('Saved %s\n', OUT.figureFile);
end

fprintf(['IT color-direction example: global site %d, pref %.1f deg, ' ...
    'late partial R^2 %.1f%%, p=%.3g.\n'], OUT.siteGlobal, ...
    OUT.preferredDirectionDeg, OUT.partialRSquaredPct, OUT.pValue);
fprintf('Shown directions (purple to yellow):');
fprintf(' %.0f', OUT.shownDirectionDeg);
fprintf(' deg.\n');
fprintf('Target-balanced response differences:');
fprintf(' %.2f', OUT.shownDelta);
fprintf(' spontaneous SD.\n');
end

function fig = makeSiteFigure(G, C, S, rfXpx, rfYpx, thetaA, delta)
nExamples = numel(S.stimShown);
figW = max(1500, 245 * nExamples + 360);
figH = 500;
prefDeg = mod(S.preferredDirectionDeg, 360);
fig = figure('Color', 'w', ...
    'Name', sprintf('IT color-direction example site %d', S.siteGlobal), ...
    'NumberTitle', 'off', 'Position', [80 120 figW figH]);

left = 0.035;
right = 0.025;
panelGap = 0.014;
polarGap = 0.032;
polarW = 0.17;
panelY = 0.20;
panelH = 0.62;
panelW = (1 - left - right - polarW - polarGap - ...
    panelGap * max(nExamples - 1, 0)) / max(nExamples, 1);
barScale = computeBarScale(S.shownResponse, S.oppositeResponse);

for example = 1:nExamples
    x0 = left + (example - 1) * (panelW + panelGap);
    ax = axes('Parent', fig, 'Position', [x0 panelY panelW panelH]);
    [img, imageH, imageW, footerH, xRF, yRF, colorCenters] = ...
        renderColorStimulus(G.ALLCOORDS, G.RTAB384, S.stimShown(example), ...
        rfXpx(example), rfYpx(example));
    imshow(img, 'Parent', ax, 'InitialMagnification', 'fit');
    axis(ax, 'image');
    axis(ax, 'off');
    hold(ax, 'on');
    rectangle(ax, 'Position', [1 1 imageW-1 imageH-1], ...
        'EdgeColor', [0.78 0.78 0.78], 'LineWidth', 1);
    drawPreferredArrow(ax, imageW, imageH, prefDeg);
    drawColorDirectionArrow(ax, colorCenters.purple, colorCenters.yellow);
    plot(ax, xRF, yRF, 'o', 'MarkerSize', 6, ...
        'MarkerFaceColor', [0.95 0.15 0.15], 'MarkerEdgeColor', 'w', ...
        'LineWidth', 0.8);
    plot(ax, [1 imageW], [imageH+1 imageH+1], '-', ...
        'Color', [0.88 0.88 0.88], 'LineWidth', 1);

    duplicateStimuli = C.configurationStimuli(S.shownConfiguration(example), :);
    title(ax, sprintf('stim %d/%d', duplicateStimuli(1), duplicateStimuli(2)), ...
        'FontSize', 10, 'FontWeight', 'bold');
    footerFrac = footerH / (imageH + footerH);
    oppositeDeg = mod(S.shownDirectionDeg(example) + 180, 360);
    text(ax, 0.5, 0.11 + footerFrac/2, ...
        sprintf('%.0f%c vs %.0f%c | \\Delta_c = +%.2f', ...
        S.shownDirectionDeg(example), char(176), oppositeDeg, char(176), ...
        S.shownDelta(example)), 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 10, 'FontWeight', 'bold', 'Interpreter', 'tex', ...
        'Color', [0.15 0.15 0.15]);
    drawResponseBars(ax, imageW, imageH, footerH, ...
        S.shownResponse(example), S.oppositeResponse(example), ...
        barScale, example == nExamples);
end

xPolar = 1 - right - polarW;
polarAx = polaraxes('Parent', fig, ...
    'Position', [xPolar panelY polarW panelH]);
plotPolarSummary(polarAx, thetaA, delta, S);

annotation(fig, 'textbox', [0.17 0.87 0.66 0.07], ...
    'String', sprintf(['IT site %d (N) | late color direction | ' ...
    'partial R^2 %.1f%% | pref %.0f%c'], S.siteGlobal, ...
    S.partialRSquaredPct, prefDeg, char(176)), 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 17, 'FontWeight', 'bold', 'Color', [0.08 0.08 0.08]);

annotation(fig, 'textbox', [0.035 0.045 0.84 0.04], ...
    'String', ['bars = target-balanced late response for shown versus ' ...
    'color-swapped direction; red dot = RF center; yellow arrow = fitted ' ...
    'preferred direction; black arrow = purple-to-yellow direction; ' ...
    'black curve = circular moving average; dashed ring = zero'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'middle', 'FontSize', 9, ...
    'Color', [0.35 0.35 0.35]);
end

function [imgOut, H, W, footerH, xRFout, yRFout, centers] = ...
        renderColorStimulus(ALLCOORDS, RTAB384, stimNum, xRFpx, yRFpx)
colors = struct();
colors.purple = [0.52 0.30 0.72];
colors.yellowArm = [0.98 0.84 0.08];
colors.yellowDot = [1.00 0.95 0.15];
[img0, ~, meta] = render_stim_with_masks2(ALLCOORDS, RTAB384, stimNum, ...
    'DrawDots', false, 'Background', [0.56 0.56 0.56], 'Colors', colors);
H0 = meta.imageSize(2);
W0 = meta.imageSize(1);
W = 320;
H = 240;
footerH = 96;

if exist('imresize', 'file') == 2
    imgDisplay = imresize(img0, [H W], 'bilinear');
else
    imgDisplay = img0;
    H = H0;
    W = W0;
end
imgOut = ones(H + footerH, W, 3);
imgOut(1:H, :, :) = imgDisplay;

scaleX = W / W0;
scaleY = H / H0;
toDisplay = @(point) [(point(1) + W0/2) * scaleX, ...
    (H0/2 - point(2)) * scaleY];
xRFout = xRFpx * scaleX;
yRFout = yRFpx * scaleY;
junction = double(meta.s(:))';
centerFig = 0.5 * (junction + double(meta.t_fig(:))');
centerBack = 0.5 * (junction + double(meta.t_back(:))');
if meta.figColor == "yellowArm"
    centers.yellow = toDisplay(centerFig);
    centers.purple = toDisplay(centerBack);
else
    centers.purple = toDisplay(centerFig);
    centers.yellow = toDisplay(centerBack);
end
end

function drawPreferredArrow(ax, W, H, prefDeg)
lengthArrow = 0.16 * min(W, H);
x0 = 0.16 * W;
y0 = 0.18 * H;
dx = lengthArrow * cosd(prefDeg);
dy = -lengthArrow * sind(prefDeg);
quiver(ax, x0, y0, dx, dy, 0, 'Color', 'w', ...
    'LineWidth', 3.0, 'MaxHeadSize', 0.9);
quiver(ax, x0, y0, dx, dy, 0, 'Color', [0.98 0.88 0.12], ...
    'LineWidth', 1.8, 'MaxHeadSize', 0.9);
end

function drawColorDirectionArrow(ax, purpleCenter, yellowCenter)
vector = yellowCenter - purpleCenter;
if ~all(isfinite(vector)) || norm(vector) < 1
    return;
end
midpoint = 0.5 * (purpleCenter + yellowCenter);
segment = 0.22 * vector;
origin = midpoint - 0.5 * segment;
quiver(ax, origin(1), origin(2), segment(1), segment(2), 0, ...
    'Color', 'w', 'LineWidth', 2.6, 'MaxHeadSize', 1.2);
quiver(ax, origin(1), origin(2), segment(1), segment(2), 0, ...
    'Color', [0.10 0.10 0.10], 'LineWidth', 1.4, 'MaxHeadSize', 1.2);
end

function drawResponseBars(ax, W, H, footerH, shown, opposite, scale, showScale)
barTop = H + 28;
barBottom = H + footerH - 8;
yZero = round((barTop + barBottom) / 2);
xShown = 0.43 * W;
xOpposite = 0.57 * W;
barW = 0.08 * W;
plot(ax, [0.30*W 0.70*W], [yZero yZero], '-', ...
    'Color', [0.78 0.78 0.78], 'LineWidth', 0.8);
    drawBar(ax, xShown, yZero, barW, shown, scale, barTop, barBottom, ...
    [0.82 0.82 0.82]);
drawBar(ax, xOpposite, yZero, barW, opposite, scale, barTop, barBottom, ...
    [0.32 0.32 0.32]);
text(ax, xShown, barBottom + 2, 'pref', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', 'FontSize', 8.5, 'Color', [0.25 0.25 0.25]);
text(ax, xOpposite, barBottom + 2, 'opp', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', 'FontSize', 8.5, 'Color', [0.25 0.25 0.25]);
if showScale
    drawScaleBar(ax, W, yZero, barTop, barBottom, scale);
end
end

function drawBar(ax, xCenter, yZero, barW, value, scale, barTop, barBottom, color)
if ~(isfinite(value) && isfinite(scale) && scale > 0)
    return;
end
halfRange = 0.44 * (barBottom - barTop);
barH = halfRange * value / scale;
if barH >= 0
    yRect = yZero - barH;
    hRect = barH;
else
    yRect = yZero;
    hRect = -barH;
end
rectangle(ax, 'Position', [xCenter - barW/2, yRect, barW, max(hRect, 1)], ...
    'FaceColor', color, 'EdgeColor', [0.20 0.20 0.20], 'LineWidth', 0.8);
end

function drawScaleBar(ax, W, yZero, barTop, barBottom, scale)
xScale = 0.83 * W;
yTop = barTop + 2;
yBottom = barBottom - 2;
plot(ax, [xScale xScale], [yTop yBottom], '-', ...
    'Color', [0.35 0.35 0.35], 'LineWidth', 0.9);
for y = [yTop yZero yBottom]
    plot(ax, [xScale-6 xScale+6], [y y], '-', ...
        'Color', [0.35 0.35 0.35], 'LineWidth', 0.9);
end
text(ax, xScale + 10, yTop, sprintf('+%.1f', scale), ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
    'FontSize', 8.5, 'Color', [0.25 0.25 0.25]);
text(ax, xScale + 10, yZero, '0', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'middle', 'FontSize', 8.5, ...
    'Color', [0.25 0.25 0.25]);
text(ax, xScale + 10, yBottom, sprintf('-%.1f', scale), ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
    'FontSize', 8.5, 'Color', [0.25 0.25 0.25]);
text(ax, xScale - 4, barBottom + 2, 'SD', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', 8, 'Color', [0.25 0.25 0.25]);
end

function scale = computeBarScale(shown, opposite)
values = abs([shown(:); opposite(:)]);
values = values(isfinite(values));
if isempty(values)
    scale = 0.75;
else
    scale = max([0.75; values]);
end
end

function plotPolarSummary(ax, thetaA, delta, S)
valid = isfinite(thetaA) & isfinite(delta);
theta = mod(thetaA(valid), 360);
effect = delta(valid);
thetaAll = [theta; mod(theta + 180, 360)];
effectAll = [effect; -effect];
thetaShown = mod(S.shownDirectionDeg(:), 360);
effectShown = S.shownDelta(:);
thetaShownAll = [thetaShown; mod(thetaShown + 180, 360)];
effectShownAll = [effectShown; -effectShown];
[thetaSmooth, effectSmooth] = circularMovingAverage(thetaAll, effectAll, 10);

maxAbs = max(abs([effectAll; effectShownAll]));
if ~(isfinite(maxAbs) && maxAbs > 0)
    maxAbs = 1;
end
rZero = 1.25 * maxAbs + 0.05;
rMin = max(0, rZero - 1.10 * maxAbs);
rMax = rZero + 1.10 * maxAbs;

hold(ax, 'on');
polarplot(ax, deg2rad(linspace(0, 360, 361)), ...
    rZero * ones(361, 1), '--', 'Color', [0.65 0.65 0.65], ...
    'LineWidth', 1.0);
for direction = [S.preferredDirectionDeg, mod(S.preferredDirectionDeg + 180, 360)]
    polarplot(ax, deg2rad([direction direction]), [rMin rMax], '--', ...
        'Color', [0.20 0.20 0.20], 'LineWidth', 1.0);
end
polarplot(ax, deg2rad(thetaAll), rZero + effectAll, 'o', ...
    'MarkerSize', 4.2, 'MarkerFaceColor', [0.72 0.72 0.72], ...
    'MarkerEdgeColor', 'none', 'Color', [0.72 0.72 0.72]);
polarplot(ax, deg2rad(thetaShownAll), rZero + effectShownAll, 'o', ...
    'MarkerSize', 5.6, 'MarkerFaceColor', [0.98 0.84 0.08], ...
    'MarkerEdgeColor', [0.20 0.20 0.20], 'LineWidth', 0.8, ...
    'Color', [0.98 0.84 0.08]);
polarplot(ax, deg2rad(thetaSmooth), rZero + effectSmooth, 'k-', ...
    'LineWidth', 1.8);

ax.ThetaLim = [0 360];
ax.ThetaTick = [0 90 180 270];
ax.ThetaZeroLocation = 'right';
ax.ThetaDir = 'counterclockwise';
ax.RLim = [rMin rMax];
ax.RAxisLocation = 135;
ax.RTick = [rZero - maxAbs, rZero, rZero + maxAbs];
ax.RTickLabel = {sprintf('%.1f', -maxAbs), '0', sprintf('%.1f', maxAbs)};
ax.GridAlpha = 0.22;
ax.ThetaColor = [0.25 0.25 0.25];
ax.RColor = [0.25 0.25 0.25];
title(ax, 'Late color-direction summary', ...
    'FontSize', 10, 'FontWeight', 'bold');
end

function [thetaCurve, valueCurve] = circularMovingAverage(thetaDeg, values, nWindow)
[thetaSorted, order] = sort(mod(thetaDeg(:), 360));
valueSorted = values(order);
n = numel(thetaSorted);
valueExtended = [valueSorted; valueSorted; valueSorted];
smoothExtended = movmean(valueExtended, nWindow, 'Endpoints', 'shrink');
valueSmooth = smoothExtended(n+1:2*n);
thetaCurve = [thetaSorted; thetaSorted(1) + 360];
valueCurve = [valueSmooth; valueSmooth(1)];
end

function difference = angleDifference(a, b)
difference = mod(a - b + 180, 360) - 180;
end
