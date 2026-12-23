function OUT = Show_nearest_curve_proximity_six_cases(varargin)
%SHOW_NEAREST_CURVE_PROXIMITY_SIX_CASES Explain the IT color-distance term.

p = inputParser;
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
startPoint = [-2.8 0];
yellowEnd = [2.8 1.7];
purpleEnd = [2.8 -1.7];
capsuleRadius = 0.11;

yellowDirection = yellowEnd - startPoint;
purpleDirection = purpleEnd - startPoint;
purpleUnit = purpleDirection / norm(purpleDirection);
purpleFarNormal = [purpleUnit(2), -purpleUnit(1)];

caseTitle = { ...
    '1. RF on yellow curve'; ...
    '2. RF on purple curve'; ...
    '3. Approximately midway'; ...
    '4. Outside purple, both curves nearby'; ...
    '5. Outside purple, yellow far away'; ...
    '6. Between curves, nearer yellow'};
rfCenter = [ ...
    startPoint + 0.70 * yellowDirection; ...
    startPoint + 0.70 * purpleDirection; ...
    1.20, 0; ...
    startPoint + 0.07 * purpleDirection + 0.24 * purpleFarNormal; ...
    startPoint + 0.78 * purpleDirection + 0.30 * purpleFarNormal; ...
    1.40, 0.68];

nCases = size(rfCenter, 1);
distanceYellow = nan(nCases, 1);
distancePurple = nan(nCases, 1);
nearestYellow = nan(nCases, 2);
nearestPurple = nan(nCases, 2);
for idx = 1:nCases
    [distanceYellow(idx), nearestYellow(idx, :)] = distanceToCapsule( ...
        rfCenter(idx, :), startPoint, yellowEnd, capsuleRadius);
    [distancePurple(idx), nearestPurple(idx, :)] = distanceToCapsule( ...
        rfCenter(idx, :), startPoint, purpleEnd, capsuleRadius);
end
yellowProximity = distancePurple - distanceYellow;

OUT = struct();
OUT.description = ['Six schematic RF positions illustrating the signed ' ...
    'nearest-curve color-proximity predictor used for IT.'];
OUT.distanceDefinition = ['Euclidean distance from the RF center to the ' ...
    'nearest visible point on each capsule.'];
OUT.proximityDefinition = 'distancePurple - distanceYellow';
OUT.decoderPredictorDefinition = ...
    '0.5 * (yellowProximity_configurationA - yellowProximity_configurationB)';
OUT.signConvention = ['Positive: yellow is nearer; negative: purple is ' ...
    'nearer; zero: equal nearest-curve distance.'];
OUT.note = ['Distances in this explanatory figure use schematic units. ' ...
    'The analysis measures pixels and standardizes the predictor per site.'];
OUT.caseTitle = caseTitle;
OUT.rfCenter = rfCenter;
OUT.distanceYellow = distanceYellow;
OUT.distancePurple = distancePurple;
OUT.yellowProximity = yellowProximity;
OUT.nearestYellow = nearestYellow;
OUT.nearestPurple = nearestPurple;

fig = makeFigure(OUT, startPoint, yellowEnd, purpleEnd, capsuleRadius);
OUT.figure = fig;
OUT.figureFile = fullfile(cfg.resultsDir, ...
    'Nearest_curve_color_proximity_six_cases_N.png');
OUT.resultFile = fullfile(cfg.resultsDir, ...
    'Nearest_curve_color_proximity_six_cases_N.mat');
if opt.SaveOutputs
    figureHandle = OUT.figure;
    OUT = rmfield(OUT, 'figure');
    save(OUT.resultFile, 'OUT');
    print(figureHandle, OUT.figureFile, '-dpng', '-r200');
    OUT.figure = figureHandle;
    fprintf('Saved %s\n', OUT.resultFile);
    fprintf('Saved %s\n', OUT.figureFile);
end
end

function fig = makeFigure(OUT, startPoint, yellowEnd, purpleEnd, radius)
yellowFill = [1.00 0.84 0.10];
yellowEdge = [0.72 0.53 0.00];
purpleFill = [0.55 0.30 0.72];
purpleEdge = [0.34 0.14 0.52];
rfColor = [0.84 0.12 0.10];

fig = figure('Color', 'w', 'Position', [70 70 1500 920]);
for idx = 1:numel(OUT.caseTitle)
    ax = subplot(2, 3, idx);
    hold(ax, 'on');
    drawCapsule(ax, startPoint, yellowEnd, radius, yellowFill, yellowEdge);
    drawCapsule(ax, startPoint, purpleEnd, radius, purpleFill, purpleEdge);

    drawDistance(ax, OUT.rfCenter(idx, :), OUT.nearestYellow(idx, :), ...
        OUT.distanceYellow(idx), yellowEdge, 'd_Y');
    drawDistance(ax, OUT.rfCenter(idx, :), OUT.nearestPurple(idx, :), ...
        OUT.distancePurple(idx), purpleEdge, 'd_P');
    scatter(ax, OUT.rfCenter(idx, 1), OUT.rfCenter(idx, 2), 90, ...
        'w', 'filled', 'MarkerEdgeColor', [0.08 0.08 0.08], ...
        'LineWidth', 1.7);
    scatter(ax, OUT.rfCenter(idx, 1), OUT.rfCenter(idx, 2), 20, ...
        rfColor, 'filled');

    delta = OUT.yellowProximity(idx);
    if abs(delta) < 0.005
        interpretation = 'equal distance';
        valueColor = [0.28 0.28 0.28];
    elseif delta > 0
        interpretation = 'yellow nearer';
        valueColor = yellowEdge;
    else
        interpretation = 'purple nearer';
        valueColor = purpleEdge;
    end
    valueText = sprintf(['d_Y = %.2f    d_P = %.2f\n' ...
        '\\Delta_{Y-P} = d_P - d_Y = %+.2f\n%s'], ...
        OUT.distanceYellow(idx), OUT.distancePurple(idx), delta, interpretation);
    text(ax, 0.03, 0.04, valueText, 'Units', 'normalized', ...
        'VerticalAlignment', 'bottom', 'FontSize', 10, ...
        'Color', valueColor, 'BackgroundColor', 'w', 'Margin', 3);

    title(ax, OUT.caseTitle{idx}, 'FontWeight', 'bold', 'FontSize', 12);
    axis(ax, 'equal');
    xlim(ax, [-3.35 3.35]);
    ylim(ax, [-2.45 2.45]);
    set(ax, 'XTick', [], 'YTick', [], 'Color', 'w');
    box(ax, 'on');
end
sgtitle(fig, { ...
    'RF proximity to yellow versus purple capsule curves', ...
    ['Per stimulus: \Delta_{Y-P} = d_P - d_Y; decoder: ' ...
    '0.5(\Delta_A-\Delta_B), then standardized per site']}, ...
    'FontWeight', 'bold', 'FontSize', 15);
end

function drawCapsule(ax, pointA, pointB, radius, faceColor, edgeColor)
polygon = capsulePolygon(pointA, pointB, radius, 24);
patch(ax, polygon(:, 1), polygon(:, 2), faceColor, ...
    'EdgeColor', edgeColor, 'LineWidth', 1.4);
end

function polygon = capsulePolygon(pointA, pointB, radius, nArc)
direction = pointB - pointA;
angle = atan2(direction(2), direction(1));
endAngles = linspace(angle - pi / 2, angle + pi / 2, nArc)';
startAngles = linspace(angle + pi / 2, angle + 3 * pi / 2, nArc)';
endArc = pointB + radius * [cos(endAngles), sin(endAngles)];
startArc = pointA + radius * [cos(startAngles), sin(startAngles)];
polygon = [endArc; startArc];
end

function drawDistance(ax, rfCenter, nearestPoint, distance, color, label)
if distance <= 1e-10
    text(ax, rfCenter(1) + 0.12, rfCenter(2) + 0.13, ...
        sprintf('%s=0', label), 'Color', color, 'FontSize', 9, ...
        'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);
    return;
end
plot(ax, [rfCenter(1), nearestPoint(1)], ...
    [rfCenter(2), nearestPoint(2)], '--', 'Color', color, ...
    'LineWidth', 1.5);
scatter(ax, nearestPoint(1), nearestPoint(2), 24, color, 'filled', ...
    'MarkerEdgeColor', 'w');
midpoint = 0.5 * (rfCenter + nearestPoint);
text(ax, midpoint(1), midpoint(2), label, 'Color', color, ...
    'FontSize', 9, 'FontWeight', 'bold', 'BackgroundColor', 'w', ...
    'Margin', 1, 'HorizontalAlignment', 'center');
end

function [distance, nearestPoint] = distanceToCapsule( ...
        point, segmentStart, segmentEnd, radius)
direction = segmentEnd - segmentStart;
t = dot(point - segmentStart, direction) / dot(direction, direction);
t = min(1, max(0, t));
nearestCenterline = segmentStart + t * direction;
offset = point - nearestCenterline;
centerlineDistance = norm(offset);
if centerlineDistance <= radius
    distance = 0;
    nearestPoint = point;
else
    distance = centerlineDistance - radius;
    nearestPoint = nearestCenterline + radius * offset / centerlineDistance;
end
end
