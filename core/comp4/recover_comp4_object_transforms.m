function [transforms, info] = recover_comp4_object_transforms( ...
        objects, stimulusRow, coordinates)
%RECOVER_COMP4_OBJECT_TRANSFORMS Recover both recorded object poses.
%
% transforms{1} maps the canonical crocodile to display coordinates and
% transforms{2} maps the canonical monkey. The reconstruction follows the
% original Comp4 generator. The secondary object's two possible reflections
% are resolved using the same RF-exclusion constraint used at generation.

assert(iscell(objects) && numel(objects) == 2, ...
    'objects must be {crocodile, monkey}.');
assert(numel(stimulusRow) >= 7, ...
    'stimulusRow must contain at least seven ALLMAT columns.');
assert(all(isfield(coordinates, {'s', 't_back', 't_fig'})), ...
    'Coordinates must contain s, t_back, and t_fig.');

row = double(stimulusRow(:).');
primaryClass = row(5);
secondaryClass = 3 - primaryClass;
primaryCue = row(7);
foregroundCode = row(4);
assert(ismember(primaryClass, [1 2]), ...
    'Primary object class must be 1 or 2.');
assert(ismember(primaryCue, [1 2]), ...
    'Primary cue index must be 1 or 2.');
assert(ismember(foregroundCode, [1 2]), ...
    'Foreground code must be 1 or 2.');

if foregroundCode == 1
    primaryOuterCue = coordinates.t_back;
    secondaryOuterCue = coordinates.t_fig;
else
    primaryOuterCue = coordinates.t_fig;
    secondaryOuterCue = coordinates.t_back;
end

primaryTargets = double([coordinates.s; primaryOuterCue]);
primarySource = double(objects{primaryClass}.cues( ...
    [primaryCue, 3-primaryCue], :));
primaryTransform = twoPointSimilarity( ...
    primarySource, primaryTargets, false);

rfIndex = row(3) / 2;
if primaryCue == 2
    rfIndex = 4 - rfIndex;
end
assert(rfIndex == floor(rfIndex) && rfIndex >= 1 && ...
    rfIndex <= size(objects{primaryClass}.RFs, 1), ...
    'Cone code does not map to a valid canonical RF index.');
rfCenter = apply_comp4_similarity( ...
    double(objects{primaryClass}.RFs(rfIndex, :)), primaryTransform);
rfRadius = primaryTransform.scale * ...
    double(objects{primaryClass}.mean_size);

secondaryTargets = double([coordinates.s; secondaryOuterCue]);
[secondaryTransform, secondaryReflected, reflectionCost] = ...
    chooseSecondaryTransform(objects{secondaryClass}, secondaryTargets, ...
    rfCenter, rfRadius);

transforms = cell(1, 2);
transforms{primaryClass} = primaryTransform;
transforms{secondaryClass} = secondaryTransform;

cueIndex = ones(1, 2);
cueIndex(primaryClass) = primaryCue;
info = struct();
info.primaryClass = primaryClass;
info.secondaryClass = secondaryClass;
info.cueIndex = cueIndex;
info.secondaryReflected = secondaryReflected;
info.reflectionCost = reflectionCost;
info.rfIndex = rfIndex;
end


function [transform, reflected, cost] = chooseSecondaryTransform( ...
        object, targets, rfCenter, rfRadius)
theta = 0:pi/180:2*pi;
rfX = rfRadius * cos(theta) + rfCenter(1);
rfY = rfRadius * sin(theta) + rfCenter(2);
source = double(object.cues([1 2], :));
polygon = double([object.X(:), object.Y(:)]);
cost = nan(1, 2);
candidates = cell(1, 2);
for idx = 1:2
    candidates{idx} = twoPointSimilarity( ...
        source, double(targets), idx == 2);
    xy = apply_comp4_similarity(polygon, candidates{idx});
    cost(idx) = nnz(inpolygon(rfX, rfY, xy(:,1), xy(:,2)));
end
[~, best] = min(cost);
transform = candidates{best};
reflected = best == 2;
end


function transform = twoPointSimilarity(source, target, reflected)
sourceVector = source(2,:) - source(1,:);
targetVector = target(2,:) - target(1,:);
assert(norm(sourceVector) > 0 && norm(targetVector) > 0, ...
    'Cue points must define nonzero vectors.');

sourceUnit = sourceVector / norm(sourceVector);
targetUnit = targetVector / norm(targetVector);
sourceBasis = [sourceUnit; -sourceUnit(2), sourceUnit(1)];
targetNormal = [-targetUnit(2), targetUnit(1)];
if reflected
    targetNormal = -targetNormal;
end
targetBasis = [targetUnit; targetNormal];

transform = struct();
transform.scale = norm(targetVector) / norm(sourceVector);
transform.rotation = sourceBasis.' * targetBasis;
transform.sourceOrigin = source(1,:);
transform.targetOrigin = target(1,:);
transform.reflected = logical(reflected);
end
