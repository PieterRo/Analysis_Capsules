function [Tall, qc] = build_comp4_rf_tables(ALLCOORDS, ALLMAT, ...
        objects, stimulusConditions, xRF, yRF, areaLabel, pixelsPerDegree)
%BUILD_COMP4_RF_TABLES Build RF membership and dual canonical coordinates.
%
% RF coordinates and ALLCOORDS are both expressed in display-centered
% pixels. Every RF is independently mapped into canonical crocodile and
% monkey coordinates, regardless of which object contains its center.

assert(isnumeric(pixelsPerDegree) && isscalar(pixelsPerDegree) && ...
    isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'pixelsPerDegree must be a finite positive scalar.');
pixelsPerDegree = double(pixelsPerDegree);

xRF = double(xRF(:));
yRF = double(yRF(:));
assert(numel(xRF) == numel(yRF), ...
    'xRF and yRF must have equal lengths.');
nSites = numel(xRF);
if nargin < 7 || isempty(areaLabel)
    areaLabel = repmat("unknown", nSites, 1);
else
    areaLabel = string(areaLabel(:));
    assert(numel(areaLabel) == nSites, ...
        'areaLabel must have one value per RF.');
end

assert(istable(stimulusConditions), ...
    'stimulusConditions must be a table.');
requiredConditions = {'stimulus', 'quartet', 'positionInQuartet', ...
    'frontObject', 'attendedObject', 'attendedColor'};
assert(all(ismember(requiredConditions, ...
    stimulusConditions.Properties.VariableNames)), ...
    'stimulusConditions lacks required variables.');
nStimuli = height(stimulusConditions);
assert(size(ALLMAT, 1) == nStimuli, ...
    'ALLMAT and stimulusConditions must have one row per stimulus.');
assert(isequal(double(stimulusConditions.stimulus(:)), (1:nStimuli).'), ...
    'Stimulus condition rows must be ordered by stimulus number.');

displayRF = [xRF, yRF];
site = (1:nSites).';
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF >= -512 & xRF <= 512 & yRF >= -384 & yRF <= 384;

emptyTransform = struct('scale', NaN, 'rotation', nan(2), ...
    'sourceOrigin', nan(1,2), 'targetOrigin', nan(1,2), ...
    'reflected', false);
Tall = repmat(struct( ...
    'stimNum', NaN, 'quartet', NaN, 'positionInQuartet', NaN, ...
    'frontObject', "", 'attendedObject', "", ...
    'attendedColor', "", 'monkeyColor', "", ...
    'crocodileColor', "", 'monkeyCueIndex', NaN, ...
    'crocodileCueIndex', NaN, 'secondaryReflected', false, ...
    'monkeyTransform', emptyTransform, ...
    'crocodileTransform', emptyTransform, 'T', table()), ...
    nStimuli, 1);

maxRoundTripError = 0;
for stim = 1:nStimuli
    fieldName = sprintf('stim_%d', stim);
    assert(isfield(ALLCOORDS, fieldName), ...
        'ALLCOORDS is missing %s.', fieldName);
    [transforms, transformInfo] = recover_comp4_object_transforms( ...
        objects, ALLMAT(stim,:), ALLCOORDS.(fieldName));

    crocodileCanonical = invert_comp4_similarity( ...
        displayRF, transforms{1});
    monkeyCanonical = invert_comp4_similarity(displayRF, transforms{2});
    crocodileDisplay = apply_comp4_similarity( ...
        double([objects{1}.X(:), objects{1}.Y(:)]), transforms{1});
    monkeyDisplay = apply_comp4_similarity( ...
        double([objects{2}.X(:), objects{2}.Y(:)]), transforms{2});

    onCrocodile = inBounds & inpolygon(xRF, yRF, ...
        crocodileDisplay(:,1), crocodileDisplay(:,2));
    onMonkey = inBounds & inpolygon(xRF, yRF, ...
        monkeyDisplay(:,1), monkeyDisplay(:,2));
    overlap = onCrocodile & onMonkey;
    distanceToCrocodilePx = distanceToPolygon( ...
        displayRF, crocodileDisplay, onCrocodile, inBounds);
    distanceToMonkeyPx = distanceToPolygon( ...
        displayRF, monkeyDisplay, onMonkey, inBounds);
    distanceToNearestObjectPx = min( ...
        distanceToMonkeyPx, distanceToCrocodilePx);
    distanceToMonkeyDeg = distanceToMonkeyPx / pixelsPerDegree;
    distanceToCrocodileDeg = distanceToCrocodilePx / pixelsPerDegree;
    distanceToNearestObjectDeg = ...
        distanceToNearestObjectPx / pixelsPerDegree;

    region = repmat("background", nSites, 1);
    region(onCrocodile & ~onMonkey) = "crocodile";
    region(onMonkey & ~onCrocodile) = "monkey";
    region(overlap) = "overlap";
    region(~inBounds) = "invalid";

    frontObject = string(stimulusConditions.frontObject(stim));
    attendedObject = string(stimulusConditions.attendedObject(stim));
    attendedColor = string(stimulusConditions.attendedColor(stim));
    assert(ismember(frontObject, ["monkey", "crocodile"]), ...
        'Unexpected front object for stimulus %d.', stim);
    assert(ismember(attendedColor, ["purple", "yellow"]), ...
        'Unexpected attended color for stimulus %d.', stim);
    if attendedColor == "purple"
        otherColor = "yellow";
    else
        otherColor = "purple";
    end
    if frontObject == "monkey"
        monkeyColor = attendedColor;
        crocodileColor = otherColor;
        onFrontObject = onMonkey;
        onBackObject = onCrocodile;
    else
        monkeyColor = otherColor;
        crocodileColor = attendedColor;
        onFrontObject = onCrocodile;
        onBackObject = onMonkey;
    end

    visibleObjectAtRF = repmat("background", nSites, 1);
    visibleObjectAtRF(onMonkey & ~onCrocodile) = "monkey";
    visibleObjectAtRF(onCrocodile & ~onMonkey) = "crocodile";
    visibleObjectAtRF(overlap) = frontObject;
    visibleObjectAtRF(~inBounds) = "invalid";

    visibleColorAtRF = repmat("gray", nSites, 1);
    visibleColorAtRF(visibleObjectAtRF == "monkey") = monkeyColor;
    visibleColorAtRF(visibleObjectAtRF == "crocodile") = crocodileColor;
    visibleColorAtRF(~inBounds) = "invalid";

    crocodileCue = double(objects{1}.cues( ...
        transformInfo.cueIndex(1), :));
    monkeyCue = double(objects{2}.cues( ...
        transformInfo.cueIndex(2), :));
    crocodileCueCentered = (crocodileCanonical - crocodileCue) / ...
        double(objects{1}.mean_size);
    monkeyCueCentered = (monkeyCanonical - monkeyCue) / ...
        double(objects{2}.mean_size);

    if attendedObject == "monkey"
        onAttendedObject = onMonkey;
    elseif attendedObject == "crocodile"
        onAttendedObject = onCrocodile;
    else
        error('Unexpected attended object for stimulus %d.', stim);
    end

    T = table(site, areaLabel, xRF, yRF, xRF + 512, 384 - yRF, ...
        inBounds, onMonkey, onCrocodile, overlap, ...
        distanceToMonkeyPx, distanceToCrocodilePx, ...
        distanceToNearestObjectPx, distanceToMonkeyDeg, ...
        distanceToCrocodileDeg, distanceToNearestObjectDeg, region, ...
        onFrontObject, onBackObject, onAttendedObject, ...
        visibleObjectAtRF, visibleColorAtRF, ...
        monkeyCanonical(:,1), monkeyCanonical(:,2), ...
        monkeyCueCentered(:,1), monkeyCueCentered(:,2), ...
        crocodileCanonical(:,1), crocodileCanonical(:,2), ...
        crocodileCueCentered(:,1), crocodileCueCentered(:,2), ...
        'VariableNames', {'site', 'area', 'xDisplay', 'yDisplay', ...
        'xPixel', 'yPixel', 'inBounds', 'onMonkey', 'onCrocodile', ...
        'overlap', 'distanceToMonkeyPx', 'distanceToCrocodilePx', ...
        'distanceToNearestObjectPx', 'distanceToMonkeyDeg', ...
        'distanceToCrocodileDeg', 'distanceToNearestObjectDeg', ...
        'region', ...
        'onFrontObject', 'onBackObject', ...
        'onAttendedObject', 'visibleObjectAtRF', 'visibleColorAtRF', ...
        'monkeyCanonicalX', 'monkeyCanonicalY', ...
        'monkeyCueXNorm', 'monkeyCueYNorm', ...
        'crocodileCanonicalX', 'crocodileCanonicalY', ...
        'crocodileCueXNorm', 'crocodileCueYNorm'});

    validRows = inBounds;
    if any(validRows)
        roundTripMonkey = apply_comp4_similarity( ...
            monkeyCanonical(validRows,:), transforms{2});
        roundTripCrocodile = apply_comp4_similarity( ...
            crocodileCanonical(validRows,:), transforms{1});
        errors = [vecnorm(roundTripMonkey - displayRF(validRows,:), 2, 2); ...
            vecnorm(roundTripCrocodile - displayRF(validRows,:), 2, 2)];
        maxRoundTripError = max(maxRoundTripError, max(errors));
    end

    Tall(stim).stimNum = stim;
    Tall(stim).quartet = double(stimulusConditions.quartet(stim));
    Tall(stim).positionInQuartet = ...
        double(stimulusConditions.positionInQuartet(stim));
    Tall(stim).frontObject = frontObject;
    Tall(stim).attendedObject = attendedObject;
    Tall(stim).attendedColor = attendedColor;
    Tall(stim).monkeyColor = monkeyColor;
    Tall(stim).crocodileColor = crocodileColor;
    Tall(stim).monkeyCueIndex = transformInfo.cueIndex(2);
    Tall(stim).crocodileCueIndex = transformInfo.cueIndex(1);
    Tall(stim).secondaryReflected = transformInfo.secondaryReflected;
    Tall(stim).monkeyTransform = transforms{2};
    Tall(stim).crocodileTransform = transforms{1};
    Tall(stim).T = T;
end

[maxCanonicalDifference, membershipMismatchCount] = ...
    checkQuartetGeometry(Tall);
qc = struct();
qc.maxRoundTripErrorPx = maxRoundTripError;
qc.maxWithinQuartetCanonicalDifference = maxCanonicalDifference;
qc.withinQuartetMembershipMismatchCount = membershipMismatchCount;
qc.nStimuli = nStimuli;
qc.nQuartets = numel(unique(double(stimulusConditions.quartet)));
qc.nSites = nSites;
qc.nFiniteRFs = nnz(isfinite(xRF) & isfinite(yRF));
qc.nInBoundsRFs = nnz(inBounds);

assert(maxRoundTripError < 1e-8, ...
    'Transform round-trip error is unexpectedly large (%.3g px).', ...
    maxRoundTripError);
assert(maxCanonicalDifference < 1e-8, ...
    ['Canonical RF coordinates differ within a quartet (maximum ' ...
    'difference %.3g).'], maxCanonicalDifference);
assert(membershipMismatchCount == 0, ...
    'Object membership differs within one or more quartets.');
end


function [maxDifference, mismatchCount] = checkQuartetGeometry(Tall)
coordinateNames = {'monkeyCanonicalX', 'monkeyCanonicalY', ...
    'crocodileCanonicalX', 'crocodileCanonicalY', ...
    'distanceToMonkeyPx', 'distanceToCrocodilePx', ...
    'distanceToNearestObjectPx', 'distanceToMonkeyDeg', ...
    'distanceToCrocodileDeg', 'distanceToNearestObjectDeg'};
membershipNames = {'onMonkey', 'onCrocodile', 'overlap'};
maxDifference = 0;
mismatchCount = 0;
quartets = unique([Tall.quartet]);
for quartet = quartets
    idx = find([Tall.quartet] == quartet);
    reference = Tall(idx(1)).T;
    for k = 2:numel(idx)
        current = Tall(idx(k)).T;
        for variable = coordinateNames
            delta = abs(reference.(variable{1}) - current.(variable{1}));
            delta = delta(isfinite(delta));
            if ~isempty(delta)
                maxDifference = max(maxDifference, max(delta));
            end
        end
        for variable = membershipNames
            if ~isequal(reference.(variable{1}), current.(variable{1}))
                mismatchCount = mismatchCount + 1;
            end
        end
    end
end
end


function distance = distanceToPolygon(points, polygon, inside, valid)
% Distance to the filled polygon: zero inside, edge distance outside.
polygon = double(polygon);
polygon = [polygon; polygon(1,:)];
distanceSquared = inf(size(points,1), 1);
for segment = 1:size(polygon,1)-1
    a = polygon(segment,:);
    vector = polygon(segment+1,:) - a;
    denominator = sum(vector.^2);
    if denominator == 0
        continue;
    end
    relative = points - a;
    fraction = (relative * vector.') / denominator;
    fraction = max(0, min(1, fraction));
    closest = a + fraction .* vector;
    distanceSquared = min(distanceSquared, ...
        sum((points - closest).^2, 2));
end
distance = sqrt(distanceSquared);
distance(inside) = 0;
distance(~valid) = NaN;
end
