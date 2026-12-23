function P = compute_comp4_growth_cone_predictors( ...
        Tall, objectGeometry, pixelsPerDegree, varargin)
%COMPUTE_COMP4_GROWTH_CONE_PREDICTORS Cue-to-RF path predictors for Comp4.
%
% The growth-cone edge cost follows Jeurissen et al. (2016): edge length
% divided by the mean diameter of the largest inscribed circles at the two
% neighboring pixels. Inscribed-circle diameters are floored at 1 degree.

p = inputParser;
p.addParameter('MinimumInscribedDiameterDeg', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('Verbose', true, @(x) islogical(x) && isscalar(x));
p.addParameter('StimuliPerLayout', 4, @(x) isscalar(x) && ismember(x,[2 4]));
p.parse(varargin{:});
opt = p.Results;

assert(isstruct(Tall) && ~isempty(Tall) && ...
    mod(numel(Tall),opt.StimuliPerLayout)==0, ...
    'Tall must contain complete stimulus layouts.');
assert(isstruct(objectGeometry) && ...
    all(isfield(objectGeometry, {'monkey', 'crocodile'})), ...
    'objectGeometry must contain monkey and crocodile fields.');
assert(isnumeric(pixelsPerDegree) && isscalar(pixelsPerDegree) && ...
    isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'pixelsPerDegree must be a finite positive scalar.');

nQuartets = numel(Tall) / opt.StimuliPerLayout;
nSites = height(Tall(1).T);
growthCone = nan(nSites, nQuartets);
pixelPathDeg = nan(nSites, nQuartets);
euclideanDeg = nan(nSites, nQuartets);
objectCode = zeros(nSites, nQuartets, 'uint8');
activeCue = zeros(nSites, nQuartets, 'uint8');

objectNames = {'monkey', 'crocodile'};
templates = cell(2, 1);
pixelMaps = cell(2, 2);
for objectIndex = 1:2
    templates{objectIndex} = prepareObjectTemplate( ...
        objectGeometry.(objectNames{objectIndex}));
    for cueIndex = 1:2
        pixelMaps{objectIndex, cueIndex} = shortestPathMap( ...
            templates{objectIndex}, ...
            templates{objectIndex}.edgeStepCanonical, cueIndex);
    end
end

scaleByObject = nan(nQuartets, 2);
cueByObject = nan(nQuartets, 2);
for quartet = 1:nQuartets
    stimulus = opt.StimuliPerLayout * (quartet - 1) + 1;
    geometry = Tall(stimulus);
    T = geometry.T;
    assert(height(T) == nSites, ...
        'Stimulus %d has an unexpected site count.', stimulus);

    for objectIndex = 1:2
        objectName = objectNames{objectIndex};
        if strcmp(objectName, 'monkey')
            onObject = logical(T.onMonkey);
            onOther = logical(T.onCrocodile);
            canonicalXY = [double(T.monkeyCanonicalX), ...
                double(T.monkeyCanonicalY)];
            transform = geometry.monkeyTransform;
            cueIndex = double(geometry.monkeyCueIndex);
        else
            onObject = logical(T.onCrocodile);
            onOther = logical(T.onMonkey);
            canonicalXY = [double(T.crocodileCanonicalX), ...
                double(T.crocodileCanonicalY)];
            transform = geometry.crocodileTransform;
            cueIndex = double(geometry.crocodileCueIndex);
        end
        assert(ismember(cueIndex, [1 2]), ...
            'Quartet %d has an invalid %s cue index.', quartet, objectName);
        assert(isfinite(transform.scale) && transform.scale > 0, ...
            'Quartet %d has an invalid %s scale.', quartet, objectName);

        scaleByObject(quartet, objectIndex) = double(transform.scale);
        cueByObject(quartet, objectIndex) = cueIndex;
        scaleDegPerCanonicalPixel = double(transform.scale) / ...
            double(pixelsPerDegree);
        template = templates{objectIndex};
        diameterDeg = max(2 * template.radiusCanonicalNodes * ...
            scaleDegPerCanonicalPixel, opt.MinimumInscribedDiameterDeg);
        edgeWeight = template.edgeStepCanonical * ...
            scaleDegPerCanonicalPixel .* 2 ./ ...
            (diameterDeg(template.edgeStart) + ...
             diameterDeg(template.edgeEnd));
        growthMap = shortestPathMap(template, edgeWeight, cueIndex);

        selected = onObject & ~onOther & all(isfinite(canonicalXY), 2);
        selectedSites = find(selected);
        if isempty(selectedSites)
            continue;
        end
        node = sampleTemplateNodes(template, canonicalXY(selected,:));
        valid = node > 0;
        selectedSites = selectedSites(valid);
        node = node(valid);
        cueXY = double(objectGeometry.(objectName).cues(cueIndex, :));

        growthNodes = growthMap(template.mask);
        pixelNodes = pixelMaps{objectIndex, cueIndex}(template.mask);
        growthCone(selectedSites, quartet) = growthNodes(node);
        pixelPathDeg(selectedSites, quartet) = ...
            pixelNodes(node) * scaleDegPerCanonicalPixel;
        euclideanDeg(selectedSites, quartet) = vecnorm( ...
            canonicalXY(selectedSites,:) - cueXY, 2, 2) * ...
            scaleDegPerCanonicalPixel;
        objectCode(selectedSites, quartet) = uint8(objectIndex);
        activeCue(selectedSites, quartet) = uint8(cueIndex);
    end

    if opt.Verbose && (quartet == 1 || mod(quartet, 10) == 0 || ...
            quartet == nQuartets)
        fprintf('Comp4 growth-cone predictors: quartet %d/%d\n', ...
            quartet, nQuartets);
    end
end

assert(isequal(isfinite(growthCone), isfinite(pixelPathDeg)) && ...
    isequal(isfinite(growthCone), isfinite(euclideanDeg)), ...
    'Predictor validity masks disagree.');

diagnostic = repmat(struct('object', '', 'cueIndex', NaN, ...
    'scale', NaN, 'xGrid', [], 'yGrid', [], 'mask', [], ...
    'growthConeMap', [], 'pixelPathMap', []), 2, 2);
for objectIndex = 1:2
    objectName = objectNames{objectIndex};
    template = templates{objectIndex};
    medianScale = median(scaleByObject(:,objectIndex), 'omitnan');
    scaleDegPerCanonicalPixel = medianScale / pixelsPerDegree;
    diameterDeg = max(2 * template.radiusCanonicalNodes * ...
        scaleDegPerCanonicalPixel, opt.MinimumInscribedDiameterDeg);
    edgeWeight = template.edgeStepCanonical * ...
        scaleDegPerCanonicalPixel .* 2 ./ ...
        (diameterDeg(template.edgeStart) + ...
         diameterDeg(template.edgeEnd));
    for cueIndex = 1:2
        diagnostic(objectIndex, cueIndex).object = objectName;
        diagnostic(objectIndex, cueIndex).cueIndex = cueIndex;
        diagnostic(objectIndex, cueIndex).scale = medianScale;
        diagnostic(objectIndex, cueIndex).xGrid = template.xGrid;
        diagnostic(objectIndex, cueIndex).yGrid = template.yGrid;
        diagnostic(objectIndex, cueIndex).mask = template.mask;
        diagnostic(objectIndex, cueIndex).growthConeMap = ...
            shortestPathMap(template, edgeWeight, cueIndex);
        diagnostic(objectIndex, cueIndex).pixelPathMap = ...
            pixelMaps{objectIndex, cueIndex};
    end
end

P = struct();
P.description = ['Comp4 cue-to-RF growth-cone, constant-speed within-' ...
    'object path, and Euclidean predictors. Only monkey-only or ' ...
    'crocodile-only RF centers receive values.'];
P.growthCone = growthCone;
P.pixelPathDeg = pixelPathDeg;
P.euclideanDeg = euclideanDeg;
P.objectCode = objectCode;
P.objectCodeLabels = ["none"; "monkey"; "crocodile"];
P.activeCue = activeCue;
P.scaleByObject = scaleByObject;
P.cueByObject = cueByObject;
P.objectNames = string(objectNames(:));
P.pixelsPerDegree = double(pixelsPerDegree);
P.nSites = nSites;
P.nQuartets = nQuartets;
P.minimumInscribedDiameterDeg = opt.MinimumInscribedDiameterDeg;
P.edgeCostDefinition = ['step length in degrees divided by the mean ' ...
    'of the two neighboring inscribed-circle diameters, after applying ' ...
    'the configured minimum diameter'];
P.diagnostic = diagnostic;
end


function template = prepareObjectTemplate(object)
xGrid = (floor(min(double(object.X))) - 2 : ...
    ceil(max(double(object.X))) + 2);
yGrid = (floor(min(double(object.Y))) - 2 : ...
    ceil(max(double(object.Y))) + 2);
[X, Y] = meshgrid(xGrid, yGrid);
mask = inpolygon(X, Y, double(object.X), double(object.Y));
assert(any(mask(:)), 'Canonical object mask is empty.');

radiusCanonical = bwdist(~mask);
nodeId = zeros(size(mask));
nodeId(mask) = 1:nnz(mask);
directions = [0 1 1; 1 0 1; 1 1 sqrt(2); 1 -1 sqrt(2)];
edgeStart = cell(4,1);
edgeEnd = cell(4,1);
edgeStep = cell(4,1);
for directionIndex = 1:size(directions,1)
    dr = directions(directionIndex,1);
    dc = directions(directionIndex,2);
    r1 = max(1, 1-dr):min(size(mask,1), size(mask,1)-dr);
    c1 = max(1, 1-dc):min(size(mask,2), size(mask,2)-dc);
    r2 = r1 + dr;
    c2 = c1 + dc;
    first = nodeId(r1,c1);
    second = nodeId(r2,c2);
    valid = first > 0 & second > 0;
    edgeStart{directionIndex} = first(valid);
    edgeEnd{directionIndex} = second(valid);
    edgeStep{directionIndex} = repmat(directions(directionIndex,3), ...
        nnz(valid), 1);
end

nodeX = X(mask);
nodeY = Y(mask);
cueNode = zeros(2,1);
for cueIndex = 1:2
    [~, cueNode(cueIndex)] = min( ...
        (nodeX - double(object.cues(cueIndex,1))).^2 + ...
        (nodeY - double(object.cues(cueIndex,2))).^2);
end

template = struct();
template.xGrid = xGrid;
template.yGrid = yGrid;
template.mask = mask;
template.nodeId = nodeId;
template.nodeX = nodeX;
template.nodeY = nodeY;
template.nNodes = nnz(mask);
template.radiusCanonicalNodes = radiusCanonical(mask);
template.edgeStart = vertcat(edgeStart{:});
template.edgeEnd = vertcat(edgeEnd{:});
template.edgeStepCanonical = vertcat(edgeStep{:});
template.cueNode = cueNode;
end


function distanceMap = shortestPathMap(template, edgeWeight, cueIndex)
assert(numel(edgeWeight) == numel(template.edgeStart), ...
    'One edge weight is required per template edge.');
G = graph(template.edgeStart, template.edgeEnd, double(edgeWeight), ...
    template.nNodes);
distanceNodes = distances(G, template.cueNode(cueIndex));
distanceMap = nan(size(template.mask));
distanceMap(template.mask) = distanceNodes;
end


function node = sampleTemplateNodes(template, xy)
column = round(double(xy(:,1)) - template.xGrid(1)) + 1;
row = round(double(xy(:,2)) - template.yGrid(1)) + 1;
node = zeros(size(row));
inGrid = row >= 1 & row <= size(template.mask,1) & ...
    column >= 1 & column <= size(template.mask,2);
linear = sub2ind(size(template.mask), row(inGrid), column(inGrid));
insideRounded = false(size(row));
insideRounded(inGrid) = template.mask(linear);
if any(insideRounded)
    linearInside = sub2ind(size(template.mask), ...
        row(insideRounded), column(insideRounded));
    node(insideRounded) = template.nodeId(linearInside);
end

needsSnap = find(~insideRounded & all(isfinite(xy), 2));
for index = 1:numel(needsSnap)
    i = needsSnap(index);
    [~, node(i)] = min((template.nodeX - xy(i,1)).^2 + ...
        (template.nodeY - xy(i,2)).^2);
end
end
