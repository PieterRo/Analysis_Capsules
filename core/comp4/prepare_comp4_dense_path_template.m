function T = prepare_comp4_dense_path_template(object)
% Build a reusable within-object path graph with dense travel directions.

xGrid = floor(min(double(object.X)))-2:ceil(max(double(object.X)))+2;
yGrid = floor(min(double(object.Y)))-2:ceil(max(double(object.Y)))+2;
[X,Y] = meshgrid(xGrid,yGrid);
mask = inpolygon(X,Y,double(object.X),double(object.Y));
assert(any(mask(:)),'The object mask is empty.');
nodeId = zeros(size(mask),'uint32');
nodeId(mask) = 1:nnz(mask);
[row,col] = find(mask);
nodeX = double(xGrid(col(:)));
nodeY = double(yGrid(row(:)));
radius = bwdist(~mask);
radiusNodes = double(radius(mask));
cueNodes = zeros(2,1);
for cueIndex = 1:2
    cue = double(object.cues(cueIndex,1:2));
    [~,cueNodes(cueIndex)] = min( ...
        (nodeX-cue(1)).^2+(nodeY-cue(2)).^2);
end

maxOffset = 4;
maxDirections = (maxOffset+1)*(2*maxOffset+1);
starts = cell(maxDirections,1);
ends = cell(maxDirections,1);
lengths = cell(maxDirections,1);
nDirections = 0;
for dr = 0:maxOffset
    for dc = -maxOffset:maxOffset
        if (dr==0 && dc<=0) || gcd(dr,abs(dc))~=1
            continue;
        end
        r = max(1,1-dr):min(size(mask,1),size(mask,1)-dr);
        c = max(1,1-dc):min(size(mask,2),size(mask,2)-dc);
        [R,C] = ndgrid(r,c);
        first = sub2ind(size(mask),R(:),C(:));
        second = sub2ind(size(mask),R(:)+dr,C(:)+dc);
        endpointsInside = mask(first) & mask(second);
        first = first(endpointsInside);
        second = second(endpointsInside);
        x0 = double(xGrid(C(endpointsInside)));
        y0 = double(yGrid(R(endpointsInside)));
        x0 = x0(:);
        y0 = y0(:);
        step = hypot(dr,dc);
        safe = radius(first)>step/2+1 & ...
            radius(second)>step/2+1;
        keep = safe;
        nearEdge = find(~safe);
        if ~isempty(nearEdge)
            nInterior = max(1,ceil(2*step)-1);
            inside = true(numel(nearEdge),1);
            for sample = 1:nInterior
                fraction = sample/(nInterior+1);
                inside = inside & inpolygon( ...
                    x0(nearEdge)+fraction*dc, ...
                    y0(nearEdge)+fraction*dr, ...
                    double(object.X),double(object.Y));
            end
            keep(nearEdge) = inside;
        end
        nDirections = nDirections+1;
        starts{nDirections} = double(nodeId(first(keep)));
        ends{nDirections} = double(nodeId(second(keep)));
        lengths{nDirections} = repmat(step,nnz(keep),1);
    end
end
edgeStart = vertcat(starts{1:nDirections});
edgeEnd = vertcat(ends{1:nDirections});
edgeLength = vertcat(lengths{1:nDirections});
pixelGraph = graph(edgeStart,edgeEnd,edgeLength,nnz(mask));
pixelCanonical = distances(pixelGraph,cueNodes);
assert(all(isfinite(pixelCanonical(:))), ...
    'The object graph is disconnected from a cue.');
T = struct('xGrid',xGrid,'yGrid',yGrid,'mask',mask, ...
    'nodeX',nodeX,'nodeY',nodeY, ...
    'nodeId',nodeId,'radiusNodes',radiusNodes, ...
    'edgeStart',edgeStart,'edgeEnd',edgeEnd, ...
    'edgeLength',edgeLength,'cueNodes',cueNodes, ...
    'pixelCanonical',pixelCanonical);
end
