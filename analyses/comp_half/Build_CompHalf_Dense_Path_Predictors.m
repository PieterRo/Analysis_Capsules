function OUT = Build_CompHalf_Dense_Path_Predictors(varargin)
% Recompute pixel and growth-cone RF distances on one dense path graph.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
parse(p,varargin{:});
opt = p.Results;
inputDir = fullfile(char(opt.InputRoot),'metadata');
outputDir = fullfile(char(opt.OutputRoot),'metadata');
oldFile = fullfile(inputDir,'comp_half_growth_cone_predictors_N.mat');
A = load(oldFile,'OUT'); old = A.OUT;
A = load(old.sourceRFFile,'VIS'); RF = A.VIS;
A = load(old.sourceSessionFile,'ALLMAT','ALLCOORDS'); session = A;
G = load(old.sourceGeometryFiles{1},'temp_figures');
H = load(old.sourceGeometryFiles{2},'temp_figures');
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};
assert(isequal(size(old.growthCone),[1024 149]) && ...
    isequal(size(RF.visibleClass),[1024 596]));
growthCone = nan(1024,149);
pixelPathPx = nan(1024,149);
scaleCounts = zeros(4,1);
for type = 1:2
    for c = 1:2
        code = 2*(type-1)+c;
        object = objects{type}{c};
        template = prepare_comp4_dense_path_template(object);
        quartets = find(any(old.objectCode==code,1));
        fprintf('%s: %d quartets, %d nodes, %d edges\n', ...
            old.objectCodeLabels(code+1),numel(quartets), ...
            nnz(template.mask),numel(template.edgeLength));
        growth = compute_comp4_dense_growth_distances( ...
            template,1,old.pixelsPerDegree,0);
        for q = quartets
            site = find(old.objectCode(:,q)==code);
            if isempty(site); continue; end
            stimulus = 4*(q-1)+1;
            row = double(session.ALLMAT(stimulus,:));
            coordinates = session.ALLCOORDS.( ...
                sprintf('stim_%d',stimulus));
            [transforms,info] = recover_comp4_object_transforms( ...
                objects{type},row,coordinates);
            transform = transforms{c};
            assert(abs(transform.scale-old.scaleByObject(q,code))<1e-9 && ...
                info.cueIndex(c)==old.cueByObject(q,code), ...
                'Scale or cue changed for quartet %d.',q);
            displayXY = [double(RF.xRF(site)) ...
                double(RF.yRF(site))];
            canonical = ((displayXY-transform.targetOrigin)/ ...
                transform.scale)/transform.rotation+ ...
                transform.sourceOrigin;
            node = sampleNodes(template,canonical);
            cue = old.cueByObject(q,code);
            growthCone(site,q) = growth(cue,node).';
            pixelPathPx(site,q) = ...
                template.pixelCanonical(cue,node).'*transform.scale;
        end
        scaleCounts(code) = 1;
        clear template growth
    end
end
assert(isequal(isfinite(growthCone),isfinite(old.growthCone)) && ...
    isequal(isfinite(pixelPathPx),isfinite(old.growthCone)), ...
    'The dense predictor changed site-quartet eligibility.');
OUT = struct('growthCone',growthCone,'pixelPathPx',pixelPathPx, ...
    'objectCode',old.objectCode,'activeCue',old.activeCue, ...
    'scaleCounts',scaleCounts, ...
    'pixelsPerDegree',old.pixelsPerDegree, ...
    'minimumInscribedDiameterDeg',0, ...
    'sourceOldPredictorFile',oldFile, ...
    'description',['Same single-object RF site-quartets as the old ' ...
    'CompHalf predictor. Pixel and growth-cone distances use the ' ...
    'same dense-direction within-object graph; pixel distances ' ...
    'are in display pixels and growth-cone costs are exactly ' ...
    'scale invariant (no minimum cone diameter).']);
if ~isfolder(outputDir); mkdir(outputDir); end
OUT.resultFile = fullfile(outputDir, ...
    'comp_half_dense_path_predictors_scale_invariant_N.mat');
save(OUT.resultFile,'OUT','-v7.3');
fprintf('Saved %d matched site-quartet distances to %s\n', ...
    nnz(isfinite(growthCone)),OUT.resultFile);
end

function node = sampleNodes(template,xy)
column = round(double(xy(:,1))-template.xGrid(1))+1;
row = round(double(xy(:,2))-template.yGrid(1))+1;
node = zeros(size(row));
inGrid = row>=1 & row<=size(template.mask,1) & ...
    column>=1 & column<=size(template.mask,2);
linear = sub2ind(size(template.mask),row(inGrid),column(inGrid));
inside = false(size(row));
inside(inGrid) = template.mask(linear);
if any(inside)
    linearInside = sub2ind(size(template.mask), ...
        row(inside),column(inside));
    node(inside) = template.nodeId(linearInside);
end
for i = find(~inside & all(isfinite(xy),2)).'
    [~,node(i)] = min((template.nodeX-xy(i,1)).^2+ ...
        (template.nodeY-xy(i,2)).^2);
end
assert(all(node>0),'A canonical RF could not be mapped to an object node.');
end
