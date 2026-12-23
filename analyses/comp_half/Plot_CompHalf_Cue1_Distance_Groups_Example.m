function OUT = Plot_CompHalf_Cue1_Distance_Groups_Example(varargin)
% Show the six V1 decoder distance bands on one intact cue-1 quartet.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'Quartet',70);
addParameter(p,'CanonicalPanels',false);
addParameter(p,'DistanceMetric','growth_cone');
parse(p,varargin{:});
opt = p.Results;
metric = lower(string(opt.DistanceMetric));
assert(ismember(metric,["growth_cone" "pixel_path" "geodesic_path"]), ...
    'DistanceMetric must be growth_cone, pixel_path, or geodesic_path.');
q = opt.Quartet;
metadataDir = fullfile(char(opt.InputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
decoderFile = fullfile(metadataDir, ...
    'comp_half_attention_decoder_growth_distance_global_bins_insample_min5.mat');
D = load(decoderFile,'OUT'); decoder = D.OUT;
P = load(decoder.sourcePredictorFile,'OUT'); predictor = P.OUT;
G = load(predictor.sourceGeometryFiles{1},'temp_figures');
S = load(predictor.sourceSessionFile,'ALLMAT','ALLCOORDS');
pair = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
row = double(S.ALLMAT(4*(q-1)+1,:));
assert(q>=1 && q<=149 && row(9)==0 && ...
    ismember(q,decoder.eligibleQuartets), ...
    'Select an eligible intact-animal quartet.');
coordinates = S.ALLCOORDS.(sprintf('stim_%d',4*(q-1)+1));
[transforms,info] = recover_comp4_object_transforms( ...
    pair,row,coordinates);
assert(all(info.cueIndex==1), ...
    'This illustration requires cue 1 on both animals.');

% Reuse the analysis path-cost routine at this quartet's actual scale.
T = table(false,true,NaN,NaN,NaN,NaN, ...
    'VariableNames',{'onMonkey','onCrocodile', ...
    'monkeyCanonicalX','monkeyCanonicalY', ...
    'crocodileCanonicalX','crocodileCanonicalY'});
geometry = struct('T',T,'monkeyTransform',transforms{2}, ...
    'crocodileTransform',transforms{1}, ...
    'monkeyCueIndex',1,'crocodileCueIndex',1);
path = compute_comp4_growth_cone_predictors( ...
    repmat(geometry,4,1), ...
    struct('monkey',pair{2},'crocodile',pair{1}), ...
    predictor.pixelsPerDegree, ...
    'MinimumInscribedDiameterDeg', ...
    predictor.minimumInscribedDiameterDeg,'Verbose',false);
geodesicMaps = cell(2,1);
if metric=="geodesic_path"
    for object = 1:2
        if object==1
            diagnostic = path.diagnostic(2,1);
        else
            diagnostic = path.diagnostic(1,1);
        end
        geodesicMaps{object} = shortestInteriorPathMap( ...
            diagnostic,pair{object},1)* ...
            double(transforms{object}.scale);
    end
    finiteDistance = vertcat( ...
        geodesicMaps{1}(isfinite(geodesicMaps{1})), ...
        geodesicMaps{2}(isfinite(geodesicMaps{2})));
    edges = linspace(0,max(finiteDistance),7);
    edges([1 end]) = [-inf inf];
    metricTitle = 'within-object shortest-path groups';
    metricCaption = ['Shortest interior path from C in display pixels; ' ...
        'six equal-width distance bands shared by both animals.'];
    figureStem = 'comp_half_cue1_v1_geodesic_path_groups';
elseif metric=="pixel_path"
    distance = double(predictor.pixelPathDeg( ...
        decoder.area{1}.sites,decoder.eligibleQuartets));
    distance = distance(isfinite(distance))*predictor.pixelsPerDegree;
    distance = sort(distance);
    cuts = round((1:5)*numel(distance)/6);
    for k = 1:numel(cuts)
        while cuts(k)<numel(distance) && ...
                distance(cuts(k))==distance(cuts(k)+1)
            cuts(k) = cuts(k)+1;
        end
    end
    assert(all(cuts<numel(distance)) && all(diff(cuts)>0), ...
        'Pixel-path sextiles cannot be separated.');
    edges = [-inf, ...
        ((distance(cuts)+distance(cuts+1))/2).',inf];
    metricTitle = 'pixel-by-pixel path groups';
    metricCaption = ['Within-object shortest path in display pixels; ' ...
        'six equal-count bands from pooled V1 site-quartets.'];
    figureStem = 'comp_half_cue1_v1_pixel_path_groups';
else
    edges = double(decoder.area{1}.distanceBinEdges(:).');
    metricTitle = 'V1 distance groups';
    metricCaption = ['Growth-cone distance bands from pooled V1 ' ...
        'site-quartets; colored pixels illustrate the continuous ' ...
        'regions, not sampled RF counts.'];
    figureStem = 'comp_half_cue1_v1_distance_groups';
end
assert(numel(edges)==7 && all(diff(edges)>0) && ...
    isinf(edges(1)) && isinf(edges(end)), ...
    'V1 distance-bin edges are invalid.');
colors = lines(6);
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1700 800]);
if opt.CanonicalPanels
    annotation(h,'textbox',[0.05 0.92 0.90 0.05], ...
        'String',sprintf(['CompHalf quartet %d | cue 1 | ' ...
        'canonical orientation | %s'],q,metricTitle), ...
        'EdgeColor','none','HorizontalAlignment','center', ...
        'FontWeight','bold','FontSize',18);
    objectOrder = [2 1]; % Monkey, then crocodile.
else
    ax = axes(h,'Position',[0.045 0.14 0.91 0.78]);
    hold(ax,'on');
    objectOrder = 1:2;
end
for panel = 1:2
    object = objectOrder(panel);
    if opt.CanonicalPanels
        ax = axes(h,'Position',[0.035+0.50*(panel-1) 0.24 0.43 0.59]);
        hold(ax,'on');
    end
    if object==1
        diagnostic = path.diagnostic(2,1); % Crocodile is class 1.
    else
        diagnostic = path.diagnostic(1,1); % Monkey is class 2.
    end
    [X,Y] = meshgrid(diagnostic.xGrid,diagnostic.yGrid);
    if metric=="geodesic_path"
        distanceMap = geodesicMaps{object};
    elseif metric=="pixel_path"
        distanceMap = diagnostic.pixelPathMap* ...
            double(transforms{object}.scale);
    else
        distanceMap = diagnostic.growthConeMap;
    end
    if opt.CanonicalPanels
        insideCorners = true(size(X));
        for dx = [-0.5 0.5]
            for dy = [-0.5 0.5]
                insideCorners = insideCorners & inpolygon( ...
                    X+dx,Y+dy,double(pair{object}.X), ...
                    double(pair{object}.Y));
            end
        end
        mask = diagnostic.mask & insideCorners;
        group = discretize(distanceMap,edges);
        assert(all(isfinite(group(mask))), ...
            'A colored object pixel lacks a distance group.');
        rgb = ones([size(group) 3]);
        for channel = 1:3
            plane = rgb(:,:,channel);
            plane(mask) = colors(group(mask),channel);
            rgb(:,:,channel) = plane;
        end
        image(ax,'XData',[diagnostic.xGrid(1) diagnostic.xGrid(end)], ...
            'YData',[diagnostic.yGrid(1) diagnostic.yGrid(end)], ...
            'CData',rgb,'AlphaData',double(mask));
        set(ax,'YDir','normal');
    else
        mask = diagnostic.mask & ...
            mod(round(X),3)==0 & mod(round(Y),3)==0;
        xy = apply_comp4_similarity([X(mask) Y(mask)],transforms{object});
        group = discretize(distanceMap(mask),edges);
        assert(all(isfinite(group)));
        scatter(ax,xy(:,1),xy(:,2),25,colors(group,:), ...
            's','filled','MarkerEdgeColor','none');
    end
    outline = [double(pair{object}.X(:)) double(pair{object}.Y(:))];
    cue = double(pair{object}.cues(1,1:2));
    if ~opt.CanonicalPanels
        outline = apply_comp4_similarity(outline,transforms{object});
        cue = apply_comp4_similarity(cue,transforms{object});
    end
    plot(ax,outline(:,1),outline(:,2),'Color',[0.1 0.11 0.12], ...
        'LineWidth',1.6);
    scatter(ax,cue(1),cue(2),180,'w','filled', ...
        'MarkerEdgeColor',[0.08 0.08 0.08],'LineWidth',2);
    text(ax,cue(1),cue(2),'C','HorizontalAlignment','center', ...
        'VerticalAlignment','middle','FontWeight','bold','FontSize',13);
    if object==1; name='Crocodile'; else; name='Monkey'; end
    if opt.CanonicalPanels
        axis(ax,'equal'); axis(ax,'off');
        xlim(ax,[min(outline(:,1))-15 max(outline(:,1))+15]);
        ylim(ax,[min(outline(:,2))-15 max(outline(:,2))+15]);
        title(ax,name,'FontWeight','bold','FontSize',17);
    else
        center = mean(outline,1);
        text(ax,center(1),center(2),name, ...
            'HorizontalAlignment','center','FontSize',15, ...
            'FontWeight','bold','Color',[0.08 0.08 0.08], ...
            'BackgroundColor','w','Margin',2);
    end
end
if opt.CanonicalPanels
    % Panel titles identify the animals; the figure title sits above both.
else
    axis(ax,'equal'); axis(ax,'off');
    title(ax,sprintf('CompHalf quartet %d | both animals at cue 1 | %s', ...
        q,metricTitle), ...
        'FontWeight','bold','FontSize',18);
end
labels = cell(6,1);
for g = 1:6
    if g==1
        labels{g} = sprintf('%d: < %.2f',g,edges(g+1));
    elseif g==6
        labels{g} = sprintf('%d: >= %.2f',g,edges(g));
    else
        labels{g} = sprintf('%d: %.2f to %.2f', ...
            g,edges(g),edges(g+1));
    end
end
if metric=="pixel_path" || metric=="geodesic_path"
    labels = cellfun(@(x) sprintf('%s px',x),labels, ...
        'UniformOutput',false);
end

if opt.CanonicalPanels
    legendAx = axes(h,'Position',[0.12 0.13 0.76 0.07]);
    hold(legendAx,'on');
    for g = 1:6
        scatter(legendAx,g,0,110,colors(g,:),'s','filled', ...
            'MarkerEdgeColor','none');
        text(legendAx,g+0.12,0,labels{g}, ...
            'VerticalAlignment','middle','FontSize',10);
    end
    xlim(legendAx,[0.8 7.1]);
    ylim(legendAx,[-0.5 0.5]);
    axis(legendAx,'off');
else
    dummy = gobjects(6,1);
    for g = 1:6
        dummy(g) = scatter(ax,NaN,NaN,70,colors(g,:), ...
            's','filled','MarkerEdgeColor','none');
    end
    legend(ax,dummy,labels,'Location','southoutside', ...
        'Orientation','horizontal','Box','off','FontSize',11);
end
annotation(h,'textbox',[0.18 0.015 0.65 0.045], ...
    'String',metricCaption, ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',11);
if ~isfolder(figureDir); mkdir(figureDir); end
OUT = struct('quartet',q,'distanceMetric',char(metric), ...
    'distanceBinEdges',edges, ...
    'sourceDecoderFile',decoderFile, ...
    'pngFile',fullfile(figureDir, ...
    sprintf('%s_quartet%d%s.png', ...
    figureStem,q,canonicalSuffix(opt.CanonicalPanels))));
print(h,OUT.pngFile,'-dpng','-r180');
close(h);
fprintf('Saved %s\n',OUT.pngFile);
end

function suffix = canonicalSuffix(canonicalPanels)
if canonicalPanels
    suffix = '_canonical';
else
    suffix = '';
end
end

function distanceMap = shortestInteriorPathMap(diagnostic,object,cueIndex)
% Dense-direction shortest paths, with every edge sampled inside the outline.
mask = diagnostic.mask;
[row,col] = find(mask);
nodeId = zeros(size(mask),'uint32');
nodeId(mask) = 1:nnz(mask);
x = double(diagnostic.xGrid(col));
y = double(diagnostic.yGrid(row));
cue = double(object.cues(cueIndex,1:2));
[~,cueNode] = min((x-cue(1)).^2+(y-cue(2)).^2);
maxOffset = 4;
maxDirections = (maxOffset+1)*(2*maxOffset+1);
starts = cell(maxDirections,1);
ends = cell(maxDirections,1);
steps = cell(maxDirections,1);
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
        valid = mask(first) & mask(second);
        first = first(valid);
        second = second(valid);
        x0 = double(diagnostic.xGrid(C(valid)));
        y0 = double(diagnostic.yGrid(R(valid)));
        x0 = x0(:);
        y0 = y0(:);
        nInterior = max(1,ceil(2*hypot(dr,dc))-1);
        keep = true(numel(first),1);
        for sample = 1:nInterior
            t = sample/(nInterior+1);
            keep = keep & inpolygon(x0+t*dc,y0+t*dr, ...
                double(object.X),double(object.Y));
        end
        nDirections = nDirections+1;
        starts{nDirections} = double(nodeId(first(keep)));
        ends{nDirections} = double(nodeId(second(keep)));
        steps{nDirections} = repmat(hypot(dr,dc),nnz(keep),1);
    end
end
G = graph(vertcat(starts{1:nDirections}), ...
    vertcat(ends{1:nDirections}), ...
    vertcat(steps{1:nDirections}),nnz(mask));
distance = distances(G,cueNode);
assert(all(isfinite(distance)), ...
    'The animal interior is disconnected from its cue.');
distanceMap = nan(size(mask));
distanceMap(mask) = distance;
end
