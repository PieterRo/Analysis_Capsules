function OUT = Plot_Figaro_CompBack100_RF_Canonical_Coverage(varargin)
% Plot provisional Figaro RF coverage in both canonical animal frames.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'Threshold',0.5);
addParameter(p,'MinimumTrialsPerStimulus',2);
addParameter(p,'BinWidth',10);
parse(p,varargin{:});
opt = p.Results;
assert(isfinite(opt.Threshold) && ...
    isfinite(opt.MinimumTrialsPerStimulus) && ...
    opt.MinimumTrialsPerStimulus>=1 && ...
    opt.MinimumTrialsPerStimulus==floor(opt.MinimumTrialsPerStimulus) && ...
    isfinite(opt.BinWidth) && opt.BinWidth>0, ...
    'Invalid threshold, trial minimum, or bin width.');

metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
templateFile = fullfile(cfg.extrasRoot,'monkeyN','_logs','temp_figs.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_monkeyF_20240429_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
rfFile = fullfile(cfg.matDir,'THINGS_RF1s_F.mat');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
assert(all(cellfun(@isfile,{templateFile,sessionFile, ...
    trialFile,rfFile,selectionFile})), ...
    'A Figaro coverage input is missing. Run responsiveness first.');
G = load(templateFile,'temp_figures');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
R = load(rfFile,'all_centrex','all_centrey');
V = load(selectionFile,'OUT');
selection = V.OUT.siteTable;
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[120 8]), ...
    'Expected 120 Figaro CompBack100 conditions.');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
assert(size(trialInfo,2)==10 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=120) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    all(trialInfo(:,9)==1), ...
    'Neural trials differ from the Figaro session log.');
counts = accumarray(trialInfo(:,1),1,[120 1]);
eligible = find(all(reshape(counts,4,30)>= ...
    opt.MinimumTrialsPerStimulus,1));
assert(~isempty(eligible),'No quartet meets the correct-trial rule.');

xRF = double(R.all_centrex(:));
yRF = double(R.all_centrey(:));
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF>=-512 & xRF<=512 & yRF>=-384 & yRF<=384;
assert(numel(xRF)==1024 && numel(yRF)==1024 && ...
    isequal(double(selection.site(:)),(1:1024).') && ...
    isequal(logical(selection.hasInBoundsRF(:)),inBounds) && ...
    all(selection.area(1:512)=="V1") && ...
    all(selection.area(513:768)=="V4") && ...
    all(selection.area(769:1024)=="IT"), ...
    'Responsiveness results do not match the Figaro RF map.');
selected = false(1024,1);
selected(1:768) = selection.maxFour(1:768)>opt.Threshold;
selected(769:1024) = ...
    selection.itQuartetMax(769:1024)>opt.Threshold;
nITSelectedWithoutRF = nnz(selected(769:1024) & ~inBounds(769:1024));
plottable = selected & inBounds;
areas = {find(plottable(1:512)), ...
    512+find(plottable(513:768)), ...
    768+find(plottable(769:1024))};
assert(all(cellfun(@(sites) ~isempty(sites),areas)), ...
    'An area has no plottable responsive RFs.');
areaNames = {'V1','V4','IT'};
points = cell(2,3);
background = cell(2,3);
for object = 1:2
    for area = 1:3
        capacity = numel(areas{area})*numel(eligible);
        points{object,area} = allocatePoints(capacity,true);
        background{object,area} = allocatePoints(capacity,false);
    end
end

for k = 1:numel(eligible)
    quartet = eligible(k);
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Quartet %d does not cross foreground and background.',quartet);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    for j = 2:4
        other = S.ALLCOORDS.(sprintf('stim_%d',stimuli(j)));
        assert(norm(double(coordinates.s)-double(other.s))<1e-5, ...
            'Quartet %d changes cue position.',quartet);
        if j==2
            sameGeometry = norm(double( ...
                coordinates.t_fig)-double(other.t_fig))<1e-5 && ...
                norm(double(coordinates.t_back)-double(other.t_back))<1e-5;
        else
            sameGeometry = norm(double( ...
                coordinates.t_fig)-double(other.t_back))<1e-5 && ...
                norm(double(coordinates.t_back)-double(other.t_fig))<1e-5;
        end
        assert(sameGeometry, ...
            'Quartet %d does not preserve its paired geometry.',quartet);
    end
    [transforms,info] = recover_comp4_object_transforms( ...
        objects,rows(1,:),coordinates);
    masks = cell(1,2);
    for object = 1:2
        xy = apply_comp4_similarity( ...
            [double(objects{object}.X(:)), ...
            double(objects{object}.Y(:))],transforms{object});
        assert(all(abs(xy(:,1))<=512+1e-5) && ...
            all(abs(xy(:,2))<=384+1e-5), ...
            'Inferred animal %d leaves the display in quartet %d.', ...
            object,quartet);
        masks{object} = inBounds & inpolygon( ...
            xRF,yRF,xy(:,1),xy(:,2));
    end
    for object = 1:2
        transform = transforms{object};
        for area = 1:3
            sites = areas{area};
            canonical = (([xRF(sites),yRF(sites)]- ...
                transform.targetOrigin)/transform.scale)/ ...
                transform.rotation+transform.sourceOrigin;
            own = masks{object}(sites);
            other = masks{3-object}(sites);
            inside = inpolygon(canonical(:,1),canonical(:,2), ...
                double(objects{object}.X(:)), ...
                double(objects{object}.Y(:)));
            assert(isequal(inside,own), ...
                'Quartet %d canonical RF membership disagrees.',quartet);
            points{object,area} = appendPoints( ...
                points{object,area},sites(own),quartet, ...
                canonical(own,:),info.cueIndex(object),other(own));
            neither = ~own & ~other;
            background{object,area} = appendPoints( ...
                background{object,area},sites(neither),quartet, ...
                canonical(neither,:),0,false(nnz(neither),1));
        end
    end
end

density = cell(2,3);
summaryRows = cell(6,1);
for object = 1:2
    for area = 1:3
        on = trimPoints(points{object,area});
        bg = trimPoints(background{object,area});
        points{object,area} = on;
        background{object,area} = bg;
        density{object,area} = makeDensity( ...
            on,bg,objects{object},opt.BinWidth);
        summaryRows{3*(object-1)+area} = table( ...
            string(objectName(object)),string(areaNames{area}), ...
            numel(areas{area}),on.n,numel(unique(on.site)), ...
            nnz(on.overlap),bg.n, ...
            density{object,area}.coverageFraction, ...
            'VariableNames',{'object','area','nSelectedPlottableSites', ...
            'nOnObjectSamples','nUniqueOnObjectSites', ...
            'nOverlapSamples','nBackgroundSamples', ...
            'coveredBinFraction'});
    end
end
summary = vertcat(summaryRows{:});
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
figureFiles = cell(2,1);
thresholdLabel = strrep(sprintf('%0.1f',opt.Threshold),'.','p');
for object = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[60 40 2250 1180], ...
        'Name',sprintf('Figaro CompBack100 %s RF coverage', ...
        objectName(object)));
    layout = tiledlayout(h,2,3,'Padding','compact', ...
        'TileSpacing','compact');
    for area = 1:3
        plotScatter(nexttile(layout,area), ...
            points{object,area},background{object,area}, ...
            objects{object},density{object,area},areaNames{area});
        plotDensity(nexttile(layout,area+3), ...
            density{object,area},objects{object},areaNames{area});
    end
    title(layout,{sprintf(['Figaro CompBack100 %s | provisional ' ...
        'RF coverage'],objectName(object)), ...
        sprintf(['V1/V4 RF score > %.1f; IT best-quartet score > %.1f; ' ...
        '%d/30 quartets; bitmap validation pending'], ...
        opt.Threshold,opt.Threshold,numel(eligible))}, ...
        'FontWeight','bold');
    figureFiles{object} = fullfile(figureDir,sprintf( ...
        'figaro_comp_back100_%s_RF_canonical_coverage_threshold%s_provisional.png', ...
        lower(objectName(object)),thresholdLabel));
    print(h,figureFiles{object},'-dpng','-r180');
    close(h);
end

OUT = struct();
OUT.description = ['Figaro canonical RF coverage across eligible ' ...
    'quartets. V1/V4 selected by visible-animal response, IT by ' ...
    'best-quartet response; only in-display RFs plotted.'];
OUT.rfProvenanceNote = ['Nilson canonical outlines transformed using ' ...
    'Figaro recorded coordinates; Figaro bitmap validation pending.'];
OUT.objects = {'crocodile','monkey'};
OUT.areaNames = areaNames;
OUT.inBounds = inBounds;
OUT.threshold = opt.Threshold;
OUT.selectedSites = selected;
OUT.plottableSites = plottable;
OUT.nITSelectedWithoutRF = nITSelectedWithoutRF;
OUT.eligibleQuartets = eligible(:);
OUT.correctTrialCounts = counts;
OUT.points = points;
OUT.background = background;
OUT.density = density;
OUT.summary = summary;
OUT.figureFiles = figureFiles;
OUT.bitmapValidated = false;
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.sourceRFFile = rfFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceGeometryFile = templateFile;
OUT.resultFile = fullfile(metadataDir,sprintf( ...
    'figaro_comp_back100_RF_canonical_coverage_threshold%s_provisional.mat', ...
    thresholdLabel));
save(OUT.resultFile,'OUT','-v7.3');
writetable(summary,fullfile(metadataDir,sprintf( ...
    'figaro_comp_back100_RF_canonical_coverage_threshold%s_provisional_summary.csv', ...
    thresholdLabel)));
fprintf('Figaro CompBack100 coverage: %d/30 quartets; IT without in-bounds RF: %d\n', ...
    numel(eligible),nITSelectedWithoutRF);
disp(summary);
end

function result = allocatePoints(capacity,hasCue)
result = struct('site',nan(capacity,1), ...
    'quartet',nan(capacity,1),'x',nan(capacity,1), ...
    'y',nan(capacity,1),'cue',nan(capacity,1), ...
    'overlap',false(capacity,1),'n',0,'hasCue',hasCue);
end

function result = appendPoints(result,sites,quartet,xy,cue,overlap)
n = numel(sites);
rows = result.n+(1:n);
result.site(rows) = sites;
result.quartet(rows) = quartet;
result.x(rows) = xy(:,1);
result.y(rows) = xy(:,2);
result.cue(rows) = cue;
result.overlap(rows) = overlap;
result.n = result.n+n;
end

function result = trimPoints(result)
fields = {'site','quartet','x','y','cue','overlap'};
for k = 1:numel(fields)
    key = fields{k};
    values = result.(key);
    result.(key) = values(1:result.n);
end
end

function density = makeDensity(on,bg,object,width)
x = [double(object.X(:));on.x;bg.x];
y = [double(object.Y(:));on.y;bg.y];
xEdges = floor((min(x)-width)/width)*width:width: ...
    ceil((max(x)+width)/width)*width;
yEdges = floor((min(y)-width)/width)*width:width: ...
    ceil((max(y)+width)/width)*width;
onCounts = histcounts2(on.x,on.y,xEdges,yEdges);
bgCounts = histcounts2(bg.x,bg.y,xEdges,yEdges);
counts = onCounts+bgCounts;
xCenters = xEdges(1:end-1)+diff(xEdges)/2;
yCenters = yEdges(1:end-1)+diff(yEdges)/2;
[xGrid,yGrid] = ndgrid(xCenters,yCenters);
inside = inpolygon(xGrid,yGrid, ...
    double(object.X(:)),double(object.Y(:)));
assert(sum(onCounts(:))==on.n && sum(bgCounts(:))==bg.n, ...
    'An RF sample fell outside the density grid.');
density = struct('counts',counts,'xEdges',xEdges, ...
    'yEdges',yEdges,'xCenters',xCenters,'yCenters',yCenters, ...
    'coverageFraction',nnz(inside & onCounts>0)/nnz(inside));
end

function plotScatter(ax,on,bg,object,density,area)
fill(ax,object.X,object.Y,[0.93 0.93 0.93], ...
    'EdgeColor',[0.2 0.2 0.2],'LineWidth',1.2);
hold(ax,'on');
h = gobjects(5,1);
h(1) = scatter(ax,bg.x,bg.y,5,[0.45 0.45 0.45], ...
    'filled','MarkerFaceAlpha',0.10,'MarkerEdgeAlpha',0.10);
colors = [0.08 0.45 0.76;0.92 0.48 0.08];
for overlap = 0:1
    for cue = 1:2
        index = 1+2*overlap+cue;
        use = on.cue==cue & on.overlap==logical(overlap);
        marker = 'o';
        markerSize = 10;
        if overlap
            marker = 'd';
            markerSize = 16;
        end
        h(index) = scatter(ax,on.x(use),on.y(use), ...
            markerSize,colors(cue,:),marker,'filled', ...
            'MarkerFaceAlpha',0.28,'MarkerEdgeAlpha',0.3);
    end
end
plot(ax,object.X,object.Y,'-','Color',[0.17 0.17 0.17]);
plotCues(ax,object);
setAxes(ax,density);
title(ax,sprintf('%s | %d RF samples, %d sites', ...
    area,on.n,numel(unique(on.site))));
xlabel(ax,'Canonical x');
ylabel(ax,'Canonical y');
legend(ax,h,{'Neither animal','Cue 1','Cue 2', ...
    'Cue 1 overlap','Cue 2 overlap'}, ...
    'Location','southoutside','NumColumns',3);
end

function plotDensity(ax,density,object,area)
imagesc(ax,density.xCenters,density.yCenters,density.counts.');
set(ax,'YDir','normal');
hold(ax,'on');
plot(ax,object.X,object.Y,'-', ...
    'Color',[0.1 0.1 0.1],'LineWidth',1.2);
plotCues(ax,object);
colors = parula(256);
colors(1,:) = [0.78 0.78 0.78];
colormap(ax,colors);
caxis(ax,[0 max(density.counts(:))+eps]);
cb = colorbar(ax);
ylabel(cb,'Site-quartet observations');
setAxes(ax,density);
title(ax,sprintf('%s | %.1f%% object bins sampled; grey = zero', ...
    area,100*density.coverageFraction));
xlabel(ax,'Canonical x');
ylabel(ax,'Canonical y');
end

function plotCues(ax,object)
for cue = 1:size(object.cues,1)
    plot(ax,object.cues(cue,1),object.cues(cue,2),'p', ...
        'MarkerSize',9,'MarkerFaceColor','w', ...
        'MarkerEdgeColor','k');
    text(ax,object.cues(cue,1),object.cues(cue,2), ...
        sprintf('  %d',cue),'FontWeight','bold');
end
end

function setAxes(ax,density)
axis(ax,'equal');
xlim(ax,density.xEdges([1 end]));
ylim(ax,density.yEdges([1 end]));
grid(ax,'on');
box(ax,'off');
end

function name = objectName(object)
if object==1
    name = 'Crocodile';
else
    name = 'Monkey';
end
end
