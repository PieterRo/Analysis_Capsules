function OUT = Plot_Figaro_CompHalf_RF_Canonical_Coverage(varargin)
% Figaro CompHalf RF coverage in four inferred canonical animal frames.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'Threshold',0.5, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
addParameter(p,'MinimumTrialsPerStimulus',2, ...
    @(x) isnumeric(x) && isscalar(x) && x>=1 && x==floor(x));
addParameter(p,'BinWidth',10, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x>0);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figuresDir = fullfile(char(opt.OutputRoot),'figures');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_half', ...
    'ObjAtt_Shapes_comp_half_monkeyF_20240501_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
rfFile = fullfile(cfg.matDir,'THINGS_RF1s_F.mat');
templateDir = fullfile(cfg.extrasRoot,'monkeyN','_logs');
geometryFiles = {fullfile(templateDir,'temp_figs.mat'), ...
    fullfile(templateDir,'temp_figs_half.mat')};
assert(isfile(selectionFile) && isfile(sessionFile) && ...
    isfile(trialFile) && isfile(rfFile) && ...
    all(cellfun(@isfile,geometryFiles)), ...
    'A Figaro CompHalf RF coverage input is missing.');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
V = load(selectionFile,'OUT');
R = load(rfFile,'all_centrex','all_centrey');
G = load(geometryFiles{1},'temp_figures');
H = load(geometryFiles{2},'temp_figures');
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};
objectNames = {'Crocodile','Monkey','Cronkey','Moncodile'};
areaNames = {'V1','V4','IT'};
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[228 9]), ...
    'Expected 228 nine-column Figaro CompHalf conditions.');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
assert(size(trialInfo,2)==11 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=228) && ...
    all(trialInfo(:,10)==1) && ...
    all(max(abs(trialInfo(:,1:9)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Neural trials disagree with Figaro stimulus definitions.');
counts = accumarray(trialInfo(:,1),1,[228 1]);
eligible = find(all(reshape(counts,4,57)>= ...
    opt.MinimumTrialsPerStimulus,1));
assert(~isempty(eligible),'No quartets meet the correct-trial rule.');

selection = V.OUT.siteTable;
xRF = double(R.all_centrex(:));
yRF = double(R.all_centrey(:));
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF>=-512 & xRF<=512 & yRF>=-384 & yRF<=384;
assert(isequal(double(selection.site(:)),(1:1024).') && ...
    isequal(logical(selection.hasInBoundsRF(:)),inBounds) && ...
    isequal(selection.area,figaro_comp_half_area_map()) && ...
    V.OUT.threshold==opt.Threshold && ...
    ~V.OUT.bitmapValidated, ...
    'Responsiveness selection, RF coordinates, or geometry flag disagree.');
isIT = selection.area=="IT";
score = selection.maxEight;
score(isIT) = selection.itQuartetMax(isIT);
selected = isfinite(score) & score>opt.Threshold & ...
    ~ismember(selection.site,analysis_excluded_sites('F'));
assert(all(~selected | selection.included), ...
    'Coverage includes sites outside the responsiveness result.');
nITSelectedWithoutRF = nnz(selected & isIT & ~inBounds);
plottable = selected & inBounds;
areaNames = {'V1','V4','IT'};
areaSites = cellfun(@(name) find(plottable & selection.area==name), ...
    areaNames,'UniformOutput',false);
assert(all(cellfun(@(x) ~isempty(x),areaSites)), ...
    'At least one area has no plottable responsive RFs.');

points = cell(4,3);
background = cell(4,3);
for c = 1:4
    for a = 1:3
        points{c,a} = emptyPoints();
        background{c,a} = emptyPoints();
    end
end
quartetType = zeros(57,1);
for q = eligible(:).'
    stimuli = 4*(q-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7 9])== ...
        rows(1,[2 3 5 6 7 9]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Unexpected quartet structure at %d.',q);
    type = 1+rows(1,9);
    assert(ismember(type,[1 2]),'Invalid quartet type.');
    quartetType(q) = type;
    pair = objects{type};
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    [transforms,info] = recover_comp4_object_transforms( ...
        pair,rows(1,:),coordinates);
    mask = cell(1,2);
    for c = 1:2
        xy = apply_comp4_similarity( ...
            [double(pair{c}.X(:)),double(pair{c}.Y(:))], ...
            transforms{c});
        mask{c} = inBounds & inpolygon( ...
            xRF,yRF,xy(:,1),xy(:,2));
    end
    for c = 1:2
        object = 2*type-2+c;
        transform = transforms{c};
        for a = 1:3
            sites = areaSites{a};
            canonical = (([xRF(sites),yRF(sites)]- ...
                transform.targetOrigin)/transform.scale)/ ...
                transform.rotation+transform.sourceOrigin;
            own = mask{c}(sites);
            other = mask{3-c}(sites);
            inside = inpolygon(canonical(:,1),canonical(:,2), ...
                double(pair{c}.X(:)),double(pair{c}.Y(:)));
            assert(isequal(inside,own), ...
                'Canonical RF membership disagrees in quartet %d.',q);
            points{object,a} = appendPoints( ...
                points{object,a},sites(own),q,canonical(own,:), ...
                info.cueIndex(c),other(own));
            neither = ~own & ~other;
            background{object,a} = appendPoints( ...
                background{object,a},sites(neither),q, ...
                canonical(neither,:),0,false(nnz(neither),1));
        end
    end
end
assert(nnz(quartetType==1)==30 && nnz(quartetType==2)==27, ...
    'Unexpected intact/chimera quartet counts.');

density = cell(4,3);
summaryRows = cell(12,1);
for c = 1:4
    type = ceil(c/2);
    localClass = c-2*(type-1);
    for a = 1:3
        on = points{c,a};
        bg = background{c,a};
        density{c,a} = makeDensity( ...
            on,bg,objects{type}{localClass},opt.BinWidth);
        summaryRows{3*(c-1)+a} = table( ...
            string(objectNames{c}),string(areaNames{a}), ...
            numel(areaSites{a}),numel(on.site), ...
            numel(unique(on.site)),nnz(on.overlap), ...
            numel(bg.site),density{c,a}.coverageFraction, ...
            'VariableNames',{'object','area','nSelectedPlottableSites', ...
            'nOnObjectSamples','nUniqueOnObjectSites', ...
            'nOverlapSamples','nBackgroundSamples', ...
            'coveredBinFraction'});
    end
end
summary = vertcat(summaryRows{:});
if ~isfolder(figuresDir); mkdir(figuresDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
thresholdLabel = strrep(sprintf('%0.1f',opt.Threshold),'.','p');
figureFiles = cell(4,1);
for c = 1:4
    type = ceil(c/2);
    localClass = c-2*(type-1);
    object = objects{type}{localClass};
    h = figure('Color','w','Visible','off', ...
        'Position',[60 40 2250 1180], ...
        'Name',sprintf('Figaro CompHalf %s RF coverage',objectNames{c}));
    layout = tiledlayout(h,2,3,'Padding','compact', ...
        'TileSpacing','compact');
    for a = 1:3
        plotScatter(nexttile(layout,a), ...
            points{c,a},background{c,a},object, ...
            density{c,a},areaNames{a});
        plotDensity(nexttile(layout,a+3), ...
            density{c,a},object,areaNames{a});
    end
    nEligibleType = nnz(quartetType(eligible)==type);
    nTotalType = 30*(type==1)+27*(type==2);
    title(layout,{sprintf(['Figaro CompHalf %s | responsive RF coverage ' ...
        'in canonical coordinates'],objectNames{c}), ...
        sprintf(['V1/V4 visible-animal score > %.1f; ' ...
        'IT quartet score > %.1f; %d/%d quartets; ' ...
        'grey = RF on neither animal'], ...
        opt.Threshold,opt.Threshold,nEligibleType,nTotalType), ...
        'Inferred Nilson outlines; Figaro bitmaps not yet verified'}, ...
        'FontWeight','bold');
    figureFiles{c} = fullfile(figuresDir,sprintf( ...
        ['figaro_comp_half_%s_RF_canonical_coverage_' ...
        'responsive_threshold%s.png'], ...
        lower(objectNames{c}),thresholdLabel));
    print(h,figureFiles{c},'-dpng','-r180');
    close(h);
end

OUT = struct();
OUT.description = ['Provisional canonical RF coverage across Figaro ' ...
    'CompHalf quartets. V1/V4 selected by visible-animal eight-score ' ...
    'maximum, IT by quartet maximum; only in-display RFs plotted.'];
OUT.rfProvenanceNote = V.OUT.rfProvenanceNote;
OUT.bitmapValidated = false;
OUT.objects = objectNames;
OUT.areaNames = areaNames;
OUT.threshold = opt.Threshold;
OUT.minimumTrialsPerStimulus = opt.MinimumTrialsPerStimulus;
OUT.binWidth = opt.BinWidth;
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
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceRFFile = rfFile;
OUT.sourceGeometryFiles = geometryFiles;
OUT.resultFile = fullfile(metadataDir, ...
    sprintf(['figaro_comp_half_RF_canonical_coverage_' ...
    'responsive_threshold%s.mat'],thresholdLabel));
save(OUT.resultFile,'OUT','-v7.3');
writetable(summary,fullfile(metadataDir, ...
    sprintf(['figaro_comp_half_RF_canonical_coverage_' ...
    'responsive_threshold%s_summary.csv'],thresholdLabel)));
fprintf('Figaro CompHalf RF coverage: %d/57 eligible quartets.\n', ...
    numel(eligible));
fprintf('Selected V1/V4/IT: %d/%d/%d; IT without RF: %d.\n', ...
    nnz(selected & selection.area=="V1"),nnz(selected & selection.area=="V4"), ...
    nnz(selected & isIT),nITSelectedWithoutRF);
disp(summary);
end

function result = emptyPoints()
result = struct('site',zeros(0,1),'quartet',zeros(0,1), ...
    'x',zeros(0,1),'y',zeros(0,1),'cue',zeros(0,1), ...
    'overlap',false(0,1));
end

function result = appendPoints(result,sites,quartet,xy,cue,overlap)
n = numel(sites);
result.site = [result.site;sites(:)];
result.quartet = [result.quartet;repmat(quartet,n,1)];
result.x = [result.x;xy(:,1)];
result.y = [result.y;xy(:,2)];
result.cue = [result.cue;repmat(cue,n,1)];
result.overlap = [result.overlap;overlap(:)];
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
assert(sum(onCounts(:))==numel(on.site) && ...
    sum(bgCounts(:))==numel(bg.site), ...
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
    area,numel(on.site),numel(unique(on.site))));
xlabel(ax,'Canonical x'); ylabel(ax,'Canonical y');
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
xlabel(ax,'Canonical x'); ylabel(ax,'Canonical y');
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
grid(ax,'on'); box(ax,'off');
end
