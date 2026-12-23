function OUT = Plot_CompHalf_Attention_Modulation_Maps(varargin)
% Map CompHalf focal-animal attention d-prime at object-only RFs.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'Alpha',0.05);
addParameter(p,'WindowMs',[300 500]);
addParameter(p,'SmoothSigma',15);
addParameter(p,'FramePadding',30);
addParameter(p,'SupportFraction',0.01);
addParameter(p,'ClipRange',[-0.5 0.5]);
parse(p,varargin{:});
opt = p.Results;
outsideMode = "other";
outsideTitle = 'other-animal';
outsideStem = 'other_animal_only';
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
attentionFile = fullfile(metadataDir, ...
    'comp_half_attention_index_histograms_V1_V4_IT_300_500ms.mat');
rfFile = fullfile(metadataDir,'comp_half_rf_visible_object_N.mat');
responseFile = fullfile(metadataDir,'comp_half_responses_3window_raw_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp_half_visual_responsiveness_object_windows_N.mat');
geometryFiles = {fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'temp_figs.mat'),fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'temp_figs_half.mat')};
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_half_monkeyN_20230317_B1.mat');
assert(isfile(attentionFile) && isfile(rfFile) && ...
    isfile(responseFile) && isfile(selectionFile) && ...
    all(cellfun(@isfile,geometryFiles)) && isfile(sessionFile), ...
    'Required CompHalf inputs are missing.');
A = load(attentionFile,'OUT'); attention = A.OUT;
A = load(rfFile,'VIS'); RF = A.VIS;
A = load(responseFile,'CACHE'); R = A.CACHE;
A = load(selectionFile,'OUT'); selection = A.OUT.siteTable;
A = load(geometryFiles{1},'temp_figures');
B = load(geometryFiles{2},'temp_figures');
objects = {{A.temp_figures.class1_complexity4, ...
    A.temp_figures.class2_complexity4}, ...
    {B.temp_figures.class1_complexity1, ...
    B.temp_figures.class2_complexity1}};
S = load(sessionFile,'ALLMAT','ALLCOORDS');
assert(isequal(double(selection.site),(1:1024).') && ...
    isequal(size(RF.visibleClass),[1024 596]) && ...
    isequal(size(R.meanAct),[1024 596 3]) && ...
    isequal(size(S.ALLMAT),[596 9]) && ...
    min(RF.reconstructionIoU)>0.95, ...
    'Response, RF, or stimulus dimensions changed.');
windowIndex = find(all(double(R.timeWindows)==opt.WindowMs(:).',2),1);
assert(~isempty(windowIndex),'Response cache lacks requested window.');
quartetCounts = reshape(double(R.nTrials),4,[]).';
quartets = attention.eligibleQuartets(:);
assert(all(all(quartetCounts(quartets,:)>= ...
    attention.options.MinimumTrialsPerStimulus)), ...
    'Eligible quartets violate the trial rule.');

areas = ["V1";"V4";"IT"];
objectNames = ["crocodile";"monkey";"cronkey";"moncodile"];
results = cell(3,4);
summaryRows = cell(12,1);
for a = 1:3
    source = attention.area{a};
    assert(source.area==areas(a));
    selected = source.siteTable.validSite & ...
        source.siteTable.pValue<opt.Alpha;
    sites = double(source.siteTable.site(selected));
    assert(~isempty(sites) && all(RF.inBounds(sites)), ...
        'No valid on-screen significant %s sites.',areas(a));
    if a==3
        visualScore = selection.itQuartetMax;
    else
        visualScore = selection.maxEight;
    end
    baseline = double(selection.muSpont(sites));
    scale = double(selection.sdSpont(sites)).* ...
        double(visualScore(sites));
    assert(all(isfinite(baseline) & isfinite(scale) & scale>0), ...
        'Invalid response normalization.');
    displayXY = [RF.xRF(sites),RF.yRF(sites)];
    for focalClass = 1:4
        type = ceil(focalClass/2);
        localClass = focalClass-2*(type-1);
        pair = objects{type};
        pairQuartets = quartets(RF.quartetType(quartets)==type);
        samples = collectSamples(S,pair,RF,R,sites,pairQuartets, ...
            windowIndex,focalClass,displayXY,baseline,scale, ...
            outsideMode);
        map = rasterize(samples,pair{localClass},opt);
        results{a,focalClass} = struct('area',areas(a), ...
            'object',objectNames(focalClass),'sites',sites, ...
            'samples',samples,'map',map);
        individualDprime = sampleDprime(samples);
        summaryRows{(a-1)*4+focalClass} = table(areas(a), ...
            objectNames(focalClass),numel(sites),height(samples), ...
            nnz(samples.region=="focal"), ...
            nnz(samples.region==outsideMode), ...
            median(individualDprime(samples.region=="focal"),'omitnan'), ...
            median(individualDprime(samples.region==outsideMode),'omitnan'), ...
            map.fractionClipped, ...
            'VariableNames',{'area','focalObject','nSites', ...
            'nSamples','nFocalSamples','nOutsideSamples', ...
            'medianFocalDprime','medianOutsideDprime', ...
            'fractionClipped'});
    end
end
summary = vertcat(summaryRows{:});

if ~isfolder(figureDir); mkdir(figureDir); end
colorMap = interp1([0 0.5 1], ...
    [0.03 0.22 0.72;1 1 1;0.82 0 0.02], ...
    linspace(0,1,512),'linear');
figureFiles = cell(2,1);
for type = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[30 25 1850 1750]);
    layout = tiledlayout(h,3,2,'Padding','compact', ...
        'TileSpacing','compact');
    for a = 1:3
        for localClass = 1:2
            focalClass = 2*type-2+localClass;
            result = results{a,focalClass};
            ax = nexttile(layout,(a-1)*2+localClass);
            plotMap(ax,result.map,objects{type}{localClass}, ...
                opt.ClipRange,colorMap);
            title(ax,sprintf(['%s | %s attended - unattended | ' ...
                'N=%d sites\n%d focal + %d %s RF samples'], ...
                areas(a),objectNames(focalClass), ...
                numel(result.sites), ...
                nnz(result.samples.region=="focal"), ...
                nnz(result.samples.region==outsideMode), ...
                outsideTitle),'FontWeight','bold');
        end
    end
    title(layout,{sprintf(['CompHalf %s pair attention d'', ' ...
        '%.0f-%.0f ms'],pairName(type), ...
        opt.WindowMs(1),opt.WindowMs(2)), ...
        sprintf(['p<%.2f sites; forest + city pooled; ' ...
        'focal and %s RFs only'],opt.Alpha,outsideTitle)}, ...
        'FontWeight','bold');
    stem = sprintf(['comp_half_attention_modulation_maps_' ...
        '%s_%g_%gms_significant_%s'],pairStem(type), ...
        opt.WindowMs(1),opt.WindowMs(2),outsideStem);
    figureFiles{type} = fullfile(figureDir,[stem '.png']);
    print(h,figureFiles{type},'-dpng','-r220');
    close(h);
end
OUT = struct();
OUT.area = results;
OUT.summary = summary;
OUT.options = opt;
OUT.outsideMode = outsideMode;
OUT.eligibleQuartets = quartets;
OUT.rfProvenanceNote = RF.rfProvenanceNote;
OUT.description = ['Focal-attended minus focal-unattended d-prime ' ...
    'maps using only RF centers on the focal animal alone or in the ' ...
    'partner-animal-only category. Overlap and true background are ' ...
    'excluded. Forest and city trial moments are pooled ' ...
    'within each quartet and attentional state. Local first and ' ...
    'second moments are then pooled spatially with Gaussian weights. ' ...
    'Maps are conditional on 300-500 ms attention-significant sites.'];
OUT.figureFiles = figureFiles;
OUT.resultFile = fullfile(metadataDir, ...
    sprintf(['comp_half_attention_modulation_maps_four_animals_' ...
    '%g_%gms_significant_%s.mat'], ...
    opt.WindowMs(1),opt.WindowMs(2),outsideStem));
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end

function name = pairName(type)
if type==1
    name = 'monkey-crocodile';
else
    name = 'cronkey-moncodile';
end
end

function stem = pairStem(type)
if type==1
    stem = 'monkey_crocodile';
else
    stem = 'cronkey_moncodile';
end
end

function samples = collectSamples(S,objects,RF,R,sites,quartets, ...
        windowIndex,focalClass,displayXY,baseline,scale,outsideMode)
type = ceil(focalClass/2);
localClass = focalClass-2*(type-1);
partnerClass = 2*type-2+(3-localClass);
capacity = numel(sites)*numel(quartets);
site = nan(capacity,1);
quartetIndex = nan(capacity,1);
x = nan(capacity,1);
y = nan(capacity,1);
muT = nan(capacity,1);
m2T = nan(capacity,1);
muD = nan(capacity,1);
m2D = nan(capacity,1);
weight = nan(capacity,1);
region = strings(capacity,1);
next = 0;
for q = quartets(:).'
    stimuli = 4*(q-1)+(1:4);
    rows = double(S.ALLMAT(stimuli,:));
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7 9])== ...
        rows(1,[2 3 5 6 7 9]))) && ...
        1+rows(1,9)==type, ...
        'Quartet %d is not a matched crossing.',q);
    coords = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    [transforms,~] = recover_comp4_object_transforms( ...
        objects,rows(1,:),coords);
    visible = RF.visibleClass(sites,stimuli);
    focalOn = any(visible==focalClass,2);
    focalOnly = all(visible==focalClass,2);
    outsideOn = all(visible==partnerClass,2);
    transform = transforms{localClass};
    xy = ((displayXY-transform.targetOrigin)/transform.scale)/ ...
        transform.rotation+transform.sourceOrigin;
    assert(isequal(inpolygon(xy(:,1),xy(:,2), ...
        double(objects{localClass}.X(:)), ...
        double(objects{localClass}.Y(:))),focalOn), ...
        'Canonical RF membership differs in quartet %d.',q);
    if rows(1,5)==localClass
        targetStimuli = stimuli(3:4);
        distractorStimuli = stimuli(1:2);
    else
        targetStimuli = stimuli(1:2);
        distractorStimuli = stimuli(3:4);
    end
    [thisMuT,thisM2T,nT] = groupMoments( ...
        R,sites,targetStimuli,windowIndex,baseline,scale);
    [thisMuD,thisM2D,nD] = groupMoments( ...
        R,sites,distractorStimuli,windowIndex,baseline,scale);
    thisWeight = min(nT,nD);
    keep = (focalOnly | outsideOn) & ...
        isfinite(thisMuT) & isfinite(thisM2T) & ...
        isfinite(thisMuD) & isfinite(thisM2D) & ...
        isfinite(thisWeight) & thisWeight>0;
    ids = find(keep);
    dest = next+(1:numel(ids));
    site(dest) = sites(ids);
    quartetIndex(dest) = q;
    x(dest) = xy(ids,1);
    y(dest) = xy(ids,2);
    muT(dest) = thisMuT(ids);
    m2T(dest) = thisM2T(ids);
    muD(dest) = thisMuD(ids);
    m2D(dest) = thisM2D(ids);
    weight(dest) = thisWeight(ids);
    region(dest(focalOnly(ids))) = "focal";
    region(dest(outsideOn(ids))) = outsideMode;
    next = next+numel(ids);
end
use = (1:next).';
samples = table(site(use),quartetIndex(use),x(use),y(use), ...
    muT(use),m2T(use),muD(use),m2D(use),weight(use),region(use), ...
    'VariableNames',{'site','quartet','x','y','muT','m2T', ...
    'muD','m2D','weight','region'});
assert(all(ismember(samples.region,["focal" outsideMode])) && ...
    size(unique(samples{:,{'site','quartet'}},'rows'),1)== ...
    height(samples),'Invalid or duplicated RF samples.');
end

function [mu,m2,n] = groupMoments(R,sites,stimuli,windowIndex, ...
        baseline,scale)
rawMean = reshape(double(R.meanAct(sites,stimuli,windowIndex)), ...
    numel(sites),numel(stimuli));
rawM2 = reshape(double(R.meanSqAct(sites,stimuli,windowIndex)), ...
    numel(sites),numel(stimuli));
counts = reshape(double(R.nObservations(sites,stimuli,windowIndex)), ...
    numel(sites),numel(stimuli));
n = sum(counts,2);
rawMu = sum(counts.*rawMean,2)./n;
rawSecond = sum(counts.*rawM2,2)./n;
mu = (rawMu-baseline)./scale;
m2 = (rawSecond-2.*baseline.*rawMu+baseline.^2)./scale.^2;
end

function dprime = sampleDprime(samples)
varT = max(0,samples.m2T-samples.muT.^2);
varD = max(0,samples.m2D-samples.muD.^2);
denominator = sqrt(0.5*(varT+varD));
dprime = (samples.muT-samples.muD)./denominator;
dprime(denominator<=1e-6 | ~isfinite(dprime)) = NaN;
end

function map = rasterize(samples,object,opt)
assert(~isempty(samples),'No RF samples to map.');
xMin = floor(min([double(object.X(:));samples.x])-opt.FramePadding);
xMax = ceil(max([double(object.X(:));samples.x])+opt.FramePadding);
yMin = floor(min([double(object.Y(:));samples.y])-opt.FramePadding);
yMax = ceil(max([double(object.Y(:));samples.y])+opt.FramePadding);
width = xMax-xMin+1;
height = yMax-yMin+1;
xi = round(samples.x)-xMin+1;
yi = round(samples.y)-yMin+1;
assert(all(xi>=1 & xi<=width & yi>=1 & yi<=height));
linear = sub2ind([height width],yi,xi);
w = samples.weight;
weightedSum = @(value) reshape(accumarray(linear,w.*value, ...
    [height*width 1],@sum,0),height,width);
weightMap = reshape(accumarray(linear,w,[height*width 1],@sum,0), ...
    height,width);
radius = max(1,ceil(3*opt.SmoothSigma));
axisValues = -radius:radius;
kernel = exp(-0.5*(axisValues/opt.SmoothSigma).^2);
kernel = kernel/sum(kernel);
blur = @(value) conv2(conv2(value,kernel,'same'),kernel','same');
weightField = blur(weightMap);
meanT = blur(weightedSum(samples.muT))./max(weightField,eps);
meanD = blur(weightedSum(samples.muD))./max(weightField,eps);
varT = max(0,blur(weightedSum(samples.m2T))./ ...
    max(weightField,eps)-meanT.^2);
varD = max(0,blur(weightedSum(samples.m2D))./ ...
    max(weightField,eps)-meanD.^2);
denominator = sqrt(0.5*(varT+varD));
field = (meanT-meanD)./denominator;
minimumWeight = opt.SupportFraction*max(weightField(:));
support = weightField>=minimumWeight & ...
    isfinite(field) & denominator>1e-6;
field(~support) = NaN;
supportAlpha = min(max((weightField-minimumWeight)/ ...
    max(4*minimumWeight,eps),0),1);
coverageAlpha = 0.55*supportAlpha;
coverageAlpha(~support) = 0;
magnitude = abs(field);
alphaThreshold = 0.02;
valueAlpha = min(max((magnitude-alphaThreshold)/ ...
    max(max(abs(opt.ClipRange))-alphaThreshold,eps),0),1);
activityAlpha = min(2.5*0.95.*valueAlpha.*supportAlpha,1);
activityAlpha(magnitude<=alphaThreshold | ~support) = 0;
finiteField = field(isfinite(field));
assert(~isempty(finiteField),'No supported d-prime field.');
map = struct('field',field,'weight',weightField, ...
    'coverageAlpha',coverageAlpha,'activityAlpha',activityAlpha, ...
    'xLimits',[xMin xMax],'yLimits',[yMin yMax], ...
    'fractionClipped',mean(finiteField<opt.ClipRange(1) | ...
    finiteField>opt.ClipRange(2)));
end

function plotMap(ax,map,object,clipRange,colorMap)
gray = repmat(reshape([0.55 0.55 0.55],1,1,3), ...
    [size(map.field,1),size(map.field,2),1]);
base = image(ax,map.xLimits,map.yLimits,gray);
set(base,'AlphaData',map.coverageAlpha);
hold(ax,'on');
layer = imagesc(ax,map.xLimits,map.yLimits,map.field);
set(layer,'AlphaData',map.activityAlpha);
plot(ax,object.X,object.Y,'-','Color',[0.08 0.08 0.08], ...
    'LineWidth',1.8);
for cue = 1:size(object.cues,1)
    plot(ax,object.cues(cue,1),object.cues(cue,2),'p', ...
        'MarkerSize',9,'MarkerFaceColor','w', ...
        'MarkerEdgeColor','k','LineWidth',1);
end
set(ax,'YDir','normal');
axis(ax,'image');
xlim(ax,map.xLimits); ylim(ax,map.yLimits);
axis(ax,'off');
colormap(ax,colorMap); caxis(ax,clipRange);
cb = colorbar(ax);
cb.Ticks = clipRange(1):0.25:clipRange(2);
cb.Label.String = 'Attention d'' (focal attended - unattended)';
end
