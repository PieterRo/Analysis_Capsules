function OUT = Plot_Figaro_CompBack100_Attention_Modulation_Maps(varargin)
% Canonical Figaro attention d-prime maps with two outside-RF categories.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
addParameter(p,'Alpha',0.05);
addParameter(p,'SmoothSigma',15);
addParameter(p,'FramePadding',30);
addParameter(p,'SupportFraction',0.01);
addParameter(p,'ClipRange',[-0.5 0.5]);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
attentionFile = fullfile(metadataDir, ...
    'figaro_comp_back100_attention_threshold0p5_provisional.mat');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
responseFile = fullfile(metadataDir, ...
    'figaro_comp_back100_responses_3window_raw.mat');
geometryFile = fullfile(cfg.extrasRoot,'monkeyN','_logs','temp_figs.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_monkeyF_20240429_B1.mat');
rfFile = fullfile(cfg.matDir,'THINGS_RF1s_F.mat');
assert(all(cellfun(@isfile,{attentionFile,selectionFile,responseFile, ...
    geometryFile,sessionFile,rfFile})), ...
    'Run Figaro responsiveness and attention analysis first.');
A = load(attentionFile,'OUT'); attention = A.OUT;
A = load(selectionFile,'OUT'); selection = A.OUT;
A = load(responseFile,'CACHE'); R = A.CACHE;
G = load(geometryFile,'temp_figures');
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
S = load(sessionFile,'ALLMAT','ALLCOORDS');
RF = load(rfFile,'all_centrex','all_centrey');
assert(isequal(size(R.meanAct),[1024 120 3]) && ...
    isequal(size(selection.visibleClass),[1024 120]) && ...
    isequal(size(S.ALLMAT),[120 8]) && ...
    isequal(double(R.timeWindows(3,:)),[300 500]) && ...
    isequal(size(attention.objectOnly),[1024 30]), ...
    'Figaro response or stimulus definitions changed.');

weights = double(R.nObservations(:,:,1));
means = R.meanAct(:,:,1);
squares = R.meanSqAct(:,:,1);
good = weights>0 & isfinite(means) & isfinite(squares);
weights(~good) = 0;
means(~good) = 0;
squares(~good) = 0;
nSpont = sum(weights,2);
baseline = sum(weights.*means,2)./nSpont;
secondMoment = sum(weights.*squares,2)./nSpont;
sd = sqrt(max(0,secondMoment-baseline.^2).*nSpont./(nSpont-1));
visual = selection.siteTable.maxFour;
visual(769:1024) = selection.siteTable.itQuartetMax(769:1024);
scale = sd.*visual;
xRF = double(RF.all_centrex(:));
yRF = double(RF.all_centrey(:));
assert(all(isfinite(scale(attention.significant)) & ...
    scale(attention.significant)>0) && ...
    all(selection.siteTable.hasInBoundsRF(attention.significant)));

areaNames = {'V1','V4','IT'};
areaIndices = {1:512,513:768,769:1024};
objectNames = {'crocodile','monkey'};
modeNames = {'other','background'};
results = cell(2,3,2);
summaryRows = cell(12,1);
if ~isfolder(figureDir); mkdir(figureDir); end
figureFiles = cell(2,1);
colorMap = interp1([0 .5 1], ...
    [.03 .22 .72;1 1 1;.82 0 .02],linspace(0,1,512));
for mode = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[30 25 1850 1750]);
    layout = tiledlayout(h,3,2,'Padding','compact','TileSpacing','compact');
    for area = 1:3
        candidates = areaIndices{area};
        sites = candidates(attention.significant(candidates));
        assert(~isempty(sites),'No attention-significant %s sites.', ...
            areaNames{area});
        for focal = 1:2
            samples = collectSamples(S,objects,selection,attention, ...
                R,sites,focal,modeNames{mode},xRF,yRF,baseline,scale);
            map = rasterize(samples,objects{focal},opt);
            ax = nexttile(layout,(area-1)*2+focal);
            plotMap(ax,map,objects{focal},opt.ClipRange,colorMap);
            nFocal = nnz(samples(:,10)==1);
            nOutside = nnz(samples(:,10)==0);
            title(ax,sprintf(['%s | %s attended - unattended | N=%d sites\n' ...
                '%d focal + %d %s RF samples'],areaNames{area}, ...
                objectNames{focal},numel(sites),nFocal,nOutside, ...
                modeNames{mode}),'FontWeight','bold');
            results{mode,area,focal} = struct('area',areaNames{area}, ...
                'object',objectNames{focal},'sites',sites, ...
                'samples',samples,'map',map);
            summaryRows{(mode-1)*6+(area-1)*2+focal} = table( ...
                string(modeNames{mode}),string(areaNames{area}), ...
                string(objectNames{focal}),numel(sites),size(samples,1), ...
                nFocal,nOutside,map.fractionClipped, ...
                'VariableNames',{'outsideMode','area','focalObject', ...
                'nSites','nSamples','nFocalSamples','nOutsideSamples', ...
                'fractionClipped'});
        end
    end
    title(layout,{['Figaro CompBack100 object-specific attention d'', ' ...
        '300-500 ms'],sprintf(['p<%.2f sites; city + jungle pooled; ' ...
        'focal and %s RFs only; provisional geometry'], ...
        opt.Alpha,modeNames{mode})},'FontWeight','bold');
    figureFiles{mode} = fullfile(figureDir,sprintf( ...
        'figaro_comp_back100_attention_modulation_maps_%s_threshold0p5_provisional.png', ...
        modeNames{mode}));
    print(h,figureFiles{mode},'-dpng','-r220');
    close(h);
end
summary = vertcat(summaryRows{:});
OUT = struct('results',{results},'summary',summary, ...
    'figureFiles',{figureFiles},'options',opt, ...
    'sourceAttentionFile',attentionFile, ...
    'sourceSelectionFile',selectionFile, ...
    'sourceResponseFile',responseFile, ...
    'sourceSessionFile',sessionFile, ...
    'sourceRFFile',rfFile, ...
    'sourceGeometryFile',geometryFile, ...
    'bitmapValidated',false, ...
    'description',['Focal-attended minus focal-unattended d-prime. ' ...
    'Focal-only and either other-animal-only or neither-animal RFs ' ...
    'are mapped, excluding overlap. Correct-trial first and second ' ...
    'moments are pooled across both backgrounds within each state, ' ...
    'then spatially pooled using Gaussian weights.']);
OUT.resultFile = fullfile(metadataDir, ...
    'figaro_comp_back100_attention_modulation_maps_threshold0p5_provisional.mat');
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end

function samples = collectSamples(S,objects,selection,attention,R, ...
        sites,focal,mode,xRF,yRF,baseline,scale)
sites = sites(:);
samples = nan(numel(sites)*30,10);
next = 0;
for q = attention.eligibleQuartets(:).'
    stimuli = 4*(q-1)+(1:4);
    rows = double(S.ALLMAT(stimuli,:));
    coords = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    [transforms,~] = recover_comp4_object_transforms( ...
        objects,rows(1,:),coords);
    focalOnly = attention.objectOnly(sites,q)==focal;
    if strcmp(mode,'other')
        outside = attention.objectOnly(sites,q)==3-focal;
    else
        outside = all(selection.visibleClass(sites,stimuli)==0,2);
    end
    keep = focalOnly | outside;
    if ~any(keep); continue; end
    used = sites(keep);
    focalUsed = focalOnly(keep);
    transform = transforms{focal};
    xy = (([xRF(used),yRF(used)]-transform.targetOrigin)/ ...
        transform.scale)/transform.rotation+transform.sourceOrigin;
    inside = inpolygon(xy(:,1),xy(:,2), ...
        double(objects{focal}.X(:)),double(objects{focal}.Y(:)));
    assert(isequal(inside,focalUsed), ...
        'Focal RF membership differs in quartet %d.',q);
    if rows(1,5)==focal
        targetStimuli = stimuli(3:4);
        distractorStimuli = stimuli(1:2);
    else
        targetStimuli = stimuli(1:2);
        distractorStimuli = stimuli(3:4);
    end
    [muT,m2T,nT] = groupMoments(R,used,targetStimuli, ...
        baseline(used),scale(used));
    [muD,m2D,nD] = groupMoments(R,used,distractorStimuli, ...
        baseline(used),scale(used));
    w = min(nT,nD);
    good = isfinite(muT) & isfinite(m2T) & ...
        isfinite(muD) & isfinite(m2D) & isfinite(w) & w>0;
    n = nnz(good);
    dest = next+(1:n);
    samples(dest,:) = [double(used(good)),repmat(q,n,1), ...
        xy(good,:),muT(good),m2T(good),muD(good),m2D(good), ...
        w(good),double(focalUsed(good))];
    next = next+n;
end
samples = samples(1:next,:);
assert(~isempty(samples) && ...
    size(unique(samples(:,1:2),'rows'),1)==size(samples,1));
end

function [mu,m2,n] = groupMoments(R,sites,stimuli,baseline,scale)
rawMean = reshape(double(R.meanAct(sites,stimuli,3)), ...
    numel(sites),numel(stimuli));
rawM2 = reshape(double(R.meanSqAct(sites,stimuli,3)), ...
    numel(sites),numel(stimuli));
counts = reshape(double(R.nObservations(sites,stimuli,3)), ...
    numel(sites),numel(stimuli));
n = sum(counts,2);
rawMu = sum(counts.*rawMean,2)./n;
rawSecond = sum(counts.*rawM2,2)./n;
mu = (rawMu-baseline)./scale;
m2 = (rawSecond-2.*baseline.*rawMu+baseline.^2)./scale.^2;
end

function map = rasterize(samples,object,opt)
xMin = floor(min([double(object.X(:));samples(:,3)])-opt.FramePadding);
xMax = ceil(max([double(object.X(:));samples(:,3)])+opt.FramePadding);
yMin = floor(min([double(object.Y(:));samples(:,4)])-opt.FramePadding);
yMax = ceil(max([double(object.Y(:));samples(:,4)])+opt.FramePadding);
width = xMax-xMin+1;
height = yMax-yMin+1;
xi = round(samples(:,3))-xMin+1;
yi = round(samples(:,4))-yMin+1;
linear = sub2ind([height width],yi,xi);
w = samples(:,9);
weightedSum = @(value) reshape(accumarray(linear,w.*value, ...
    [height*width 1],@sum,0),height,width);
weightMap = reshape(accumarray(linear,w, ...
    [height*width 1],@sum,0),height,width);
radius = max(1,ceil(3*opt.SmoothSigma));
axisValues = -radius:radius;
kernel = exp(-.5*(axisValues/opt.SmoothSigma).^2);
kernel = kernel/sum(kernel);
blur = @(value) conv2(conv2(value,kernel,'same'),kernel','same');
weightField = blur(weightMap);
meanT = blur(weightedSum(samples(:,5)))./max(weightField,eps);
meanD = blur(weightedSum(samples(:,7)))./max(weightField,eps);
varT = max(0,blur(weightedSum(samples(:,6)))./ ...
    max(weightField,eps)-meanT.^2);
varD = max(0,blur(weightedSum(samples(:,8)))./ ...
    max(weightField,eps)-meanD.^2);
denominator = sqrt(.5*(varT+varD));
field = (meanT-meanD)./denominator;
minimumWeight = opt.SupportFraction*max(weightField(:));
support = weightField>=minimumWeight & ...
    isfinite(field) & denominator>1e-6;
field(~support) = NaN;
supportAlpha = min(max((weightField-minimumWeight)/ ...
    max(4*minimumWeight,eps),0),1);
coverageAlpha = .55*supportAlpha;
coverageAlpha(~support) = 0;
magnitude = abs(field);
activityAlpha = min(2.5*.95.*min(max((magnitude-.02)/ ...
    (max(abs(opt.ClipRange))-.02),0),1).*supportAlpha,1);
activityAlpha(magnitude<=.02 | ~support) = 0;
finiteField = field(isfinite(field));
assert(~isempty(finiteField),'No supported d-prime field.');
map = struct('field',field,'coverageAlpha',coverageAlpha, ...
    'activityAlpha',activityAlpha,'xLimits',[xMin xMax], ...
    'yLimits',[yMin yMax], ...
    'fractionClipped',mean(finiteField<opt.ClipRange(1) | ...
    finiteField>opt.ClipRange(2)));
end

function plotMap(ax,map,object,clipRange,colorMap)
gray = repmat(reshape([.55 .55 .55],1,1,3), ...
    [size(map.field,1),size(map.field,2),1]);
base = image(ax,map.xLimits,map.yLimits,gray);
set(base,'AlphaData',map.coverageAlpha);
hold(ax,'on');
layer = imagesc(ax,map.xLimits,map.yLimits,map.field);
set(layer,'AlphaData',map.activityAlpha);
plot(ax,object.X,object.Y,'-','Color',[.08 .08 .08], ...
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
cb.Ticks = clipRange(1):.25:clipRange(2);
cb.Label.String = 'Attention d'' (focal attended - unattended)';
end
