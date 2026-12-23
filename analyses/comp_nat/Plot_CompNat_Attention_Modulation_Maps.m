function OUT = Plot_CompNat_Attention_Modulation_Maps(varargin)
% Map focal-animal attended-minus-unattended d-prime in canonical frames.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();

p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompNat'));
addParameter(p,'Alpha',0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x>0 && x<1);
addParameter(p,'WindowMs',[300 500], ...
    @(x) isnumeric(x) && numel(x)==2 && x(1)<x(2));
addParameter(p,'SmoothSigma',15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x>0);
addParameter(p,'FramePadding',30, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x>=0);
addParameter(p,'SupportFraction',0.01, ...
    @(x) isnumeric(x) && isscalar(x) && x>0 && x<1);
addParameter(p,'ClipRange',[-0.5 0.5], ...
    @(x) isnumeric(x) && numel(x)==2 && x(1)<0 && x(2)>0);
addParameter(p,'OutsideMode','other', ...
    @(x) any(strcmpi(string(x),["other" "background"])));
parse(p,varargin{:});
opt = p.Results;
outsideMode = lower(string(opt.OutsideMode));
if outsideMode=="background"
    outsideTitle = 'true-background';
else
    outsideTitle = 'other-animal';
end
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figuresDir = fullfile(outputRoot,'figures');
attentionFile = fullfile(metadataDir, ...
    'comp_nat_attention_index_histograms_V1_V4_IT_300_500ms.mat');
visibilityFile = fullfile(metadataDir,'comp_nat_rf_visible_object_N.mat');
responseFile = fullfile(metadataDir,'comp_nat_responses_3window_raw_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp_nat_visual_responsiveness_object_windows_N.mat');
geometryFile = fullfile(cfg.extrasRoot,'monkeyN','_logs','temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
assert(isfile(attentionFile) && isfile(visibilityFile) && ...
    isfile(responseFile) && isfile(selectionFile) && ...
    isfile(geometryFile) && isfile(sessionFile), ...
    'A required CompNat input file is missing.');

A = load(attentionFile,'OUT');
B = load(visibilityFile,'OUT');
C = load(responseFile,'OUT');
D = load(selectionFile,'OUT');
G = load(geometryFile,'temp_figures');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
attention = A.OUT;
RF = B.OUT;
R = C.OUT;
selection = D.OUT.siteTable;
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
assert(isequal(double(selection.site),(1:1024).') && ...
    isequal(size(RF.onMonkey),[1024 80]) && ...
    size(R.meanAct,2)==160, ...
    'Response, RF, and selection dimensions disagree.');
windowIndex = find(all(double(R.timeWindows)== ...
    opt.WindowMs(:).',2),1);
assert(~isempty(windowIndex),'Response cache lacks this window.');
trialCounts = double(reshape(R.nObservations(1,:,1),[],1));
expected = repmat(reshape(trialCounts,1,[],1), ...
    size(R.nObservations,1),1,size(R.nObservations,3));
assert(isequal(double(R.nObservations),expected), ...
    'Correct-trial counts differ across sites or windows.');
pairCounts = reshape(trialCounts,2,[]).';
pairs = attention.eligiblePairs(:);
assert(all(all(pairCounts(pairs,:) >= ...
    attention.options.MinimumTrialsPerStimulus)), ...
    'Saved eligible pairs violate the trial criterion.');

areas = ["V1";"V4";"IT"];
objectNames = ["monkey";"crocodile"];
areaResults = repmat(struct(),3,1);
summaryRows = cell(6,1);
rowIndex = 0;
for a = 1:3
    source = attention.area(a);
    assert(source.area == areas(a), ...
        'Attention-result area order is invalid.');
    significant = source.siteTable.validSite & ...
        source.siteTable.pValue<opt.Alpha;
    sites = double(source.siteTable.site(significant));
    assert(~isempty(sites) && all(RF.inBounds(sites)), ...
        'No on-screen significant %s sites.',areas(a));
    areaResults(a).area = areas(a);
    areaResults(a).selectedSites = sites;
    if areas(a)=="IT"
        visualScale = selection.itPairMax;
    else
        visualScale = selection.maxFour;
    end
    for obj = 1:2
        name = char(objectNames(obj));
        samples = collectMatchedSamples(S,objects,RF,R, ...
            selection,sites,pairs,windowIndex,obj,visualScale, ...
            outsideMode);
        map = rasterizeDprime(samples,objects{3-obj},opt);
        areaResults(a).(name).samples = samples;
        areaResults(a).(name).map = map;
        sampleDprime = calculateSampleDprime(samples);
        rowIndex = rowIndex+1;
        summaryRows{rowIndex} = table(areas(a),objectNames(obj), ...
            numel(sites),height(samples), ...
            nnz(samples.region=="focal"), ...
            nnz(samples.region==outsideMode), ...
            map.nSamplesInFrame,map.nFocalSamplesInFrame, ...
            map.nOutsideSamplesInFrame, ...
            median(sampleDprime(samples.region=="focal"),'omitnan'), ...
            median(sampleDprime(samples.region==outsideMode),'omitnan'), ...
            map.fieldRange(1),map.fieldRange(2), ...
            map.fractionClipped, ...
            'VariableNames',{'area','focalObject', ...
            'nSignificantSites','nSamples','nFocalSamples', ...
            'nOutsideSamples','nSamplesInFrame', ...
            'nFocalSamplesInFrame','nOutsideSamplesInFrame', ...
            'medianFocalDprime','medianOutsideDprime', ...
            'fieldMinimum','fieldMaximum','fractionClipped'});
    end
end
summary = vertcat(summaryRows{:});

h = figure('Color','w','Visible','off', ...
    'Name',sprintf('CompNat attention maps: %s only',outsideTitle), ...
    'NumberTitle','off','Position',[40 35 1880 1770]);
layout = tiledlayout(h,3,2,'Padding','compact', ...
    'TileSpacing','compact');
attentionMap = attentionColormap(512);
for a = 1:3
    for obj = 1:2
        name = char(objectNames(obj));
        result = areaResults(a).(name);
        ax = nexttile(layout,(a-1)*2+obj);
        plotAttentionMap(ax,result.map,objects{3-obj}, ...
            opt,attentionMap);
        title(ax,sprintf(['%s | %s attended - unattended | N=%d sites\n' ...
            '%d focal + %d %s samples'], ...
            areas(a),capitalize(name), ...
            numel(areaResults(a).selectedSites), ...
            result.map.nFocalSamplesInFrame, ...
            result.map.nOutsideSamplesInFrame,outsideTitle), ...
            'FontWeight','bold');
    end
end
title(layout,{sprintf(['CompNat object-specific attentional modulation ' ...
    'd'', %.0f-%.0f ms'],opt.WindowMs(1),opt.WindowMs(2)), ...
    sprintf(['Sites significant in the paired attention test ' ...
    '(p<%.2f uncorrected); focal and %s RFs only; ' ...
    'overlap excluded'],opt.Alpha,outsideTitle)},'FontWeight','bold');

OUT = struct();
OUT.description = ['CompNat focal-object attended-minus-unattended ' ...
    'd-prime maps for attention-significant V1, V4, and IT sites. ' ...
    'Each pair swaps foreground/attended object with identical geometry ' ...
    'and local color. Only in-bounds focal-only and selected outside ' ...
    'RF observations are included; overlap is excluded. Late spatial ' ...
    'separation is conditional on site selection.'];
OUT.area = areaResults;
OUT.summary = summary;
OUT.options = opt;
OUT.eligiblePairs = pairs;
OUT.pairTrialCounts = pairCounts;
OUT.normalization = ['Responses are baseline-subtracted and divided ' ...
    'by the site''s visual-response score times spontaneous SD before ' ...
    'local first and second moments are pooled. V1/V4 use the ' ...
    'four-window RF maximum; IT uses the pair-based maximum. D-prime ' ...
    'uses pooled attended and unattended variance, as in Comp4.'];
OUT.rfProvenanceNote = RF.rfProvenanceNote;
OUT.sourceAttentionFile = attentionFile;
OUT.sourceVisibilityFile = visibilityFile;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceSessionFile = sessionFile;
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
stem = sprintf(['comp_nat_attention_modulation_maps_monkey_crocodile_' ...
    '%g_%gms_significant_%s_only'], ...
    opt.WindowMs(1),opt.WindowMs(2),char(outsideMode));
if outsideMode=="other"
    stem = strrep(stem,'_other_only','_other_animal_only');
end
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.figFile = fullfile(figuresDir,[stem '.fig']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r220');
savefig(h,OUT.figFile);
save(OUT.resultFile,'OUT','-v7.3');
fprintf('CompNat attention-modulation map summary:\n');
disp(summary);
fprintf('Saved %s\n',OUT.pngFile);
close(h);
end


function samples = collectMatchedSamples(S,objects,RF,R,selection, ...
        sites,pairs,windowIndex,focalObject,visualScale,outsideMode)
nMaximum = numel(sites)*numel(pairs);
site = nan(nMaximum,1);
pairIndex = nan(nMaximum,1);
x = nan(nMaximum,1);
y = nan(nMaximum,1);
muT = nan(nMaximum,1);
m2T = nan(nMaximum,1);
muD = nan(nMaximum,1);
m2D = nan(nMaximum,1);
weight = nan(nMaximum,1);
region = strings(nMaximum,1);
next = 0;
baseline = double(selection.muSpont(sites));
sdSpont = double(selection.sdSpont(sites));
scale = sdSpont.*double(visualScale(sites));
assert(all(isfinite(baseline) & isfinite(scale) & scale>0), ...
    'Selected sites lack valid response normalization.');
focalClass = 3-focalObject;
for pair = pairs(:).'
    stimuli = [2*pair-1,2*pair];
    odd = S.ALLMAT(stimuli(1),:);
    even = S.ALLMAT(stimuli(2),:);
    assert(odd(4)==1 && even(4)==2 && ...
        all(abs(odd([2 3 5 6 7 8]) - ...
        even([2 3 5 6 7 8]))<1e-9), ...
        'Pair %d does not swap foreground only.',pair);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    [transforms,info] = recover_comp4_object_transforms( ...
        objects,odd,coordinates);
    assert(info.secondaryReflected==RF.secondaryReflection(pair), ...
        'Pair %d stimulus reconstruction disagrees.',pair);
    croc = RF.onCrocodile(sites,pair);
    monkey = RF.onMonkey(sites,pair);
    focalOn = monkey;
    otherOn = croc;
    if focalClass==1
        focalOn = croc;
        otherOn = monkey;
    end
    if outsideMode=="background"
        outsideOn = ~focalOn & ~otherOn;
    else
        outsideOn = otherOn & ~focalOn;
    end
    focalOnly = focalOn & ~otherOn;
    thisRegion = strings(numel(sites),1);
    thisRegion(focalOnly) = "focal";
    thisRegion(outsideOn) = outsideMode;
    displayXY = [RF.xRF(sites),RF.yRF(sites)];
    transform = transforms{focalClass};
    xy = ((displayXY-transform.targetOrigin)/transform.scale) / ...
        transform.rotation + transform.sourceOrigin;
    inside = inpolygon(xy(:,1),xy(:,2), ...
        double(objects{focalClass}.X(:)), ...
        double(objects{focalClass}.Y(:)));
    assert(isequal(inside,focalOn), ...
        'Pair %d canonical object membership disagrees.',pair);
    if odd(5)==focalClass
        stimulusT = stimuli(2);
        stimulusD = stimuli(1);
    else
        stimulusT = stimuli(1);
        stimulusD = stimuli(2);
    end
    [thisMuT,thisM2T] = normalizedMoments( ...
        R,sites,stimulusT,windowIndex,baseline,scale);
    [thisMuD,thisM2D] = normalizedMoments( ...
        R,sites,stimulusD,windowIndex,baseline,scale);
    thisWeight = min( ...
        reshape(double(R.nObservations(sites,stimulusT,windowIndex)),[],1), ...
        reshape(double(R.nObservations(sites,stimulusD,windowIndex)),[],1));
    keep = (focalOnly | outsideOn) & ...
        isfinite(thisMuT) & isfinite(thisM2T) & ...
        isfinite(thisMuD) & isfinite(thisM2D) & ...
        isfinite(thisWeight) & thisWeight>0;
    ids = find(keep);
    rows = next+(1:numel(ids));
    site(rows) = sites(ids);
    pairIndex(rows) = pair;
    x(rows) = xy(ids,1);
    y(rows) = xy(ids,2);
    muT(rows) = thisMuT(ids);
    m2T(rows) = thisM2T(ids);
    muD(rows) = thisMuD(ids);
    m2D(rows) = thisM2D(ids);
    weight(rows) = thisWeight(ids);
    region(rows) = thisRegion(ids);
    next = next+numel(ids);
end
rows = (1:next).';
samples = table(site(rows),pairIndex(rows),x(rows),y(rows), ...
    muT(rows),m2T(rows),muD(rows),m2D(rows),weight(rows), ...
    region(rows), ...
    'VariableNames',{'site','pair','x','y','muTarget', ...
    'meanSquareTarget','muDistractor','meanSquareDistractor', ...
    'weight','region'});
assert(all(ismember(samples.region,["focal" outsideMode])) && ...
    size(unique(samples{:,{'site','pair'}},'rows'),1)== ...
    height(samples), ...
    'Invalid or duplicate focal/outside RF observations.');
end


function [mu,secondMoment] = normalizedMoments( ...
        R,sites,stimulus,windowIndex,baseline,scale)
rawMean = reshape(double(R.meanAct(sites,stimulus,windowIndex)),[],1);
rawSecondMoment = reshape(double( ...
    R.meanSqAct(sites,stimulus,windowIndex)),[],1);
mu = (rawMean-baseline)./scale;
secondMoment = (rawSecondMoment - ...
    2.*baseline.*rawMean + baseline.^2)./(scale.^2);
end


function dprime = calculateSampleDprime(samples)
varianceT = max(0,samples.meanSquareTarget-samples.muTarget.^2);
varianceD = max(0,samples.meanSquareDistractor- ...
    samples.muDistractor.^2);
denominator = sqrt(0.5*(varianceT+varianceD));
dprime = (samples.muTarget-samples.muDistractor)./denominator;
dprime(~isfinite(dprime) | denominator<=1e-6) = NaN;
end


function map = rasterizeDprime(samples,object,opt)
assert(~isempty(samples),'No attention samples to map.');
xMin = floor(min([double(object.X(:));samples.x])-opt.FramePadding);
xMax = ceil(max([double(object.X(:));samples.x])+opt.FramePadding);
yMin = floor(min([double(object.Y(:));samples.y])-opt.FramePadding);
yMax = ceil(max([double(object.Y(:));samples.y])+opt.FramePadding);
width = xMax-xMin+1;
height = yMax-yMin+1;
xi = round(samples.x)-xMin+1;
yi = round(samples.y)-yMin+1;
w = samples.weight;
valid = isfinite(xi) & isfinite(yi) & isfinite(w) & w>0 & ...
    isfinite(samples.muTarget) & ...
    isfinite(samples.meanSquareTarget) & ...
    isfinite(samples.muDistractor) & ...
    isfinite(samples.meanSquareDistractor) & ...
    xi>=1 & xi<=width & yi>=1 & yi<=height;
assert(all(valid),'An included RF sample fell outside the map frame.');
linear = sub2ind([height width],yi,xi);
weightMap = mapSum(linear,w,height,width);
sumTMap = mapSum(linear,w.*samples.muTarget,height,width);
sumT2Map = mapSum(linear,w.*samples.meanSquareTarget,height,width);
sumDMap = mapSum(linear,w.*samples.muDistractor,height,width);
sumD2Map = mapSum(linear,w.*samples.meanSquareDistractor,height,width);
radius = max(1,ceil(3*opt.SmoothSigma));
coordinate = -radius:radius;
kernel = exp(-0.5*(coordinate/opt.SmoothSigma).^2);
kernel = kernel/sum(kernel);
blur = @(value) conv2(conv2(value,kernel,'same'),kernel','same');
weightField = blur(weightMap);
sumT = blur(sumTMap);
sumT2 = blur(sumT2Map);
sumD = blur(sumDMap);
sumD2 = blur(sumD2Map);
meanT = sumT./max(weightField,eps);
meanD = sumD./max(weightField,eps);
varianceT = max(0,sumT2./max(weightField,eps)-meanT.^2);
varianceD = max(0,sumD2./max(weightField,eps)-meanD.^2);
denominator = sqrt(0.5*(varianceT+varianceD));
field = (meanT-meanD)./denominator;
minimumWeight = opt.SupportFraction*max(weightField(:));
support = weightField>=minimumWeight & isfinite(field) & ...
    denominator>1e-6;
field(~support) = NaN;
supportAlpha = (weightField-minimumWeight)/ ...
    max(4*minimumWeight,eps);
supportAlpha = min(max(supportAlpha,0),1);
coverageAlpha = 0.55*supportAlpha;
coverageAlpha(~support) = 0;
magnitude = abs(field);
alphaThreshold = 0.02;
valueAlpha = (magnitude-alphaThreshold)/ ...
    max(max(abs(opt.ClipRange))-alphaThreshold,eps);
valueAlpha = min(max(valueAlpha,0),1);
activityAlpha = min(2.5*0.95.*valueAlpha.*supportAlpha,1);
activityAlpha(magnitude<=alphaThreshold | ~support) = 0;
finiteField = field(isfinite(field));
assert(~isempty(finiteField),'No supported d-prime field.');
map = struct('field',field,'weight',weightField,'support',support, ...
    'coverageAlpha',coverageAlpha,'activityAlpha',activityAlpha, ...
    'xLimits',[xMin xMax],'yLimits',[yMin yMax], ...
    'nSamplesInFrame',nnz(valid), ...
    'nFocalSamplesInFrame',nnz(valid & samples.region=="focal"), ...
    'nOutsideSamplesInFrame',nnz(valid & samples.region~="focal"), ...
    'fieldRange',[min(finiteField) max(finiteField)], ...
    'fractionClipped',mean(finiteField<opt.ClipRange(1) | ...
    finiteField>opt.ClipRange(2)));
end


function value = mapSum(linear,samples,height,width)
value = reshape(accumarray(linear,samples,[height*width 1],@sum,0), ...
    [height width]);
end


function plotAttentionMap(ax,map,object,opt,attentionMap)
gray = repmat(reshape([0.55 0.55 0.55],1,1,3), ...
    [size(map.field,1),size(map.field,2),1]);
coverageImage = image(ax,map.xLimits,map.yLimits,gray);
set(coverageImage,'AlphaData',map.coverageAlpha);
hold(ax,'on');
attentionImage = imagesc(ax,map.xLimits,map.yLimits,map.field);
set(attentionImage,'AlphaData',map.activityAlpha);
plot(ax,object.X,object.Y,'-','Color',[0.08 0.08 0.08], ...
    'LineWidth',1.8);
for cue = 1:size(object.cues,1)
    plot(ax,object.cues(cue,1),object.cues(cue,2),'p', ...
        'MarkerSize',9,'MarkerFaceColor','w', ...
        'MarkerEdgeColor','k','LineWidth',1);
end
set(ax,'YDir','normal');
axis(ax,'image');
xlim(ax,map.xLimits);
ylim(ax,map.yLimits);
axis(ax,'off');
colormap(ax,attentionMap);
caxis(ax,opt.ClipRange);
cb = colorbar(ax);
cb.Ticks = opt.ClipRange(1):0.25:opt.ClipRange(2);
cb.Label.String = 'Attention d'' (focal attended - unattended)';
end


function map = attentionColormap(nColors)
colors = [0.03 0.22 0.72;1 1 1;0.82 0 0.02];
map = interp1([0 0.5 1],colors, ...
    linspace(0,1,nColors),'linear');
end


function value = capitalize(value)
value(1) = upper(value(1));
end
