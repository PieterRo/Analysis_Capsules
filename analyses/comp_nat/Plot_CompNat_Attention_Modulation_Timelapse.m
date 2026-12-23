function OUT = Plot_CompNat_Attention_Modulation_Timelapse(varargin)
% Animate the existing CompNat background-only attention maps in 50 ms bins.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompNat'));
addParameter(p,'CueIndex',1, ...
    @(x) isnumeric(x) && isscalar(x) && ismember(x,[1 2]));
addParameter(p,'BinEdgesMs',0:50:500, ...
    @(x) isnumeric(x) && isrow(x) && numel(x)>=2 && ...
    all(isfinite(x)) && all(diff(x)>0));
addParameter(p,'FrameDelaySeconds',0.7, ...
    @(x) isnumeric(x) && isscalar(x) && x>0);
addParameter(p,'SmoothSigma',15, ...
    @(x) isnumeric(x) && isscalar(x) && x>0);
addParameter(p,'SupportFraction',0.01, ...
    @(x) isnumeric(x) && isscalar(x) && x>0 && x<1);
addParameter(p,'ClipRange',[-0.5 0.5], ...
    @(x) isnumeric(x) && numel(x)==2 && x(1)<0 && x(2)>0);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figuresDir = fullfile(char(opt.OutputRoot),'figures');
staticFile = fullfile(metadataDir, ...
    ['comp_nat_attention_modulation_maps_monkey_crocodile_' ...
    '300_500ms_significant_background_only.mat']);
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_nat', ...
    'ObjAtt_Shapes_comp_nat_MUA_trials.mat');
assert(isfile(staticFile) && isfile(trialFile), ...
    'The background-only map or raw trial file is missing.');
loaded = load(staticFile,'OUT');
reference = loaded.OUT;
selection = load(reference.sourceSelectionFile,'OUT');
siteTable = selection.OUT.siteTable;
session = load(reference.sourceSessionFile,'ALLMAT');
geometry = load(fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'temp_figs.mat'),'temp_figures');
objects = {geometry.temp_figures.class2_complexity4, ...
    geometry.temp_figures.class1_complexity4};
names = {'monkey','crocodile'};
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && size(trialInfo,1)==nTrials && ...
    numel(timeMs)==nTimes && isequal(timeMs,-200:499) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    session.ALLMAT(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Raw trials and saved stimulus definitions disagree.');
edges = double(opt.BinEdgesMs);
assert(edges(1)>=0 && edges(end)<=500, ...
    'Bin edges must lie within the stimulus response interval.');
nBins = numel(edges)-1;
binMask = false(nBins,nTimes);
for bin = 1:nBins
    binMask(bin,:) = timeMs>=edges(bin) & timeMs<edges(bin+1);
end
lateMask = timeMs>=300 & timeMs<500;
assert(all(any(binMask,2)) && any(lateMask), ...
    'A requested time bin has no neural samples.');
correct = trialInfo(:,9)==1;
stimulus = trialInfo(:,1);
assert(all(stimulus==floor(stimulus) & stimulus>=1 & ...
    stimulus<=160),'Invalid stimulus ID in raw trials.');
cueIndex = ones(80,2);
for obj = 1:2
    rows = session.ALLMAT(1:2:160,:);
    isPrimary = rows(:,5)==3-obj;
    cueIndex(isPrimary,obj) = rows(isPrimary,7);
end
assert(all(sum(cueIndex==1,1)==56) && ...
    all(sum(cueIndex==2,1)==24), ...
    'Focal-animal cue indices disagree with the CompNat design.');
sites = unique(vertcat(reference.area.selectedSites));
meanAct = nan(1024,160,nBins+1);
meanSqAct = nan(1024,160,nBins+1);
for i = 1:numel(sites)
    site = sites(i);
    raw = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(raw),[nTrials nTimes]), ...
        'Raw response dimensions changed for site %d.',site);
    for bin = 1:nBins+1
        if bin==nBins+1
            mask = lateMask;
        else
            mask = binMask(bin,:);
        end
        trialMean = mean(raw(:,mask),2,'omitnan');
        trialMeanSq = mean(raw(:,mask).^2,2,'omitnan');
        valid = correct & isfinite(trialMean) & ...
            isfinite(trialMeanSq);
        meanAct(site,:,bin) = accumarray( ...
            stimulus(valid),trialMean(valid),[160 1],@mean,NaN).';
        meanSqAct(site,:,bin) = accumarray( ...
            stimulus(valid),trialMeanSq(valid),[160 1],@mean,NaN).';
    end
    if i==1 || mod(i,20)==0 || i==numel(sites)
        fprintf('CompNat animation moments: site %d/%d\n',i,numel(sites));
    end
end

areaNames = ["V1";"V4";"IT"];
results = repmat(struct(),3,1);
validationError = 0;
summaryRows = cell(3*2*nBins,1);
for a = 1:3
    results(a).area = areaNames(a);
    for obj = 1:2
        name = names{obj};
        sample = reference.area(a).(name).samples;
        sample = sample(cueIndex(sample.pair,obj)==opt.CueIndex,:);
        assert(~isempty(sample), ...
            'No cue-%d samples for %s %s.', ...
            opt.CueIndex,areaNames(a),name);
        assert(all(ismember(sample.region,["focal" "background"])), ...
            'Expected only focal and true-background RF samples.');
        n = height(sample);
        focalStim = 2*sample.pair-1;
        swap = session.ALLMAT(focalStim,5)==3-obj;
        stimT = focalStim;
        stimT(swap) = stimT(swap)+1;
        stimD = focalStim;
        stimD(~swap) = stimD(~swap)+1;
        baseline = double(siteTable.muSpont(sample.site));
        sd = double(siteTable.sdSpont(sample.site));
        if areaNames(a)=="IT"
            visualScale = double(siteTable.itPairMax(sample.site));
        else
            visualScale = double(siteTable.maxFour(sample.site));
        end
        scale = sd.*visualScale;
        assert(all(isfinite(scale) & scale>0));
        spatial = prepareSpatial(sample,reference.area(a).(name).map,opt);
        maps = cell(nBins,1);
        for bin = 1:nBins+1
            t = sub2ind(size(meanAct),sample.site,stimT, ...
                repmat(bin,n,1));
            d = sub2ind(size(meanAct),sample.site,stimD, ...
                repmat(bin,n,1));
            muT = (meanAct(t)-baseline)./scale;
            muD = (meanAct(d)-baseline)./scale;
            m2T = (meanSqAct(t)-2*baseline.*meanAct(t)+ ...
                baseline.^2)./scale.^2;
            m2D = (meanSqAct(d)-2*baseline.*meanAct(d)+ ...
                baseline.^2)./scale.^2;
            assert(all(isfinite(muT) & isfinite(muD) & ...
                isfinite(m2T) & isfinite(m2D)), ...
                'Missing responses in %s %s bin %d.',areaNames(a),name,bin);
            if bin==nBins+1
                expected = sample{:,{'muTarget','meanSquareTarget', ...
                    'muDistractor','meanSquareDistractor'}};
                observed = [muT m2T muD m2D];
                validationError = max(validationError, ...
                    max(abs(observed(:)-expected(:))));
            else
                maps{bin} = spatialMap(spatial,muT,m2T,muD,m2D,opt);
                k = (a-1)*2*nBins+(obj-1)*nBins+bin;
                summaryRows{k} = table(areaNames(a),string(name), ...
                    edges(bin),edges(bin+1),n, ...
                    nnz(sample.region=="focal"), ...
                    nnz(sample.region=="background"), ...
                    'VariableNames',{'area','focalObject','startMs', ...
                    'endMs','nSamples','nFocalSamples', ...
                    'nBackgroundSamples'});
            end
        end
        results(a).(name).samples = sample(:, ...
            {'site','pair','x','y','region','weight'});
        results(a).(name).maps = maps;
        results(a).(name).frame = spatial.frame;
    end
end
assert(validationError<1e-6, ...
    'Raw 300-500 ms moments do not reproduce the static maps.');
summary = vertcat(summaryRows{:});
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
gifFiles = cell(2,1);
frameFiles = cell(2,nBins);
for obj = 1:2
    name = names{obj};
    stem = sprintf(['comp_nat_%s_cue%d_attention_dprime_background_' ...
        '0_500ms_50ms'],name,opt.CueIndex);
    gifFiles{obj} = fullfile(figuresDir,[stem '.gif']);
    frameDir = fullfile(figuresDir,[stem '_frames']);
    if ~isfolder(frameDir)
        mkdir(frameDir);
    end
    for bin = 1:nBins
        h = figure('Color','w','Visible','off', ...
            'Position',[40 40 1200 1500]);
        layout = tiledlayout(h,3,1,'Padding','compact', ...
            'TileSpacing','compact');
        title(layout,sprintf('%s | cue %d | attention d'' | %d-%d ms', ...
            capitalize(name),opt.CueIndex,edges(bin),edges(bin+1)), ...
            'FontSize',25,'FontWeight','bold');
        for a = 1:3
            ax = nexttile(layout,a);
            map = results(a).(name).maps{bin};
            drawMap(ax,map,objects{obj},opt);
            title(ax,sprintf('%s | %d significant sites | %d focal + %d background RF samples', ...
                areaNames(a),numel(reference.area(a).selectedSites), ...
                nnz(results(a).(name).samples.region=="focal"), ...
                nnz(results(a).(name).samples.region=="background")), ...
                'FontWeight','bold');
            if a==2
                cb = colorbar(ax);
                cb.Label.String = 'Attention d'' (focal attended - unattended)';
            end
        end
        xlabel(layout,sprintf(['%d-%d ms from stimulus onset | ' ...
            'fixed color scale [%.1f, %.1f] | cue %d only'], ...
            edges(bin),edges(bin+1),opt.ClipRange,opt.CueIndex));
        frameFiles{obj,bin} = fullfile(frameDir, ...
            sprintf('%s_%03d_%03dms.png',stem,edges(bin),edges(bin+1)));
        print(h,frameFiles{obj,bin},'-dpng','-r100');
        close(h);
        rgb = imread(frameFiles{obj,bin});
        [indexed,palette] = rgb2ind(rgb,256,'nodither');
        if bin==1
            imwrite(indexed,palette,gifFiles{obj},'gif', ...
                'LoopCount',Inf,'DelayTime',opt.FrameDelaySeconds);
        else
            imwrite(indexed,palette,gifFiles{obj},'gif', ...
                'WriteMode','append', ...
                'DelayTime',opt.FrameDelaySeconds);
        end
        fprintf('Saved %s frame %d/%d\n',name,bin,nBins);
    end
end
OUT = struct();
OUT.description = ['Focal-attended minus unattended d-prime in ten ' ...
    '50 ms bins. Fixed significant sites from the 300-500 ms ' ...
    'background-only static maps; RF-pair samples are restricted ' ...
    'to the focal animal cue index requested. Each ' ...
    'stimulus pair changes attended/foreground object while preserving ' ...
    'geometry and color. Color scale and spatial support are fixed ' ...
    'across time. Maps are descriptive, not pixelwise tests.'];
for a = 1:3
    for obj = 1:2
        name = names{obj};
        results(a).(name) = rmfield(results(a).(name), ...
            {'maps','frame'});
    end
end
OUT.area = results;
OUT.summary = summary;
OUT.binEdgesMs = edges;
OUT.options = opt;
OUT.validationMaxMomentError = validationError;
OUT.sourceStaticFile = staticFile;
OUT.sourceTrialFile = trialFile;
OUT.gifFiles = gifFiles;
OUT.frameFiles = frameFiles;
OUT.resultFile = fullfile(metadataDir, ...
    sprintf(['comp_nat_attention_dprime_background_cue%d_' ...
    'timelapse_0_500ms_50ms.mat'],opt.CueIndex));
save(OUT.resultFile,'OUT','-v7.3');
fprintf('Static-window moment validation error: %.3g\n',validationError);
fprintf('Saved %s\nSaved %s\n',gifFiles{1},gifFiles{2});
end


function spatial = prepareSpatial(samples,frame,opt)
xMin = frame.xLimits(1);
yMin = frame.yLimits(1);
width = diff(frame.xLimits)+1;
height = diff(frame.yLimits)+1;
xi = round(samples.x)-xMin+1;
yi = round(samples.y)-yMin+1;
assert(all(xi>=1 & xi<=width & yi>=1 & yi<=height), ...
    'A saved RF sample lies outside its static map frame.');
linear = sub2ind([height width],yi,xi);
radius = max(1,ceil(3*opt.SmoothSigma));
coordinate = -radius:radius;
kernel = exp(-0.5*(coordinate/opt.SmoothSigma).^2);
kernel = kernel/sum(kernel);
blur = @(value) conv2(conv2(value,kernel,'same'),kernel','same');
weight = reshape(accumarray(linear,samples.weight, ...
    [height*width 1],@sum,0),height,width);
weightField = blur(weight);
minimumWeight = opt.SupportFraction*max(weightField(:));
supportAlpha = (weightField-minimumWeight)/max(4*minimumWeight,eps);
supportAlpha = min(max(supportAlpha,0),1);
spatial = struct('linear',linear,'height',height,'width',width, ...
    'weight',samples.weight,'weightField',weightField, ...
    'minimumWeight',minimumWeight,'supportAlpha',supportAlpha, ...
    'blur',blur,'frame',frame);
end


function map = spatialMap(spatial,muT,m2T,muD,m2D,opt)
moment = @(value) reshape(accumarray(spatial.linear, ...
    spatial.weight.*value,[spatial.height*spatial.width 1], ...
    @sum,0),spatial.height,spatial.width);
sumT = spatial.blur(moment(muT));
sumT2 = spatial.blur(moment(m2T));
sumD = spatial.blur(moment(muD));
sumD2 = spatial.blur(moment(m2D));
weight = max(spatial.weightField,eps);
meanT = sumT./weight;
meanD = sumD./weight;
varianceT = max(0,sumT2./weight-meanT.^2);
varianceD = max(0,sumD2./weight-meanD.^2);
denominator = sqrt(0.5*(varianceT+varianceD));
field = (meanT-meanD)./denominator;
support = spatial.weightField>=spatial.minimumWeight & ...
    isfinite(field) & denominator>1e-6;
field(~support) = NaN;
coverageAlpha = 0.55*spatial.supportAlpha;
coverageAlpha(~support) = 0;
magnitude = abs(field);
threshold = 0.02;
valueAlpha = (magnitude-threshold)/ ...
    max(max(abs(opt.ClipRange))-threshold,eps);
valueAlpha = min(max(valueAlpha,0),1);
activityAlpha = min(2.5*0.95.*valueAlpha.* ...
    spatial.supportAlpha,1);
activityAlpha(magnitude<=threshold | ~support) = 0;
map = struct('field',field,'coverageAlpha',coverageAlpha, ...
    'activityAlpha',activityAlpha, ...
    'xLimits',spatial.frame.xLimits, ...
    'yLimits',spatial.frame.yLimits);
end


function drawMap(ax,map,object,opt)
gray = repmat(reshape([0.55 0.55 0.55],1,1,3), ...
    [size(map.field,1),size(map.field,2),1]);
coverage = image(ax,map.xLimits,map.yLimits,gray);
set(coverage,'AlphaData',map.coverageAlpha);
hold(ax,'on');
activity = imagesc(ax,map.xLimits,map.yLimits,map.field);
set(activity,'AlphaData',map.activityAlpha);
plot(ax,object.X,object.Y,'-','Color',[0.08 0.08 0.08], ...
    'LineWidth',1.8);
cue = opt.CueIndex;
plot(ax,object.cues(cue,1),object.cues(cue,2),'p', ...
    'MarkerSize',11,'MarkerFaceColor','w', ...
    'MarkerEdgeColor','k','LineWidth',1);
text(ax,object.cues(cue,1),object.cues(cue,2),'C', ...
    'FontSize',8,'FontWeight','bold', ...
    'HorizontalAlignment','center','VerticalAlignment','middle');
set(ax,'YDir','normal');
axis(ax,'image');
xlim(ax,map.xLimits);
ylim(ax,map.yLimits);
axis(ax,'off');
colormap(ax,interp1([0 0.5 1], ...
    [0.03 0.22 0.72;1 1 1;0.82 0 0.02], ...
    linspace(0,1,512),'linear'));
caxis(ax,opt.ClipRange);
end


function value = capitalize(value)
value(1) = upper(value(1));
end
