function OUT = Plot_CompBack100_Attention_Modulation_Timelapse(varargin)
% Animate cue-specific background-only attention maps in 50 ms bins.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'CueIndex',1, ...
    @(x) isnumeric(x) && isscalar(x) && ismember(x,[1 2]));
addParameter(p,'BinEdgesMs',0:50:500, ...
    @(x) isnumeric(x) && isrow(x) && numel(x)>=2 && ...
    all(isfinite(x)) && all(diff(x)>0));
addParameter(p,'FrameDelaySeconds',0.7);
addParameter(p,'SmoothSigma',15);
addParameter(p,'SupportFraction',0.01);
addParameter(p,'ClipRange',[-0.5 0.5]);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
staticFile = fullfile(metadataDir, ...
    ['comp_back100_attention_modulation_maps_monkey_crocodile_' ...
    '300_500ms_significant_background_only.mat']);
selectionFile = fullfile(metadataDir, ...
    'comp_back100_visual_responsiveness_object_windows_N.mat');
rfFile = fullfile(metadataDir, ...
    'comp_back100_rf_visible_object_N.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
geometryFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'temp_figs.mat');
assert(isfile(staticFile) && isfile(selectionFile) && ...
    isfile(rfFile) && isfile(trialFile) && ...
    isfile(sessionFile) && isfile(geometryFile), ...
    'A required CompBack100 animation input is missing.');
A = load(staticFile,'OUT'); reference = A.OUT;
A = load(selectionFile,'OUT'); siteTable = A.OUT.siteTable;
A = load(rfFile,'OUT'); RF = A.OUT;
S = load(sessionFile,'ALLMAT');
G = load(geometryFile,'temp_figures');
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
names = {'crocodile','monkey'};
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && size(trialInfo,1)==nTrials && ...
    nTimes==numel(timeMs) && isequal(timeMs,-200:499) && ...
    isequal(size(S.ALLMAT),[320 8]) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    S.ALLMAT(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Raw trials and saved stimulus definitions disagree.');
edges = double(opt.BinEdgesMs);
assert(edges(1)>=0 && edges(end)<=500, ...
    'Bin edges must lie in the stimulus response interval.');
nBins = numel(edges)-1;
binMask = false(nBins,nTimes);
for bin = 1:nBins
    binMask(bin,:) = timeMs>=edges(bin) & ...
        timeMs<edges(bin+1);
end
lateMask = timeMs>=300 & timeMs<500;
assert(all(any(binMask,2)) && any(lateMask));
correct = trialInfo(:,9)==1;
stimulus = trialInfo(:,1);
assert(all(stimulus==floor(stimulus) & ...
    stimulus>=1 & stimulus<=320));
assert(isequal(size(RF.cueIndex),[80 2]) && ...
    all(sum(RF.cueIndex==1,1)==56) && ...
    all(sum(RF.cueIndex==2,1)==24), ...
    'Cue indices disagree with the validated CompBack100 design.');

siteCells = cell(6,1);
for a = 1:3
    for object = 1:2
        siteCells{(a-1)*2+object} = ...
            reference.area{a,object}.sites(:);
    end
end
sites = unique(vertcat(siteCells{:}));
meanAct = nan(1024,320,nBins+1);
meanSqAct = nan(1024,320,nBins+1);
for i = 1:numel(sites)
    site = sites(i);
    raw = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(raw),[nTrials nTimes]), ...
        'Raw response dimensions changed at site %d.',site);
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
        meanAct(site,:,bin) = accumarray(stimulus(valid), ...
            trialMean(valid),[320 1],@mean,NaN).';
        meanSqAct(site,:,bin) = accumarray(stimulus(valid), ...
            trialMeanSq(valid),[320 1],@mean,NaN).';
    end
    if i==1 || mod(i,25)==0 || i==numel(sites)
        fprintf('CompBack100 animation moments: site %d/%d\n', ...
            i,numel(sites));
    end
end

areas = ["V1";"V4";"IT"];
results = cell(3,2);
summaryRows = cell(3*2*nBins,1);
validationError = 0;
trialCounts = accumarray(stimulus(correct),1,[320 1],@sum,0);
for a = 1:3
    for object = 1:2
        saved = reference.area{a,object};
        sample = saved.samples;
        sample = sample(RF.cueIndex(sample.quartet,object)== ...
            opt.CueIndex,:);
        assert(~isempty(sample) && ...
            all(ismember(sample.region,["focal" "background"])), ...
            'No valid cue-%d samples for %s %s.', ...
            opt.CueIndex,areas(a),names{object});
        n = height(sample);
        firstStimulus = 4*(sample.quartet-1)+1;
        primaryClass = S.ALLMAT(firstStimulus,5);
        targetStimuli = [firstStimulus firstStimulus+1];
        distractorStimuli = [firstStimulus+2 firstStimulus+3];
        swap = primaryClass==object;
        targetStimuli(swap,:) = [firstStimulus(swap)+2 ...
            firstStimulus(swap)+3];
        distractorStimuli(swap,:) = [firstStimulus(swap) ...
            firstStimulus(swap)+1];
        baseline = double(siteTable.muSpont(sample.site));
        sd = double(siteTable.sdSpont(sample.site));
        if a==3
            visualScale = double( ...
                siteTable.itQuartetMax(sample.site));
        else
            visualScale = double(siteTable.maxFour(sample.site));
        end
        scale = sd.*visualScale;
        assert(all(isfinite(scale) & scale>0));
        spatial = prepareSpatial(sample,saved.map,opt);
        maps = cell(nBins,1);
        for bin = 1:nBins+1
            [rawT,rawT2] = pooledMoments(meanAct,meanSqAct, ...
                trialCounts,sample.site,targetStimuli,bin);
            [rawD,rawD2] = pooledMoments(meanAct,meanSqAct, ...
                trialCounts,sample.site,distractorStimuli,bin);
            muT = (rawT-baseline)./scale;
            muD = (rawD-baseline)./scale;
            m2T = (rawT2-2*baseline.*rawT+ ...
                baseline.^2)./scale.^2;
            m2D = (rawD2-2*baseline.*rawD+ ...
                baseline.^2)./scale.^2;
            assert(all(isfinite(muT) & isfinite(muD) & ...
                isfinite(m2T) & isfinite(m2D)), ...
                'Missing response moments in %s %s bin %d.', ...
                areas(a),names{object},bin);
            if bin==nBins+1
                expected = sample{:,{'muT','m2T','muD','m2D'}};
                observed = [muT m2T muD m2D];
                validationError = max(validationError, ...
                    max(abs(observed(:)-expected(:))));
            else
                maps{bin} = spatialMap( ...
                    spatial,muT,m2T,muD,m2D,opt);
                index = (a-1)*2*nBins+(object-1)*nBins+bin;
                summaryRows{index} = table(areas(a), ...
                    string(names{object}),edges(bin),edges(bin+1), ...
                    n,nnz(sample.region=="focal"), ...
                    nnz(sample.region=="background"), ...
                    'VariableNames',{'area','focalObject', ...
                    'startMs','endMs','nSamples', ...
                    'nFocalSamples','nBackgroundSamples'});
            end
        end
        results{a,object} = struct('area',areas(a), ...
            'object',string(names{object}), ...
            'samples',sample(:, ...
            {'site','quartet','x','y','region','weight'}), ...
            'maps',{maps});
    end
end
assert(validationError<1e-6, ...
    'Raw 300-500 ms moments do not reproduce static map samples.');
summary = vertcat(summaryRows{:});

if ~isfolder(figureDir); mkdir(figureDir); end
gifFiles = cell(2,1);
frameFiles = cell(2,nBins);
for object = 1:2
    name = names{object};
    stem = sprintf(['comp_back100_%s_cue%d_attention_dprime_' ...
        'background_0_500ms_50ms'],name,opt.CueIndex);
    gifFiles{object} = fullfile(figureDir,[stem '.gif']);
    frameDir = fullfile(figureDir,[stem '_frames']);
    if ~isfolder(frameDir); mkdir(frameDir); end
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
            drawMap(ax,results{a,object}.maps{bin}, ...
                objects{object},opt);
            title(ax,sprintf(['%s | %d significant sites | ' ...
                '%d focal + %d background RF samples'], ...
                areas(a),numel(reference.area{a,object}.sites), ...
                nnz(results{a,object}.samples.region=="focal"), ...
                nnz(results{a,object}.samples.region=="background")), ...
                'FontWeight','bold');
            if a==2
                cb = colorbar(ax);
                cb.Label.String = ...
                    'Attention d'' (focal attended - unattended)';
            end
        end
        xlabel(layout,sprintf(['%d-%d ms | fixed scale ' ...
            '[%.1f, %.1f] | cue %d only'], ...
            edges(bin),edges(bin+1),opt.ClipRange,opt.CueIndex));
        frameFiles{object,bin} = fullfile(frameDir, ...
            sprintf('%s_%03d_%03dms.png',stem, ...
            edges(bin),edges(bin+1)));
        print(h,frameFiles{object,bin},'-dpng','-r100');
        close(h);
        rgb = imread(frameFiles{object,bin});
        [indexed,palette] = rgb2ind(rgb,256,'nodither');
        if bin==1
            imwrite(indexed,palette,gifFiles{object},'gif', ...
                'LoopCount',Inf, ...
                'DelayTime',opt.FrameDelaySeconds);
        else
            imwrite(indexed,palette,gifFiles{object},'gif', ...
                'WriteMode','append', ...
                'DelayTime',opt.FrameDelaySeconds);
        end
        fprintf('Saved %s frame %d/%d\n',name,bin,nBins);
    end
end
OUT = struct();
OUT.description = ['Focal-attended minus unattended d-prime in ten ' ...
    '50 ms bins. Significant sites and focal/background RF samples ' ...
    'come from the 300-500 ms static maps, restricted to the chosen ' ...
    'animal cue. Jungle and city trial moments are pooled within ' ...
    'attentional state; color scale and spatial support are fixed ' ...
    'across frames. Maps are descriptive, not pixelwise tests.'];
for a = 1:3
    for object = 1:2
        results{a,object} = rmfield(results{a,object},'maps');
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
    sprintf(['comp_back100_attention_dprime_background_cue%d_' ...
    'timelapse_0_500ms_50ms.mat'],opt.CueIndex));
save(OUT.resultFile,'OUT','-v7.3');
fprintf('Static-window moment validation error: %.3g\n', ...
    validationError);
end

function [mu,m2] = pooledMoments(meanAct,meanSqAct,counts, ...
        sites,stimuli,bin)
n = numel(sites);
first = sub2ind(size(meanAct),sites,stimuli(:,1), ...
    repmat(bin,n,1));
second = sub2ind(size(meanAct),sites,stimuli(:,2), ...
    repmat(bin,n,1));
n1 = counts(stimuli(:,1));
n2 = counts(stimuli(:,2));
weight = n1+n2;
mu = (n1.*meanAct(first)+n2.*meanAct(second))./weight;
m2 = (n1.*meanSqAct(first)+n2.*meanSqAct(second))./weight;
end

function spatial = prepareSpatial(samples,frame,opt)
xMin = frame.xLimits(1);
yMin = frame.yLimits(1);
width = diff(frame.xLimits)+1;
height = diff(frame.yLimits)+1;
xi = round(samples.x)-xMin+1;
yi = round(samples.y)-yMin+1;
assert(all(xi>=1 & xi<=width & yi>=1 & yi<=height));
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
supportAlpha = min(max((weightField-minimumWeight)/ ...
    max(4*minimumWeight,eps),0),1);
spatial = struct('linear',linear,'height',height, ...
    'width',width,'weight',samples.weight, ...
    'weightField',weightField,'minimumWeight',minimumWeight, ...
    'supportAlpha',supportAlpha,'blur',blur,'frame',frame);
end

function map = spatialMap(spatial,muT,m2T,muD,m2D,opt)
moment = @(value) reshape(accumarray(spatial.linear, ...
    spatial.weight.*value, ...
    [spatial.height*spatial.width 1],@sum,0), ...
    spatial.height,spatial.width);
weight = max(spatial.weightField,eps);
meanT = spatial.blur(moment(muT))./weight;
meanD = spatial.blur(moment(muD))./weight;
varT = max(0,spatial.blur(moment(m2T))./weight-meanT.^2);
varD = max(0,spatial.blur(moment(m2D))./weight-meanD.^2);
denominator = sqrt(0.5*(varT+varD));
field = (meanT-meanD)./denominator;
support = spatial.weightField>=spatial.minimumWeight & ...
    isfinite(field) & denominator>1e-6;
field(~support) = NaN;
coverageAlpha = 0.55*spatial.supportAlpha;
coverageAlpha(~support) = 0;
threshold = 0.02;
valueAlpha = min(max((abs(field)-threshold)/ ...
    max(max(abs(opt.ClipRange))-threshold,eps),0),1);
activityAlpha = min(2.5*0.95.*valueAlpha.* ...
    spatial.supportAlpha,1);
activityAlpha(abs(field)<=threshold | ~support) = 0;
map = struct('field',field, ...
    'coverageAlpha',coverageAlpha, ...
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
xlim(ax,map.xLimits); ylim(ax,map.yLimits);
axis(ax,'off');
colormap(ax,interp1([0 0.5 1], ...
    [0.03 0.22 0.72;1 1 1;0.82 0 0.02], ...
    linspace(0,1,512),'linear'));
caxis(ax,opt.ClipRange);
end

function value = capitalize(value)
value(1) = upper(value(1));
end
