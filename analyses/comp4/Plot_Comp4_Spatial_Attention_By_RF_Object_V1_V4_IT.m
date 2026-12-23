function OUT = Plot_Comp4_Spatial_Attention_By_RF_Object_V1_V4_IT(varargin)
%PLOT_COMP4_SPATIAL_ATTENTION_BY_RF_OBJECT_V1_V4_IT Compare three areas.
% Uses the saved site-level, color-balanced quartet time courses from
% Plot_Comp4_Attention_Timecourses('SplitRFObject',true).

p = inputParser;
p.addParameter('SourceFile','',@(x) ischar(x) || isstring(x));
p.addParameter('OutputDir','',@(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs',true,@(x) islogical(x) && isscalar(x));
p.addParameter('Visible',false,@(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
sourceFile = char(opt.SourceFile);
if isempty(sourceFile)
    sourceFile = fullfile(cfg.resultsRoot,'Comp4','metadata', ...
        'comp4_attention_timecourses_significant_V1_V4_IT_by_rf_object.mat');
end
assert(isfile(sourceFile),'Missing Comp4 RF-object time courses: %s', ...
    sourceFile);
S = load(sourceFile,'resultToSave');
source = S.resultToSave;
areaNames = ["V1" "V4" "IT"];
rfObjects = ["monkey" "crocodile"];
timeMs = double(source.timeMs(:).');
baseline = timeMs>=-150 & timeMs<=-1;
late = timeMs>=300 & timeMs<=500;
assert(numel(source.area)==6 && any(baseline) && any(late), ...
    'Unexpected saved RF-object time-course structure.');
sampleMs = median(diff(timeMs));
smoothSamples = max(1,round(source.smoothWindowMs/sampleMs));
if mod(smoothSamples,2)==0
    smoothSamples = smoothSamples+1;
end

meanTrace = nan(3,2,numel(timeMs));
semTrace = nan(3,2,numel(timeMs));
siteCount = zeros(3,2);
quartetCount = zeros(3,2);
for area = 1:3
    for object = 1:2
        R = source.area((area-1)*2+object);
        assert(R.area==areaNames(area) && ...
            R.rfObject==rfObjects(object) && ...
            size(R.targetBySite,2)==numel(timeMs) && ...
            isequal(size(R.targetBySite),size(R.distractorBySite)), ...
            'Unexpected source time courses for %s RF on %s.', ...
            areaNames(area),rfObjects(object));
        difference = double(R.targetBySite-R.distractorBySite);
        difference = difference-mean(difference(:,baseline),2);
        difference = movmean(difference,smoothSamples,2);
        nSites = size(difference,1);
        assert(nSites==numel(R.sites) && all(isfinite(difference(:))), ...
            'Incomplete site-level data for %s RF on %s.', ...
            areaNames(area),rfObjects(object));
        meanTrace(area,object,:) = mean(difference,1);
        semTrace(area,object,:) = std(difference,0,1)/sqrt(nSites);
        siteCount(area,object) = nSites;
        quartetCount(area,object) = sum(R.nQuartets);
    end
    assert(siteCount(area,1)==siteCount(area,2) && ...
        isequal(source.area((area-1)*2+1).sites, ...
        source.area((area-1)*2+2).sites), ...
        '%s RF-object traces do not use the same sites.', ...
        areaNames(area));
end

lower = meanTrace-semTrace;
upper = meanTrace+semTrace;
yLimits = [min(lower(:)) max(upper(:))];
padding = 0.04*(yLimits(2)-yLimits(1));
yLimits = yLimits+[-padding padding];

visibleState = 'off';
if opt.Visible
    visibleState = 'on';
end
fig = figure('Color','w','Visible',visibleState, ...
    'Position',[65 100 1650 590], ...
    'Name','Comp4 spatial attention by RF object in V1, V4, IT');
layout = tiledlayout(fig,1,3,'Padding','compact', ...
    'TileSpacing','compact');
colors = [0.80 0.22 0.18;0.16 0.42 0.72];
for area = 1:3
    ax = nexttile(layout,area);
    hold(ax,'on');
    for object = 1:2
        center = reshape(meanTrace(area,object,:),1,[]);
        sem = reshape(semTrace(area,object,:),1,[]);
        fill(ax,[timeMs fliplr(timeMs)], ...
            [center-sem fliplr(center+sem)],colors(object,:), ...
            'FaceAlpha',0.15,'EdgeColor','none', ...
            'HandleVisibility','off');
        plot(ax,timeMs,center,'Color',colors(object,:), ...
            'LineWidth',2,'DisplayName',sprintf('RF on %s', ...
            rfObjects(object)));
    end
    xline(ax,0,'--','Color',[0.35 0.35 0.35], ...
        'HandleVisibility','off');
    xline(ax,300,':','Color',[0.55 0.55 0.55], ...
        'HandleVisibility','off');
    yline(ax,0,':','Color',[0.55 0.55 0.55], ...
        'HandleVisibility','off');
    xlim(ax,[min(timeMs) max(timeMs)]);
    ylim(ax,yLimits);
    grid(ax,'on');
    box(ax,'off');
    xlabel(ax,'Time from stimulus onset (ms)');
    if area==1
        ylabel(ax,'RF object attended - unattended (SD)');
        legend(ax,'Location','northwest');
    end
    title(ax,sprintf('%s | %d sites | %d monkey, %d crocodile quartets', ...
        areaNames(area),siteCount(area,1), ...
        quartetCount(area,1),quartetCount(area,2)));
end
title(layout,{['Comp4 spatial attention by RF object ' ...
    '| 300-500 ms attention-significant sites'], ...
    sprintf(['Correct-trial, color-balanced quartet means; ' ...
    '%g ms smoothing; SEM across sites'],source.smoothWindowMs)});

OUT = struct();
OUT.description = ['Site-equal RF-object attended-minus-unattended ' ...
    'time courses for the same attention-significant sites within ' ...
    'each area. Different quartets contribute to the two RF curves.'];
OUT.selectionCaveat = ['Sites were selected by uncorrected p<0.05 ' ...
    'in the 300-500 ms spatial attention test. Late separation is ' ...
    'expected from this selection.'];
OUT.conditionCaveat = 'Attended object is always foreground.';
OUT.areaNames = areaNames;
OUT.rfObjects = rfObjects;
OUT.timeMs = timeMs;
OUT.meanTrace = meanTrace;
OUT.semTrace = semTrace;
OUT.siteCount = siteCount;
OUT.quartetCount = quartetCount;
OUT.smoothWindowMs = source.smoothWindowMs;
OUT.baselineWindowMs = [-150 -1];
OUT.sourceFile = sourceFile;
OUT.lateMean = mean(meanTrace(:,:,late),3);
if opt.SaveOutputs
    outputDir = char(opt.OutputDir);
    if isempty(outputDir)
        outputDir = fullfile(cfg.resultsRoot,'Comp4','figures');
    end
    if ~exist(outputDir,'dir')
        mkdir(outputDir);
    end
    stem = fullfile(outputDir, ...
        'comp4_spatial_attention_by_rf_object_V1_V4_IT');
    save([stem '.mat'],'OUT','-v7.3');
    print(fig,[stem '.png'],'-dpng','-r180');
    savefig(fig,[stem '.fig']);
    fprintf('Saved three-area RF-object time courses: %s\n',stem);
end
if ~opt.Visible
    close(fig);
end
end
