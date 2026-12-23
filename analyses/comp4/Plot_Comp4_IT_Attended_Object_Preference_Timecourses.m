function OUT = Plot_Comp4_IT_Attended_Object_Preference_Timecourses(varargin)
%PLOT_COMP4_IT_ATTENDED_OBJECT_PREFERENCE_TIMECOURSES Plot both IT preference groups.
% Sites are selected by the existing 300-500 ms quartet-level FDR test.

p = inputParser;
p.addParameter('PreferenceFile','',@(x) ischar(x) || isstring(x));
p.addParameter('OutputDir','',@(x) ischar(x) || isstring(x));
p.addParameter('SmoothWindowMs',15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x>=0);
p.addParameter('SaveOutputs',true,@(x) islogical(x) && isscalar(x));
p.addParameter('Visible',false,@(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
metadataDir = fullfile(cfg.resultsRoot,'Comp4','metadata');
preferenceFile = char(opt.PreferenceFile);
if isempty(preferenceFile)
    preferenceFile = fullfile(cfg.resultsRoot,'Comp4','attention', ...
        'comp4_IT_attended_object_preference_300_500ms_plus_noRF.mat');
end
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
rfFile = fullfile(metadataDir,'comp4_rf_metadata_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
assert(isfile(preferenceFile) && isfile(trialFile) && ...
    isfile(rfFile) && isfile(selectionFile), ...
    'One or more required Comp4 files are missing.');
PreferenceData = load(preferenceFile,'OUT');
Preference = PreferenceData.OUT;
RFData = load(rfFile,'OUT');
Tall = RFData.OUT.Tall_Comp4;
SelectionData = load(selectionFile,'resultToSave');
selection = SelectionData.resultToSave.siteTable;
assert(numel(Tall)==320 && numel(Preference.quartet)>0, ...
    'Unexpected Comp4 stimulus or quartet metadata.');

selected = Preference.siteResults.preference=="monkey" | ...
    Preference.siteResults.preference=="crocodile";
T = Preference.siteResults(selected,:);
assert(any(T.preference=="monkey") && ...
    any(T.preference=="crocodile"), ...
    'Both IT preference groups must contain at least one site.');
sites = double(T.site);
assert(all(selection.site(sites)==sites) && ...
    all(isfinite(selection.muSpont(sites))) && ...
    all(isfinite(selection.sdSpont(sites)) & ...
    selection.sdSpont(sites)>0), ...
    'Invalid site normalization metadata.');

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && size(ALLMAT,1)==nTrials && ...
    numel(timeMs)==nTimes && size(ALLMAT,2)>=9, ...
    'Raw Comp4 trial dimensions do not match the metadata.');
stimulus = ALLMAT(:,1);
correct = ALLMAT(:,9)==1;
trialsByStimulus = cell(320,1);
for stim = 1:320
    trialsByStimulus{stim} = find(correct & stimulus==stim);
end
quartets = double(Preference.quartet(:));
for index = 1:numel(quartets)
    stimuli = 4*(quartets(index)-1)+(1:4);
    assert(all(cellfun(@numel,trialsByStimulus(stimuli))>= ...
        Preference.options.MinimumTrialsPerStimulus), ...
        'Quartet %d no longer passes the original trial criterion.', ...
        quartets(index));
end

monkeyBySite = nan(numel(sites),nTimes);
crocodileBySite = nan(numel(sites),nTimes);
late = timeMs>=300 & timeMs<=500;
for siteIndex = 1:numel(sites)
    site = sites(siteIndex);
    siteData = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(siteData),[nTrials nTimes]), ...
        'Unexpected raw time-course shape for site %d.',site);
    monkeyByQuartet = nan(numel(quartets),nTimes);
    crocodileByQuartet = nan(numel(quartets),nTimes);
    for index = 1:numel(quartets)
        stimuli = 4*(quartets(index)-1)+(1:4);
        attended = string({Tall(stimuli).attendedObject});
        monkeyStimuli = stimuli(attended=="monkey");
        crocodileStimuli = stimuli(attended=="crocodile");
        assert(numel(monkeyStimuli)==2 && ...
            numel(crocodileStimuli)==2, ...
            'Quartet %d is not object balanced.',quartets(index));
        monkeyByQuartet(index,:) = pairedConditionMean( ...
            siteData,trialsByStimulus,monkeyStimuli);
        crocodileByQuartet(index,:) = pairedConditionMean( ...
            siteData,trialsByStimulus,crocodileStimuli);
    end
    mu = double(selection.muSpont(site));
    sigma = double(selection.sdSpont(site));
    monkeyBySite(siteIndex,:) = (mean(monkeyByQuartet,1)-mu)/sigma;
    crocodileBySite(siteIndex,:) = ...
        (mean(crocodileByQuartet,1)-mu)/sigma;
    observed = mean(monkeyBySite(siteIndex,late)- ...
        crocodileBySite(siteIndex,late));
    expected = double(T.monkeyMinusCrocodileSD(siteIndex));
    assert(abs(observed-expected)<1e-6, ...
        'Site %d late time course does not reproduce preference result.', ...
        site);
    fprintf('Comp4 IT object-preference time course: site %d/%d\n', ...
        siteIndex,numel(sites));
end

sampleMs = median(diff(timeMs));
smoothSamples = max(1,round(opt.SmoothWindowMs/sampleMs));
if mod(smoothSamples,2)==0
    smoothSamples = smoothSamples+1;
end
monkeySmooth = movmean(monkeyBySite,smoothSamples,2);
crocodileSmooth = movmean(crocodileBySite,smoothSamples,2);
differenceSmooth = monkeySmooth-crocodileSmooth;
groups = ["monkey" "crocodile"];
summary = struct([]);
for index = 1:2
    rows = T.preference==groups(index);
    summary(index).preference = groups(index);
    summary(index).sites = sites(rows);
    summary(index).nSites = nnz(rows);
    summary(index).monkeyMean = mean(monkeySmooth(rows,:),1);
    summary(index).crocodileMean = mean(crocodileSmooth(rows,:),1);
    summary(index).differenceMean = mean(differenceSmooth(rows,:),1);
    summary(index).monkeySEM = std(monkeySmooth(rows,:),0,1)/sqrt(nnz(rows));
    summary(index).crocodileSEM = ...
        std(crocodileSmooth(rows,:),0,1)/sqrt(nnz(rows));
    summary(index).differenceSEM = ...
        std(differenceSmooth(rows,:),0,1)/sqrt(nnz(rows));
    summary(index).lateDifferenceSD = ...
        mean(summary(index).differenceMean(late));
end

visibleState = 'off';
if opt.Visible
    visibleState = 'on';
end
fig = figure('Color','w','Visible',visibleState, ...
    'Position',[80 80 1500 860], ...
    'Name','Comp4 IT monkey and crocodile preference time courses');
layout = tiledlayout(fig,2,2,'Padding','compact', ...
    'TileSpacing','compact');
monkeyColor = [0.80 0.22 0.18];
crocodileColor = [0.16 0.42 0.72];
for index = 1:2
    R = summary(index);
    ax = nexttile(layout,2*index-1);
    hold(ax,'on');
    drawBand(ax,timeMs,R.monkeyMean,R.monkeySEM,monkeyColor);
    drawBand(ax,timeMs,R.crocodileMean,R.crocodileSEM,crocodileColor);
    plot(ax,timeMs,R.monkeyMean,'Color',monkeyColor,'LineWidth',2, ...
        'DisplayName','Monkey attended');
    plot(ax,timeMs,R.crocodileMean,'Color',crocodileColor, ...
        'LineWidth',2,'DisplayName','Crocodile attended');
    decorateAxis(ax,timeMs);
    ylabel(ax,'Response relative to spontaneous activity (SD)');
    title(ax,sprintf('%s-preferring IT sites | n=%d', ...
        upperFirst(R.preference),R.nSites));
    legend(ax,'Location','northwest');

    ax = nexttile(layout,2*index);
    hold(ax,'on');
    color = monkeyColor;
    if R.preference=="crocodile"
        color = crocodileColor;
    end
    drawBand(ax,timeMs,R.differenceMean,R.differenceSEM,color);
    plot(ax,timeMs,R.differenceMean,'Color',color,'LineWidth',2);
    decorateAxis(ax,timeMs);
    yline(ax,0,':','Color',[0.45 0.45 0.45], ...
        'HandleVisibility','off');
    ylabel(ax,'Monkey - crocodile attended (SD)');
    title(ax,sprintf('Difference | 300-499 ms mean %+.3f SD', ...
        R.lateDifferenceSD));
end
title(layout,{['Comp4 IT attended-object preference | ' ...
    'sites selected at 300-500 ms'], ...
    sprintf(['Equal color and quartet weighting; %g ms smoothing; ' ...
    'SEM across sites'],opt.SmoothWindowMs)});

OUT = struct();
OUT.description = ['Time courses of monkey-attended and crocodile-' ...
    'attended responses in IT sites selected by the prior 300-500 ms ' ...
    'paired-quartet FDR preference test.'];
OUT.conditionCaveat = 'Attended object is always foreground.';
OUT.selectionCaveat = ['Late separation is expected because site ' ...
    'selection used the 300-500 ms effect. Earlier timing is descriptive.'];
OUT.timeMs = timeMs;
OUT.quartet = quartets;
OUT.sites = sites;
OUT.preference = T.preference;
OUT.monkeyBySite = monkeyBySite;
OUT.crocodileBySite = crocodileBySite;
OUT.summary = summary;
OUT.smoothWindowMs = opt.SmoothWindowMs;
OUT.sourcePreferenceFile = preferenceFile;
OUT.sourceTrialFile = trialFile;
if opt.SaveOutputs
    outputDir = char(opt.OutputDir);
    if isempty(outputDir)
        outputDir = fullfile(cfg.resultsRoot,'Comp4','attention');
    end
    if ~exist(outputDir,'dir')
        mkdir(outputDir);
    end
    stem = fullfile(outputDir, ...
        'comp4_IT_attended_object_preference_timecourses');
    save([stem '.mat'],'OUT','-v7.3');
    print(fig,[stem '.png'],'-dpng','-r180');
    savefig(fig,[stem '.fig']);
    fprintf('Saved IT preference time courses: %s\n',stem);
end
if ~opt.Visible
    close(fig);
end
end

function trace = pairedConditionMean(siteData,trialsByStimulus,stimuli)
trace = zeros(1,size(siteData,2));
for index = 1:2
    trace = trace+mean(siteData(trialsByStimulus{stimuli(index)},:), ...
        1,'omitnan')/2;
end
end

function decorateAxis(ax,timeMs)
xline(ax,0,'--','Color',[0.35 0.35 0.35], ...
    'HandleVisibility','off');
xline(ax,300,':','Color',[0.55 0.55 0.55], ...
    'HandleVisibility','off');
xlim(ax,[min(timeMs) max(timeMs)]);
grid(ax,'on');
box(ax,'off');
xlabel(ax,'Time from stimulus onset (ms)');
end

function drawBand(ax,x,center,sem,color)
fill(ax,[x fliplr(x)], ...
    [center-sem fliplr(center+sem)],color, ...
    'FaceAlpha',0.15,'EdgeColor','none', ...
    'HandleVisibility','off');
end

function label = upperFirst(value)
label = char(value);
label(1) = upper(label(1));
end
