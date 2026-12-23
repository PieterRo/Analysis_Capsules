function OUT = Plot_CompBack100_IT_Attended_Object_Preference_Timecourses(varargin)
% Time courses for IT sites with significant attended-object preference.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'SmoothWindowMs',15);
parse(p,varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
preferenceFile = fullfile(metadataDir, ...
    'comp_back100_IT_attended_object_preference_300_500ms.mat');
selectionFile = fullfile(metadataDir, ...
    'comp_back100_visual_responsiveness_object_windows_N.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
assert(isfile(preferenceFile) && isfile(selectionFile) && ...
    isfile(trialFile) && isfile(sessionFile), ...
    'A required CompBack100 input is missing.');
P = load(preferenceFile,'OUT'); preference = P.OUT;
S = load(selectionFile,'OUT'); selection = S.OUT.siteTable;
C = load(sessionFile,'ALLMAT'); conditions = double(C.ALLMAT);
selected = preference.siteResults.preference=="monkey" | ...
    preference.siteResults.preference=="crocodile";
T = preference.siteResults(selected,:);
sites = double(T.site(:));
assert(~isempty(sites) && all(selection.site(sites)==sites) && ...
    all(isfinite(selection.muSpont(sites))) && ...
    all(isfinite(selection.sdSpont(sites)) & ...
    selection.sdSpont(sites)>0), ...
    'Invalid significant-site selection or normalization.');

m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
[nAllSites,nTrials,nTimes] = size(m,'ALLMUA');
assert(nAllSites==1024 && size(trialInfo,1)==nTrials && ...
    nTimes==numel(timeMs) && isequal(timeMs,-200:499) && ...
    isequal(size(conditions),[320 8]) && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=320) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Raw trial conditions do not match CompBack100 metadata.');
correct = trialInfo(:,9)==1;
trialsByStimulus = cell(320,1);
for stim = 1:320
    trialsByStimulus{stim} = find(correct & trialInfo(:,1)==stim);
end
quartets = double(preference.eligibleQuartets(:));
monkeyStimuli = double(preference.monkeyStimuli);
crocodileStimuli = double(preference.crocodileStimuli);
assert(~isempty(quartets) && isequal(size(monkeyStimuli), ...
    [numel(quartets) 2]) && ...
    isequal(size(crocodileStimuli),size(monkeyStimuli)), ...
    'Saved quartet stimulus indices are invalid.');
for k = 1:numel(quartets)
    stimuli = 4*(quartets(k)-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        isequal(sort([monkeyStimuli(k,:) ...
        crocodileStimuli(k,:)]),stimuli) && ...
        all(cellfun(@numel,trialsByStimulus(stimuli))>= ...
        preference.options.MinimumTrialsPerStimulus), ...
        'Quartet %d no longer passes the saved selection.',quartets(k));
end

monkeyBySite = nan(numel(sites),nTimes);
crocodileBySite = nan(numel(sites),nTimes);
late = timeMs>=300 & timeMs<500;
for i = 1:numel(sites)
    site = sites(i);
    siteData = double(squeeze(m.ALLMUA(site,:,:)));
    assert(isequal(size(siteData),[nTrials nTimes]), ...
        'Unexpected raw trace size for site %d.',site);
    monkeyByQuartet = nan(numel(quartets),nTimes);
    crocodileByQuartet = nan(numel(quartets),nTimes);
    for k = 1:numel(quartets)
        monkeyBackgrounds = nan(2,nTimes);
        crocodileBackgrounds = nan(2,nTimes);
        for b = 1:2
            monkeyBackgrounds(b,:) = mean( ...
                siteData(trialsByStimulus{monkeyStimuli(k,b)},:), ...
                1,'omitnan');
            crocodileBackgrounds(b,:) = mean( ...
                siteData(trialsByStimulus{crocodileStimuli(k,b)},:), ...
                1,'omitnan');
        end
        monkeyByQuartet(k,:) = mean(monkeyBackgrounds,1);
        crocodileByQuartet(k,:) = mean(crocodileBackgrounds,1);
    end
    mu = double(selection.muSpont(site));
    sigma = double(selection.sdSpont(site));
    monkeyBySite(i,:) = (mean(monkeyByQuartet,1)-mu)/sigma;
    crocodileBySite(i,:) = (mean(crocodileByQuartet,1)-mu)/sigma;
    observed = mean(monkeyBySite(i,late)- ...
        crocodileBySite(i,late));
    assert(abs(observed-double(T.monkeyMinusCrocodileSD(i)))<1e-6, ...
        'Site %d does not reproduce its saved late preference.',site);
end

smoothSamples = max(1,round(opt.SmoothWindowMs/median(diff(timeMs))));
if mod(smoothSamples,2)==0; smoothSamples = smoothSamples+1; end
monkeySmooth = movmean(monkeyBySite,smoothSamples,2);
crocodileSmooth = movmean(crocodileBySite,smoothSamples,2);
differenceSmooth = monkeySmooth-crocodileSmooth;
groups = ["monkey" "crocodile"];
summary = struct([]);
for g = 1:2
    rows = T.preference==groups(g);
    n = nnz(rows);
    summary(g).preference = groups(g);
    summary(g).sites = sites(rows);
    summary(g).nSites = n;
    if n==0
        summary(g).monkeyMean = nan(1,nTimes);
        summary(g).crocodileMean = nan(1,nTimes);
        summary(g).differenceMean = nan(1,nTimes);
        summary(g).monkeySEM = nan(1,nTimes);
        summary(g).crocodileSEM = nan(1,nTimes);
        summary(g).differenceSEM = nan(1,nTimes);
        summary(g).lateDifferenceSD = NaN;
        continue;
    end
    summary(g).monkeyMean = mean(monkeySmooth(rows,:),1);
    summary(g).crocodileMean = mean(crocodileSmooth(rows,:),1);
    summary(g).differenceMean = mean(differenceSmooth(rows,:),1);
    summary(g).monkeySEM = std(monkeySmooth(rows,:),0,1)/sqrt(n);
    summary(g).crocodileSEM = std(crocodileSmooth(rows,:),0,1)/sqrt(n);
    summary(g).differenceSEM = std(differenceSmooth(rows,:),0,1)/sqrt(n);
    summary(g).lateDifferenceSD = mean(summary(g).differenceMean(late));
end

h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1500 860]);
layout = tiledlayout(h,2,2,'Padding','compact','TileSpacing','compact');
monkeyColor = [0.80 0.22 0.18];
crocodileColor = [0.16 0.42 0.72];
for g = 1:2
    R = summary(g);
    ax = nexttile(layout,2*g-1);
    hold(ax,'on');
    if R.nSites>0
        drawBand(ax,timeMs,R.monkeyMean,R.monkeySEM,monkeyColor);
        drawBand(ax,timeMs,R.crocodileMean,R.crocodileSEM,crocodileColor);
        plot(ax,timeMs,R.monkeyMean,'Color',monkeyColor, ...
            'LineWidth',2,'DisplayName','Monkey attended');
        plot(ax,timeMs,R.crocodileMean,'Color',crocodileColor, ...
            'LineWidth',2,'DisplayName','Crocodile attended');
        legend(ax,'Location','northwest');
    end
    decorateAxis(ax,timeMs);
    ylabel(ax,'Response relative to spontaneous activity (SD)');
    title(ax,sprintf('%s-preferring IT sites | n=%d', ...
        upperFirst(R.preference),R.nSites));

    ax = nexttile(layout,2*g);
    hold(ax,'on');
    if R.nSites>0
        color = monkeyColor;
        if R.preference=="crocodile"; color = crocodileColor; end
        drawBand(ax,timeMs,R.differenceMean,R.differenceSEM,color);
        plot(ax,timeMs,R.differenceMean,'Color',color,'LineWidth',2);
    end
    decorateAxis(ax,timeMs);
    yline(ax,0,':','Color',[0.45 0.45 0.45], ...
        'HandleVisibility','off');
    ylabel(ax,'Monkey - crocodile attended (SD)');
    title(ax,sprintf('Difference | 300-499 ms mean %+.3f SD', ...
        R.lateDifferenceSD));
end
title(layout,{'CompBack100 IT attended-object preference | selected at 300-500 ms', ...
    sprintf('Equal quartet and jungle/city weighting; %g ms smoothing; SEM across sites', ...
    opt.SmoothWindowMs)});

OUT = struct();
OUT.description = ['CompBack100 attended-object time courses for IT ' ...
    'sites selected by the saved 300-500 ms paired sign-flip FDR test.'];
OUT.caveat = 'Attended object is always foreground.';
OUT.selectionCaveat = ['Late separation is expected because selection ' ...
    'used that window; earlier timing is descriptive.'];
OUT.timeMs = timeMs;
OUT.quartets = quartets;
OUT.sites = sites;
OUT.preference = T.preference;
OUT.monkeyBySite = monkeyBySite;
OUT.crocodileBySite = crocodileBySite;
OUT.summary = summary;
OUT.smoothWindowMs = opt.SmoothWindowMs;
OUT.sourcePreferenceFile = preferenceFile;
OUT.sourceTrialFile = trialFile;
figuresDir = fullfile(outputRoot,'figures');
if ~isfolder(figuresDir); mkdir(figuresDir); end
stem = 'comp_back100_IT_attended_object_preference_timecourses';
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r180');
save(OUT.resultFile,'OUT','-v7.3');
close(h);
fprintf('IT preference time courses: monkey %d, crocodile %d; %d quartets\n', ...
    summary(1).nSites,summary(2).nSites,numel(quartets));
end

function decorateAxis(ax,timeMs)
xline(ax,0,'--','Color',[0.35 0.35 0.35], ...
    'HandleVisibility','off');
xline(ax,300,':','Color',[0.55 0.55 0.55], ...
    'HandleVisibility','off');
xlim(ax,[min(timeMs) max(timeMs)]);
grid(ax,'on'); box(ax,'off');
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
