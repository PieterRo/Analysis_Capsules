function OUT = Decode_Nilson_CompHalf_IT_Attended_Halves(varargin)
% Decode the head and rear identities of the attended CompHalf animal in IT.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'CacheRoot',fullfile(repoRoot,'results','NilsonCompHalfITDecode'));
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
addParameter(p,'BootstrapSamples',3000);
addParameter(p,'RandomSeed',261004);
parse(p,varargin{:});
opt = p.Results;
assert(opt.BootstrapSamples>=100);

cacheFile = fullfile(char(opt.CacheRoot),'metadata', ...
    'nilson_comp_half_IT_95sites_trial_response_25ms.mat');
if ~isfile(cacheFile)
    Decode_Nilson_CompHalf_IT_Attended_Animal('OutputRoot',opt.CacheRoot);
end
C = load(cacheFile,'binned','savedSites','savedTrials','savedTime');
binned = C.binned;
sites = C.savedSites;
trials = C.savedTrials;
timeMs = C.savedTime(:).';
assert(numel(sites)==95 && size(binned,2)==95 && ...
    size(binned,1)==numel(trials) && size(binned,3)==numel(timeMs));
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
m = matfile(trialFile);
allInfo = double(m.ALLMAT);
info = allInfo(trials,:);
stimulus = info(:,1);
quartet = ceil(stimulus/4);
kind = info(:,9); % 0: intact, 1: chimera.
headClass = info(:,5);
swap = info(:,4)==1;
headClass(swap) = 3-headClass(swap);
rearClass = headClass;
rearClass(kind==1) = 3-headClass(kind==1);
labels = [headClass==2 rearClass==2]; % 2 is monkey-derived.
assert(all(info(:,10)==1) && all(ismember(kind,[0 1])) && ...
    isequal(accumarray([headClass rearClass],1,[2 2]), ...
    [921 796;791 922]) && numel(unique(quartet))==145);
for q = unique(quartet).'
    rows = quartet==q;
    assert(numel(unique(kind(rows)))==1 && ...
        isequal(unique(stimulus(rows)),(4*(q-1)+(1:4)).') && ...
        all(accumarray(stimulus(rows)-4*(q-1),1,[4 1])>=2));
end
assert(isequal(timeMs,-188:25:487));
late = timeMs>=300 & timeMs<500;
X = double(mean(binned(:,:,late),3));

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldByQuartet = zeros(149,1);
for t = 0:1
    q = unique(quartet(kind==t));
    q = q(randperm(numel(q)));
    foldByQuartet(q) = mod((0:numel(q)-1).',5)+1;
end
fold = foldByQuartet(quartet);
lateScore = nan(numel(trials),2);
timeScore = nan(numel(trials),numel(timeMs),2);
models = cell(2,5);
for target = 1:2
    for f = 1:5
        train = fold~=f;
        test = fold==f;
        models{target,f} = fitDecoder(X(train,:),labels(train,target), ...
            stimulus(train),kind(train));
        model = models{target,f};
        model.trainingQuartets = unique(quartet(train));
        models{target,f} = model;
        lateScore(test,target) = evaluate(model,X(test,:));
        for b = 1:numel(timeMs)
            timeScore(test,b,target) = evaluate(model, ...
                double(binned(test,:,b)));
        end
        fprintf('%s fold %d: ridge lambda %.3g; %d held-out quartets.\n', ...
            targetName(target),f,model.lambda, ...
            numel(unique(quartet(test))));
    end
end

qAccuracy = nan(149,2);
qTime = nan(149,numel(timeMs),2);
for q = unique(quartet).'
    for target = 1:2
        perStimulus = nan(4,1);
        perStimulusTime = nan(4,numel(timeMs));
        for j = 1:4
            rows = stimulus==4*(q-1)+j;
            perStimulus(j) = mean((lateScore(rows,target)>0)== ...
                labels(rows,target));
            perStimulusTime(j,:) = mean((timeScore(rows,:,target)>0)== ...
                labels(rows,target),1);
        end
        qAccuracy(q,target) = mean(perStimulus);
        qTime(q,:,target) = mean(perStimulusTime,1);
    end
end
qIntact = unique(quartet(kind==0));
qChimera = unique(quartet(kind==1));
groups = {qIntact,qChimera,[qIntact;qChimera]};
groupNames = ["intact";"chimera";"all animals"];
summary = table('Size',[6 6], ...
    'VariableTypes',{'string','string','double','double','double','double'}, ...
    'VariableNames',{'decoder','testSet','nQuartets','accuracy', ...
    'ciLow','ciHigh'});
timeRows = cell(6,1);
comparison = table('Size',[3 5], ...
    'VariableTypes',{'string','double','double','double','double'}, ...
    'VariableNames',{'testSet','frontMinusBack','ciLow','ciHigh', ...
    'nQuartets'});
for g = 1:3
    q = groups{g};
    for target = 1:2
        row = 2*(g-1)+target;
        values = qAccuracy(q,target);
        curves = qTime(q,:,target);
        boot = nan(opt.BootstrapSamples,1);
        bootTime = nan(opt.BootstrapSamples,numel(timeMs));
        for b = 1:opt.BootstrapSamples
            if g==3
                draw = [qIntact(randi(numel(qIntact),numel(qIntact),1)); ...
                    qChimera(randi(numel(qChimera),numel(qChimera),1))];
                boot(b) = mean([mean(qAccuracy(draw(1:numel(qIntact)),target)), ...
                    mean(qAccuracy(draw(numel(qIntact)+1:end),target))]);
                bootTime(b,:) = mean([mean(qTime(draw(1:numel(qIntact)),:,target),1); ...
                    mean(qTime(draw(numel(qIntact)+1:end),:,target),1)],1);
            else
                draw = randi(numel(q),numel(q),1);
                boot(b) = mean(values(draw));
                bootTime(b,:) = mean(curves(draw,:),1);
            end
        end
        ci = prctile(boot,[2.5 97.5]);
        ciTime = prctile(bootTime,[2.5 97.5],1);
        if g==3
            estimate = mean([mean(qAccuracy(qIntact,target)), ...
                mean(qAccuracy(qChimera,target))]);
            curveEstimate = mean([mean(qTime(qIntact,:,target),1); ...
                mean(qTime(qChimera,:,target),1)],1);
        else
            estimate = mean(values);
            curveEstimate = mean(curves,1);
        end
        summary(row,:) = {string(targetName(target)),groupNames(g), ...
            numel(q),estimate,ci(1),ci(2)};
        timeRows{row} = table(repmat(string(targetName(target)), ...
            numel(timeMs),1),repmat(groupNames(g),numel(timeMs),1), ...
            timeMs.',curveEstimate.',ciTime(1,:).',ciTime(2,:).', ...
            'VariableNames',{'decoder','testSet','timeMs', ...
            'accuracy','ciLow','ciHigh'});
    end
    delta = qAccuracy(q,1)-qAccuracy(q,2);
    bootDelta = nan(opt.BootstrapSamples,1);
    for b = 1:opt.BootstrapSamples
        if g==3
            d0 = qAccuracy(qIntact,1)-qAccuracy(qIntact,2);
            d1 = qAccuracy(qChimera,1)-qAccuracy(qChimera,2);
            bootDelta(b) = mean([mean(d0(randi(numel(d0),numel(d0),1))), ...
                mean(d1(randi(numel(d1),numel(d1),1)))]);
        else
            bootDelta(b) = mean(delta(randi(numel(delta),numel(delta),1)));
        end
    end
    ci = prctile(bootDelta,[2.5 97.5]);
    if g==3
        estimate = mean([mean(qAccuracy(qIntact,1)-qAccuracy(qIntact,2)), ...
            mean(qAccuracy(qChimera,1)-qAccuracy(qChimera,2))]);
    else
        estimate = mean(delta);
    end
    comparison(g,:) = {groupNames(g),estimate,ci(1),ci(2),numel(q)};
end
timeSummary = vertcat(timeRows{:});
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'nilson_comp_half_IT_attended_front_back_decode';
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
writetable(timeSummary,fullfile(metadataDir,[stem '_timecourse.csv']));
writetable(comparison,fullfile(metadataDir,[stem '_comparison.csv']));
plotAccuracy(summary,fullfile(figureDir,[stem '_accuracy.png']));
plotTime(timeSummary,fullfile(figureDir,[stem '_timecourse.png']));
cueLocation = analyzeCueLocation(cfg,kind,headClass,quartet,stimulus, ...
    labels,lateScore,timeScore,timeMs,opt.BootstrapSamples, ...
    metadataDir,figureDir);
OUT = struct('summary',summary,'timeSummary',timeSummary, ...
    'comparison',comparison,'cueLocation',cueLocation, ...
    'quartetAccuracy',qAccuracy, ...
    'quartetTime',qTime,'foldByQuartet',foldByQuartet, ...
    'models',{models},'sites',sites,'cacheFile',cacheFile, ...
    'options',opt,'caveat',['Both complementary animals appear in each ' ...
    'stimulus; the attended object changes with foreground order. ' ...
    'The 95-site visual-response selection used the full dataset.']);
save(fullfile(metadataDir,[stem '.mat']),'OUT','-v7.3');
disp(summary); disp(comparison);
end

function model = fitDecoder(X,y,stimulus,kind)
quartet = ceil(stimulus/4);
innerFold = zeros(149,1);
for t = 0:1
    q = unique(quartet(kind==t));
    q = q(randperm(numel(q)));
    innerFold(q) = mod((0:numel(q)-1).',3)+1;
end
fold = innerFold(quartet);
lambdaGrid = [0.001 0.01 0.1 1 10];
validation = nan(3,numel(lambdaGrid));
for f = 1:3
    train = fold~=f;
    test = fold==f;
    for k = 1:numel(lambdaGrid)
        candidate = trainRidge(X(train,:),y(train), ...
            stimulus(train),kind(train),lambdaGrid(k));
        predicted = evaluate(candidate,X(test,:))>0;
        testStimulus = unique(stimulus(test));
        perStimulus = nan(numel(testStimulus),1);
        for j = 1:numel(testStimulus)
            rows = test & stimulus==testStimulus(j);
            perStimulus(j) = mean(predicted(rows(test))==y(rows));
        end
        validation(f,k) = mean(perStimulus);
    end
end
score = mean(validation,1);
chosen = find(score==max(score),1,'last');
model = trainRidge(X,y,stimulus,kind,lambdaGrid(chosen));
model.validationAccuracy = score(chosen);
end

function model = trainRidge(X,y,stimulus,kind,lambda)
counts = accumarray(stimulus,1,[596 1]);
w = 1./counts(stimulus);
w(kind==0) = w(kind==0)/(2*sum(w(kind==0)));
w(kind==1) = w(kind==1)/(2*sum(w(kind==1)));
center = sum(X.*w,1);
scale = sqrt(sum(((X-center).^2).*w,1));
scale(scale<1e-8) = 1;
Z = (X-center)./scale;
signedLabel = 2*double(y)-1;
intercept = sum(signedLabel.*w);
weightedZ = Z.*sqrt(w);
weightedY = (signedLabel-intercept).*sqrt(w);
beta = (weightedZ.'*weightedZ+lambda*eye(size(Z,2))) \ ...
    (weightedZ.'*weightedY);
model = struct('center',center,'scale',scale, ...
    'beta',beta,'intercept',intercept,'lambda',lambda);
end

function score = evaluate(model,X)
score = ((X-model.center)./model.scale)*model.beta+model.intercept;
end

function result = analyzeCueLocation(cfg,kind,foreground,quartet, ...
        stimulus,labels,lateScore,timeScore,timeMs,nBoot,metadataDir,figureDir)
P = load(fullfile(cfg.resultsRoot,'CompHalf','metadata', ...
    'comp_half_four_animal_stimulus_occupancy.mat'),'OUT');
cueIndex = P.OUT.cueIndex;
assert(isequal(size(cueIndex),[149 2]));
% Each row gives the canonical cue nearest the anatomical head.
headCue = [2 1;1 2]; % Crocodile/monkey; cronkey/moncodile.
atHead = cueIndex(sub2ind(size(cueIndex),quartet,foreground)) == ...
    headCue(sub2ind(size(headCue),kind+1,foreground));
animal = 2*kind+foreground;
names = ["Crocodile" "Monkey" "Cronkey" "Moncodile"];
decoderNames = ["Front half" "Back half"];
locationNames = ["Other end" "At cue"];
correct = (lateScore>0)==labels;
correctTime = (timeScore>0)==reshape(labels,size(labels,1),1,2);
qAccuracy = nan(149,2,4,2);
qTime = nan(149,2,4,2,numel(timeMs));
rows = cell(16,1);
for d = 1:2
    relevantAtCue = atHead;
    if d==2; relevantAtCue = ~atHead; end
    for a = 1:4
        for location = 1:2
            selected = animal==a & relevantAtCue==(location==2);
            q = unique(quartet(selected));
            for j = 1:numel(q)
                ids = unique(stimulus(selected & quartet==q(j)));
                assert(numel(ids)==2, ...
                    'Cue and background assignment changed in quartet %d.',q(j));
                stimAccuracy = nan(2,1);
                stimTime = nan(2,numel(timeMs));
                for s = 1:2
                    trials = stimulus==ids(s);
                    stimAccuracy(s) = mean(correct(trials,d));
                    stimTime(s,:) = mean(correctTime(trials,:,d),1);
                end
                qAccuracy(q(j),d,a,location) = mean(stimAccuracy);
                qTime(q(j),d,a,location,:) = mean(stimTime,1);
            end
            values = qAccuracy(q,d,a,location);
            boot = nan(nBoot,1);
            for b = 1:nBoot
                boot(b) = mean(values(randi(numel(q),numel(q),1)));
            end
            ci = prctile(boot,[2.5 97.5]);
            row = (d-1)*8+(a-1)*2+location;
            rows{row} = table(decoderNames(d),names(a), ...
                locationNames(location),numel(q),mean(values),ci(1),ci(2), ...
                'VariableNames',{'decoder','animal','halfLocation', ...
                'nQuartets','accuracy','ciLow','ciHigh'});
        end
    end
end
summary = vertcat(rows{:});
comparison = table('Size',[4 6], ...
    'VariableTypes',{'string','string','double','double','double','double'}, ...
    'VariableNames',{'decoder','pairType','atCueMinusOther', ...
    'ciLow','ciHigh','nQuartets'});
timeRows = cell(8,1);
for d = 1:2
    for type = 1:2
        animals = (2*type-1):(2*type);
        values = cell(2,2);
        curves = cell(2,2);
        for j = 1:2
            for location = 1:2
                a = animals(j);
                q = find(isfinite(qAccuracy(:,d,a,location)));
                values{j,location} = qAccuracy(q,d,a,location);
                curves{j,location} = reshape( ...
                    qTime(q,d,a,location,:),numel(q),numel(timeMs));
            end
        end
        bootDifference = nan(nBoot,1);
        bootTime = nan(nBoot,2,numel(timeMs));
        for b = 1:nBoot
            bootValue = zeros(2,2);
            bootCurve = zeros(2,2,numel(timeMs));
            for j = 1:2
                for location = 1:2
                    n = numel(values{j,location});
                    draw = randi(n,n,1);
                    bootValue(j,location) = mean(values{j,location}(draw));
                    bootCurve(j,location,:) = ...
                        mean(curves{j,location}(draw,:),1);
                end
            end
            bootDifference(b) = mean(bootValue(:,2))- ...
                mean(bootValue(:,1));
            bootTime(b,:,:) = mean(bootCurve,1);
        end
        difference = mean([mean(values{1,2}) mean(values{2,2})])- ...
            mean([mean(values{1,1}) mean(values{2,1})]);
        ci = prctile(bootDifference,[2.5 97.5]);
        typeName = "Intact";
        if type==2; typeName = "Chimera"; end
        comparison(2*(d-1)+type,:) = {decoderNames(d),typeName, ...
            difference,ci(1),ci(2), ...
            numel(unique(quartet(kind==type-1)))};
        for location = 1:2
            curve = (mean(curves{1,location},1)+ ...
                mean(curves{2,location},1))/2;
            bootCurve = reshape(bootTime(:,location,:),nBoot,numel(timeMs));
            ciTime = prctile(bootCurve,[2.5 97.5],1);
            row = (d-1)*4+(type-1)*2+location;
            timeRows{row} = table( ...
                repmat(decoderNames(d),numel(timeMs),1), ...
                repmat(typeName,numel(timeMs),1), ...
                repmat(locationNames(location),numel(timeMs),1), ...
                timeMs(:),curve(:),ciTime(1,:).',ciTime(2,:).', ...
                'VariableNames',{'decoder','pairType','halfLocation', ...
                'timeMs','accuracy','ciLow','ciHigh'});
        end
    end
end
timeSummary = vertcat(timeRows{:});
stem = 'nilson_comp_half_IT_attended_front_back_by_cue';
writetable(summary,fullfile(metadataDir,[stem '_summary.csv']));
writetable(comparison,fullfile(metadataDir,[stem '_comparison.csv']));
writetable(timeSummary,fullfile(metadataDir,[stem '_timecourse.csv']));
plotCueAccuracy(summary,figureDir,stem);
plotCueTime(timeSummary,figureDir,stem);
result = struct('summary',summary,'comparison',comparison, ...
    'timeSummary',timeSummary,'quartetAccuracy',qAccuracy, ...
    'quartetTime',qTime,'headCueNumber',headCue, ...
    'note',['Same full-population decoder weights and held-out folds; ' ...
    'cue split is by the attended anatomical half, not IT RF location.']);
disp(summary); disp(comparison);
end

function plotCueAccuracy(S,figureDir,stem)
h = figure('Color','w','Visible','off','Position',[60 60 1220 580]);
layout = tiledlayout(h,1,2,'Padding','compact','TileSpacing','compact');
colors = [0.18 0.49 0.70;0.84 0.42 0.25];
types = ["Intact" "Chimera"];
for type = 1:2
    ax = nexttile(layout,type); hold(ax,'on');
    animals = (2*type-1):(2*type);
    names = ["Crocodile" "Monkey" "Cronkey" "Moncodile"];
    for a = 1:2
        for d = 1:2
            for location = 1:2
                decoder = "Front half";
                if d==2; decoder = "Back half"; end
                place = "Other end";
                if location==2; place = "At cue"; end
                row = S.animal==names(animals(a)) & ...
                    S.decoder==decoder & S.halfLocation==place;
                x = 3*(d-1)+a+0.28*(location-1);
                bar(ax,x,S.accuracy(row),0.24, ...
                    'FaceColor',colors(location,:));
                errorbar(ax,x,S.accuracy(row), ...
                    S.accuracy(row)-S.ciLow(row), ...
                    S.ciHigh(row)-S.accuracy(row),'k.', ...
                    'CapSize',6,'LineWidth',1);
            end
        end
    end
    yline(ax,0.5,':','Chance'); ylim(ax,[0 1]);
    xticks(ax,[1.14 2.14 4.14 5.14]);
    xticklabels(ax,{char(names(animals(1))+" front"), ...
        char(names(animals(2))+" front"), ...
        char(names(animals(1))+" back"), ...
        char(names(animals(2))+" back")});
    xtickangle(ax,20);
    ylabel(ax,'Held-out quartet-balanced accuracy');
    title(ax,types(type)); grid(ax,'on'); box(ax,'off');
end
title(layout,{'Nilson CompHalf IT | Anatomical half at cue or other end', ...
    'Blue: other end; orange: at cue; 95% quartet bootstrap'});
print(h,fullfile(figureDir,[stem '_accuracy.png']),'-dpng','-r200');
close(h);
end

function plotCueTime(T,figureDir,stem)
h = figure('Color','w','Visible','off','Position',[60 60 1320 970]);
layout = tiledlayout(h,2,2,'Padding','compact','TileSpacing','compact');
colors = [0.18 0.49 0.70;0.84 0.42 0.25];
decoderNames = ["Front half" "Back half"];
types = ["Intact" "Chimera"];
locations = ["Other end" "At cue"];
for d = 1:2
    for type = 1:2
        ax = nexttile(layout,2*(d-1)+type); hold(ax,'on');
        for location = 1:2
            rows = T.decoder==decoderNames(d) & ...
                T.pairType==types(type) & ...
                T.halfLocation==locations(location);
            fill(ax,[T.timeMs(rows);flipud(T.timeMs(rows))], ...
                [T.ciLow(rows);flipud(T.ciHigh(rows))], ...
                colors(location,:),'FaceAlpha',0.15, ...
                'EdgeColor','none','HandleVisibility','off');
            plot(ax,T.timeMs(rows),T.accuracy(rows), ...
                'Color',colors(location,:),'LineWidth',2.3, ...
                'DisplayName',locations(location));
        end
        yline(ax,0.5,':','HandleVisibility','off');
        xline(ax,0,':','HandleVisibility','off');
        xlim(ax,[-200 500]); ylim(ax,[0 1]);
        title(ax,decoderNames(d)+" | "+types(type));
        xlabel(ax,'Time from stimulus onset (ms)');
        ylabel(ax,'Held-out accuracy');
        legend(ax,'Location','northwest'); grid(ax,'on'); box(ax,'off');
    end
end
title(layout,{'Nilson CompHalf IT | Anatomical half at cue or other end', ...
    'Same full-population weights; identities balanced; 25 ms bins'});
print(h,fullfile(figureDir,[stem '_timecourse.png']), ...
    '-dpng','-r200'); close(h);
end

function name = targetName(target)
name = 'Front half';
if target==2; name = 'Back half'; end
end

function plotAccuracy(S,file)
h = figure('Color','w','Visible','off','Position',[60 60 1050 590]);
ax = axes(h);
values = reshape(S.accuracy,2,3).';
lo = reshape(S.ciLow,2,3).';
hi = reshape(S.ciHigh,2,3).';
b = bar(ax,values,'grouped');
b(1).FaceColor = [0.18 0.49 0.70];
b(2).FaceColor = [0.84 0.42 0.25];
hold(ax,'on');
for j = 1:2
    errorbar(ax,b(j).XEndPoints,values(:,j), ...
        values(:,j)-lo(:,j),hi(:,j)-values(:,j),'k.', ...
        'LineWidth',1.2,'CapSize',8);
end
yline(ax,0.5,':','Chance');
ylim(ax,[0 1]); xticks(ax,1:3);
xticklabels(ax,{'Intact','Chimera','All animals'});
ylabel(ax,'Quartet-balanced accuracy');
title(ax,{'Nilson CompHalf | IT attended-animal halves', ...
    '95 sites; 300-500 ms; held-out quartets; 95% quartet bootstrap'});
legend(ax,{'Front half','Back half'},'Location','northwest');
grid(ax,'on'); box(ax,'off');
print(h,file,'-dpng','-r200'); close(h);
end

function plotTime(T,file)
h = figure('Color','w','Visible','off','Position',[60 60 1250 590]);
layout = tiledlayout(h,1,2,'Padding','compact','TileSpacing','compact');
groups = ["all animals" "chimera"];
colors = [0.18 0.49 0.70;0.84 0.42 0.25];
for panel = 1:2
    ax = nexttile(layout,panel);
    hold(ax,'on');
    for target = 1:2
        rows = T.testSet==groups(panel) & ...
            T.decoder==string(targetName(target));
        fill(ax,[T.timeMs(rows);flipud(T.timeMs(rows))], ...
            [T.ciLow(rows);flipud(T.ciHigh(rows))],colors(target,:), ...
            'FaceAlpha',0.14,'EdgeColor','none', ...
            'HandleVisibility','off');
        plot(ax,T.timeMs(rows),T.accuracy(rows), ...
            'Color',colors(target,:),'LineWidth',2.4, ...
            'DisplayName',targetName(target));
    end
    yline(ax,0.5,':','HandleVisibility','off');
    xline(ax,0,':','HandleVisibility','off');
    xlim(ax,[-200 500]); ylim(ax,[0 1]);
    xlabel(ax,'Time from stimulus onset (ms)');
    ylabel(ax,'Quartet-balanced accuracy');
    title(ax,groups(panel));
    legend(ax,'Location','northwest'); grid(ax,'on'); box(ax,'off');
end
title(layout,{'Nilson CompHalf | IT front vs back half', ...
    'Fixed 300-500 ms weights applied to 25 ms bins'});
print(h,file,'-dpng','-r200'); close(h);
end
