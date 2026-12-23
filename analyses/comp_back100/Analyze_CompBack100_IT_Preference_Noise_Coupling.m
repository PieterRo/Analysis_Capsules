function OUT = Analyze_CompBack100_IT_Preference_Noise_Coupling(varargin)
% Compare V1/V4-to-IT noise coupling when the RF animal matches IT preference.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'MinimumTrialsPerStimulus',2);
addParameter(p,'MinimumQuartetsPerCell',3);
addParameter(p,'MinimumTrialsPerCell',20);
addParameter(p,'BootstrapSamples',2000);
addParameter(p,'RandomSeed',241002);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
prefFile = fullfile(cfg.resultsRoot,'CompBack100','metadata', ...
    'comp_back100_IT_attended_object_preference_300_500ms_sites.csv');
selectionFile = fullfile(cfg.resultsRoot,'CompBack100','metadata', ...
    'comp_back100_visual_responsiveness_object_windows_N.mat');
rfFile = fullfile(cfg.resultsRoot,'CompBack100','metadata', ...
    'comp_back100_rf_visible_object_N.mat');
assert(isfile(trialFile) && isfile(prefFile) && isfile(selectionFile) && ...
    isfile(rfFile),'A required CompBack100 input is missing.');
P = readtable(prefFile);
S = load(selectionFile,'OUT'); S = S.OUT.siteTable;
F = load(rfFile,'OUT'); F = F.OUT;
assert(isequal(double(S.site(:)),(1:1024).') && ...
    isequal(size(F.onMonkey),[1024 80]) && ...
    isequal(size(F.onCrocodile),[1024 80]), ...
    'The site table or RF labels changed.');
itRows = ismember(string(P.preference),["monkey" "crocodile"]);
itSites = double(P.site(itRows));
itPreference = string(P.preference(itRows));
assert(numel(itSites)==20 && nnz(itPreference=="monkey")==16 && ...
    nnz(itPreference=="crocodile")==4, ...
    'IT preference selection differs from the reviewed result.');
lowerSites = double(S.site(ismember(S.area,["V1" "V4"]) & ...
    isfinite(S.maxFour) & S.maxFour>0.7 & F.inBounds));
sites = [lowerSites;itSites];
assert(numel(unique(sites))==numel(sites),'Selected site lists overlap.');

m = matfile(trialFile);
info = double(m.ALLMAT);
tb = double(m.tb(1,:));
[nChannels,nAllTrials,nTimes] = size(m,'ALLMUA');
assert(nChannels==1024 && size(info,1)==nAllTrials && ...
    numel(tb)==nTimes && size(info,2)>=9, ...
    'Raw trials do not match the expected layout.');
timeMask = tb>=300 & tb<=500;
assert(nnz(timeMask)>=190,'The 300-500 ms window is unavailable.');
windowSamples = find(timeMask);
stimulus = info(:,1);
correct = info(:,9)==1;
counts = accumarray(stimulus(correct),1,[320 1]);
eligible = find(all(reshape(counts,4,80).'>= ...
    opt.MinimumTrialsPerStimulus,2));
useTrials = find(correct & ismember(ceil(stimulus/4),eligible));
trialStimulus = stimulus(useTrials).';
trialQuartet = ceil(trialStimulus/4);
nSites = numel(sites);
response = nan(nSites,numel(useTrials));
for first = 1:20:numel(useTrials)
    rows = first:min(first+19,numel(useTrials));
    startTrial = useTrials(rows(1));
    endTrial = useTrials(rows(end));
    block = double(m.ALLMUA(1:1024,startTrial:endTrial,windowSamples));
    raw = block(sites,useTrials(rows)-startTrial+1,:);
    response(:,rows) = mean(raw,3,'omitnan');
    if mod(first-1,400)==0
        fprintf('Noise coupling: read %d/%d correct trials.\n', ...
            rows(end),numel(useTrials));
    end
end
residual = nan(size(response));
for stim = 1:320
    rows = trialStimulus==stim;
    if any(rows)
        residual(:,rows) = response(:,rows)- ...
            mean(response(:,rows),2,'omitnan');
    end
end

areaNames = ["V1" "V4"];
pairTables = cell(2,1);
summaries = cell(2,1);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
for a = 1:2
    areaSites = lowerSites(S.area(lowerSites)==areaNames(a));
    nLower = numel(areaSites);
    nIT = numel(itSites);
    pairArea = repmat(areaNames(a),nLower*nIT,1);
    pairLower = repelem(areaSites,nIT);
    pairIT = repmat(itSites,nLower,1);
    pairPref = repmat(itPreference,nLower,1);
    nQuartets = zeros(nLower*nIT,4);
    nTrials = zeros(nLower*nIT,4);
    r = nan(nLower*nIT,4);
    z = nan(nLower*nIT,4);
    index = 0;
    for i = 1:nLower
        site = areaSites(i);
        x = residual(find(sites==site,1),:);
        monkey = F.onMonkey(site,eligible) & ...
            ~F.onCrocodile(site,eligible);
        crocodile = F.onCrocodile(site,eligible) & ...
            ~F.onMonkey(site,eligible);
        for j = 1:nIT
            index = index+1;
            y = residual(numel(lowerSites)+j,:);
            if itPreference(j)=="monkey"
                matchedQ = eligible(monkey);
                otherQ = eligible(crocodile);
            else
                matchedQ = eligible(crocodile);
                otherQ = eligible(monkey);
            end
            groups = {matchedQ,otherQ};
            for g = 1:2
                for attended = 0:1
                    col = 2*(g-1)+attended+1;
                    qMask = ismember(trialQuartet,groups{g});
                    % Foreground is the attended animal. Exclusive-object RFs
                    % are on it exactly when their visible object is foreground.
                    isOnMonkey = ismember(trialQuartet,eligible(monkey));
                    foreground = info(useTrials,5).';
                    swap = info(useTrials,4).';
                    frontClass = foreground;
                    frontClass(swap==1) = 3-frontClass(swap==1);
                    rfClass = ones(size(frontClass));
                    rfClass(isOnMonkey) = 2;
                    rows = qMask & ((frontClass==rfClass)==attended) & ...
                        isfinite(x) & isfinite(y);
                    nTrials(index,col) = nnz(rows);
                    nQuartets(index,col) = numel(unique(trialQuartet(rows)));
                    if nTrials(index,col)<opt.MinimumTrialsPerCell || ...
                            nQuartets(index,col)<opt.MinimumQuartetsPerCell
                        continue;
                    end
                    xv = x(rows); yv = y(rows);
                    xv = xv-mean(xv); yv = yv-mean(yv);
                    denom = sqrt(sum(xv.^2)*sum(yv.^2));
                    if denom>0
                        r(index,col) = sum(xv.*yv)/denom;
                        z(index,col) = atanh(max(-1+eps,min(1-eps,r(index,col))));
                    end
                end
            end
        end
    end
    pairs = table(pairArea,pairLower,pairIT,pairPref, ...
        nQuartets(:,1),nQuartets(:,2),nQuartets(:,3),nQuartets(:,4), ...
        nTrials(:,1),nTrials(:,2),nTrials(:,3),nTrials(:,4), ...
        r(:,1),r(:,2),r(:,3),r(:,4), ...
        z(:,1),z(:,2),z(:,3),z(:,4), ...
        'VariableNames',{'area','lowerSite','itSite','itPreference', ...
        'nQuartetsMatchUnattended','nQuartetsMatchAttended', ...
        'nQuartetsOtherUnattended','nQuartetsOtherAttended', ...
        'nTrialsMatchUnattended','nTrialsMatchAttended', ...
        'nTrialsOtherUnattended','nTrialsOtherAttended', ...
        'rMatchUnattended','rMatchAttended','rOtherUnattended', ...
        'rOtherAttended','zMatchUnattended','zMatchAttended', ...
        'zOtherUnattended','zOtherAttended'});
    pairTables{a} = pairs;
    for attended = 0:1
        firstCol = 1+attended;
        secondCol = 3+attended;
        delta = reshape(z(:,firstCol)-z(:,secondCol),nIT,nLower).';
        valid = isfinite(delta);
        observed = mean(delta(valid));
        boot = nan(opt.BootstrapSamples,1);
        for b = 1:opt.BootstrapSamples
            sample = delta(randi(nLower,nLower,1), ...
                randi(nIT,nIT,1));
            sample = sample(isfinite(sample));
            if ~isempty(sample); boot(b) = mean(sample); end
        end
        row = a*2-1+attended;
        summaries{row} = table(areaNames(a),logical(attended), ...
            nLower,nIT,nnz(valid),nnz(any(valid,2)), ...
            nnz(any(valid,1)),observed, ...
            prctile(boot,2.5),prctile(boot,97.5), ...
            'VariableNames',{'area','rfAttended','nLowerSites', ...
            'nPreferredITSites','nValidPairs','nLowerWithBoth', ...
            'nITWithBoth','meanMatchedMinusOtherFisherZ', ...
            'ciLow','ciHigh'});
    end
end
summary = vertcat(summaries{:});
pairTable = vertcat(pairTables{:});
byPreference = cell(8,1);
row = 0;
for a = 1:2
    areaSites = lowerSites(S.area(lowerSites)==areaNames(a));
    nLower = numel(areaSites);
    nIT = numel(itSites);
    pairs = pairTables{a};
    for attended = 0:1
        firstCol = 1+attended;
        secondCol = 3+attended;
        delta = reshape([pairs.zMatchUnattended pairs.zMatchAttended ...
            pairs.zOtherUnattended pairs.zOtherAttended], ...
            nIT,nLower,4);
        delta = permute(delta,[2 1 3]);
        delta = delta(:,:,firstCol)-delta(:,:,secondCol);
        for preference = ["monkey" "crocodile"]
            row = row+1;
            group = delta(:,itPreference==preference);
            finite = group(isfinite(group));
            observed = mean(finite);
            boot = nan(opt.BootstrapSamples,1);
            for b = 1:opt.BootstrapSamples
                sample = group(randi(nLower,nLower,1), ...
                    randi(size(group,2),size(group,2),1));
                sample = sample(isfinite(sample));
                if ~isempty(sample); boot(b) = mean(sample); end
            end
            byPreference{row} = table(areaNames(a),logical(attended), ...
                preference,size(group,2),numel(finite),observed, ...
                prctile(boot,2.5),prctile(boot,97.5), ...
                'VariableNames',{'area','rfAttended','itPreference', ...
                'nITSites','nValidPairs','meanMatchedMinusOtherFisherZ', ...
                'ciLow','ciHigh'});
        end
    end
end
groupSummary = vertcat(byPreference{:});
controlRows = cell(8,1);
row = 0;
for a = 1:2
    pairs = pairTables{a};
    for preference = ["monkey" "crocodile"]
        selected = string(pairs.itPreference)==preference;
        for preferredAttended = [true false]
            row = row+1;
            if preferredAttended
                difference = pairs.zMatchAttended(selected)- ...
                    pairs.zOtherUnattended(selected);
            else
                difference = pairs.zMatchUnattended(selected)- ...
                    pairs.zOtherAttended(selected);
            end
            difference = difference(isfinite(difference));
            controlRows{row} = table(areaNames(a),preference, ...
                preferredAttended,numel(difference),mean(difference), ...
                'VariableNames',{'area','itPreference', ...
                'preferredAnimalAttended','nValidPairs', ...
                'meanMatchedMinusOtherFisherZ'});
        end
    end
end
attendedAnimalControl = vertcat(controlRows{:});
OUT = struct();
OUT.description = ['Exact-stimulus 300-500 ms trial residual noise ' ...
    'correlations for exclusive-object RFs paired with IT sites with ' ...
    'significant attended-animal preference. Compare matched versus ' ...
    'other animal within the same site pair, separately by whether ' ...
    'the RF animal is attended. Fisher-z differences use equal pair ' ...
    'weight and two-way site bootstrap for descriptive intervals.'];
OUT.caveat = ['IT preference is attended foreground animal, not pure ' ...
    'shape preference. Match, RF-attended status, and which animal is ' ...
    'attended are not independently variable in this design. The ' ...
    'attended-animal control holds the attended animal fixed but then ' ...
    'changes RF-attended status. Same data select IT sites and estimate ' ...
    'coupling; results are exploratory. Four crocodile-preferring sites.'];
OUT.summary = summary;
OUT.groupSummary = groupSummary;
OUT.attendedAnimalControl = attendedAnimalControl;
OUT.pairTable = pairTable;
OUT.options = opt;
OUT.eligibleQuartets = eligible;
OUT.nTrials = numel(useTrials);
OUT.sourceFiles = {trialFile,prefFile,selectionFile,rfFile};
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'comp_back100_IT_preference_sitepair_noise_coupling_300_500ms';
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
OUT.groupSummaryFile = fullfile(metadataDir,[stem '_by_IT_preference.csv']);
OUT.attendedAnimalControlFile = fullfile(metadataDir, ...
    [stem '_attended_animal_control.csv']);
OUT.pairFile = fullfile(metadataDir,[stem '_pairs.csv']);
OUT.figureFile = fullfile(figureDir,[stem '.png']);
OUT.groupFigureFile = fullfile(figureDir,[stem '_by_IT_preference.png']);
save(OUT.resultFile,'OUT','-v7.3');
writetable(summary,OUT.summaryFile);
writetable(groupSummary,OUT.groupSummaryFile);
writetable(attendedAnimalControl,OUT.attendedAnimalControlFile);
writetable(pairTable,OUT.pairFile);
h = figure('Visible','off','Color','w','Position',[50 50 920 480]);
hold on;
for row = 1:4
    color = [0.16 0.42 0.70];
    if summary.rfAttended(row); color = [0.75 0.29 0.22]; end
    plot([row row],[summary.ciLow(row) summary.ciHigh(row)], ...
        '-','Color',color,'LineWidth',3);
    plot(row,summary.meanMatchedMinusOtherFisherZ(row), ...
        'o','MarkerFaceColor',color,'MarkerEdgeColor',color, ...
        'MarkerSize',9);
end
yline(0,':','Color',[0.35 0.35 0.35]);
xlim([0.5 4.5]);
xticks(1:4);
xticklabels({'V1-IT RF unattended','V1-IT RF attended', ...
    'V4-IT RF unattended','V4-IT RF attended'});
ylabel('Matched - other animal (Fisher z)');
title('CompBack100 | IT preference and site-pair noise coupling');
grid on;
print(h,OUT.figureFile,'-dpng','-r200');
close(h);
h = figure('Visible','off','Color','w','Position',[50 50 1100 620]);
for a = 1:2
    subplot(1,2,a); hold on;
    for attended = 0:1
        for pref = 1:2
            k = 4*(a-1)+2*attended+pref;
            x = attended+1+(pref-1.5)*0.22;
            color = [0.75 0.29 0.22];
            if pref==2; color = [0.16 0.42 0.70]; end
            plot([x x],[groupSummary.ciLow(k) ...
                groupSummary.ciHigh(k)],'-','Color',color,'LineWidth',2);
            plot(x,groupSummary.meanMatchedMinusOtherFisherZ(k),'o', ...
                'MarkerFaceColor',color,'MarkerEdgeColor',color, ...
                'MarkerSize',8);
        end
    end
    yline(0,':','Color',[0.35 0.35 0.35]);
    xlim([0.5 2.5]); xticks(1:2);
    xticklabels({'RF unattended','RF attended'});
    ylabel('Matched - other animal (Fisher z)');
    title(sprintf('%s-IT | red: monkey (16), blue: crocodile (4)', ...
        areaNames(a)));
    grid on;
end
print(h,OUT.groupFigureFile,'-dpng','-r200');
close(h);
disp(summary);
disp(groupSummary);
disp(attendedAnimalControl);
end
