function OUT = Analyze_Comp4_IT_Orientation_Timecourse(varargin)
%ANALYZE_COMP4_IT_ORIENTATION_TIMECOURSE Compare animal-axis tuning over time.
% Each 10-ms bin has separate monkey- and crocodile-attended fits. Both
% directed animal orientations enter each fit; colors are balanced first.

p = inputParser;
p.addParameter('SNRThreshold', 0.7, @(x) isnumeric(x) && isscalar(x));
p.addParameter('MinimumTrialsPerStimulus', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumFolds', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRepeats', 3, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('BootstrapSamples', 2000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('ClusterPermutations', 5000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('ClusterFormingAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 0.5);
p.addParameter('ClusterAlpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 0.5);
p.addParameter('VarianceFloorFraction', 1e-3, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('RandomSeed', 240926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'comp4'));
cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', 'temp_figs.mat');
assert(isfile(rfFile) && isfile(selectionFile) && ...
    isfile(trialFile) && isfile(geometryFile), ...
    'One or more required Comp4 inputs are missing.');

RFData = load(rfFile, 'OUT');
SelectionData = load(selectionFile, 'resultToSave');
GeometryData = load(geometryFile, 'temp_figures');
Tall = RFData.OUT.Tall_Comp4;
siteTable = SelectionData.resultToSave.siteTable;
selected = string(siteTable.area) == "IT" & ...
    isfinite(siteTable.bestColorSeparated) & ...
    siteTable.bestColorSeparated > opt.SNRThreshold & ...
    isfinite(siteTable.muSpont) & ...
    isfinite(siteTable.sdSpont) & siteTable.sdSpont > 0;
sites = double(siteTable.site(selected));
baseline = double(siteTable.muSpont(selected));
noiseSD = double(siteTable.sdSpont(selected));
assert(~isempty(sites), 'No visually responsive IT sites passed selection.');

raw = matfile(trialFile);
allmat = double(raw.ALLMAT);
timeMs = double(raw.tb(1,:));
[nAllSites, nTrials, nTimes] = size(raw, 'ALLMUA');
assert(nAllSites == 1024 && size(allmat,1) == nTrials && ...
    nTimes == 700 && numel(timeMs) == nTimes && ...
    all(abs(timeMs - (-200:499)) < 1e-8), ...
    'Unexpected Comp4 trial dimensions or 1-ms time base.');
assert(numel(Tall) == 320 && size(allmat,2) >= 9, ...
    'Recorded trial and stimulus metadata disagree.');
stimulus = double(allmat(:,1));
correct = allmat(:,9) == 1;
trialsByStimulus = cell(320, 1);
trialCounts = zeros(320, 1);
for stim = 1:320
    trialsByStimulus{stim} = find(correct & stimulus == stim);
    trialCounts(stim) = numel(trialsByStimulus{stim});
end
eligible = find(all(reshape(trialCounts, 4, 80) >= ...
    opt.MinimumTrialsPerStimulus, 1));
assert(numel(eligible) >= opt.NumFolds + 5, ...
    'Too few complete quartets for grouped cross-validation.');

crocodile = GeometryData.temp_figures.class1_complexity4;
monkey = GeometryData.temp_figures.class2_complexity4;
[angles, pairStimuli, geometryQC] = ...
    makeDesign(Tall, eligible, monkey.cues, crocodile.cues);
X = [ones(numel(eligible),1), cos(angles(:,1)), ...
    sin(angles(:,1)), cos(angles(:,2)), sin(angles(:,2))];
designQC.rank = rank(X);
designQC.conditionNumber = cond(X);
designQC.maxCrossAnimalCorrelation = max(max(abs(corr( ...
    X(:,2:3), X(:,4:5)))));
assert(designQC.rank == 5 && designQC.conditionNumber < 1e4, ...
    'Monkey and crocodile orientation terms are not identifiable.');

priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng));
rng(opt.RandomSeed, 'twister');
folds = makeFolds(numel(eligible), opt.NumFolds, opt.NumRepeats);
nSites = numel(sites);
nQuartets = numel(eligible);
nBins = 70;
timeWindows = [(-200:10:490)', (-190:10:500)'];
centers = mean(timeWindows, 2)';
uniqueR2 = nan(nSites, nBins, 2, 2);
fullR2 = nan(nSites, nBins, 2);
coefficients = nan(nSites, nBins, 2, 5);
amplitude = nan(nSites, nBins, 2, 2);
maxWeightedCondition = 0;
for siteIndex = 1:nSites
    trialData = double(squeeze(raw.ALLMUA(sites(siteIndex),:,:)));
    assert(isequal(size(trialData), [nTrials, nTimes]) && ...
        all(isfinite(trialData(:))), ...
        'Nonfinite or misshaped trial data at site %d.', sites(siteIndex));
    binned = reshape(mean(reshape(trialData, ...
        nTrials, 10, nBins), 2), nTrials, nBins);
    [Y, V] = pairResponses(binned, trialsByStimulus, ...
        pairStimuli, baseline(siteIndex), noiseSD(siteIndex));
    for attended = 1:2
        for bin = 1:nBins
            y = Y(:,attended,bin);
            v = V(:,attended,bin);
            positive = v(v > 0 & isfinite(v));
            assert(~isempty(positive), 'No sampling variances at site %d.', ...
                sites(siteIndex));
            floorValue = max(median(positive) * ...
                opt.VarianceFloorFraction, 1e-6);
            w = 1 ./ max(v, floorValue);
            maxWeightedCondition = max(maxWeightedCondition, ...
                cond(X .* sqrt(w)));
            coefficients(siteIndex,bin,attended,:) = ...
                weightedFit(X, y, w);
            beta = reshape(coefficients(siteIndex,bin,attended,:), 1, 5);
            amplitude(siteIndex,bin,attended,1) = norm(beta(2:3));
            amplitude(siteIndex,bin,attended,2) = norm(beta(4:5));
            [fullR2(siteIndex,bin,attended), ...
                uniqueR2(siteIndex,bin,attended,:)] = ...
                crossValidateBin(X, y, w, folds, opt.NumFolds);
        end
    end
    if siteIndex == 1 || mod(siteIndex, 10) == 0 || siteIndex == nSites
        fprintf('Comp4 IT orientation: site %d/%d complete.\n', ...
            siteIndex, nSites);
    end
end

summary = summarizeSiteTuning(uniqueR2, amplitude, opt.BootstrapSamples);
cluster = testPositiveClusters(uniqueR2, timeWindows, opt);
OUT = struct();
OUT.description = ['Directed monkey/crocodile orientation tuning in ' ...
    'separate attended-object conditions, in nonoverlapping 10-ms bins.'];
OUT.siteIndexGlobal = sites;
OUT.quartet = eligible(:);
OUT.trialCounts = trialCounts;
OUT.timeWindowsMs = timeWindows;
OUT.timeCentersMs = centers;
OUT.angleRadians = angles;
OUT.angleDefinition = ['Canonical cue1-to-cue2 vector mapped into ' ...
    'display coordinates by each recorded object transform; 360 degrees.'];
OUT.attendedOrder = {'monkey', 'crocodile'};
OUT.orientationOrder = {'monkey', 'crocodile'};
OUT.model = ['response ~ 1 + cos(monkeyAngle) + sin(monkeyAngle) ' ...
    '+ cos(crocodileAngle) + sin(crocodileAngle), separately by ' ...
    'attended animal'];
OUT.colorBalance = 'Equal mean of the purple/yellow stimulus pair.';
OUT.uniqueR2Definition = ['Held-out reduced-minus-full weighted SSE ' ...
    'divided by held-out intercept-only SSE.'];
OUT.siteSelection = 'IT bestColorSeparated SNR > threshold; no attention selection.';
OUT.attentionCaveat = 'The attended animal is always foreground.';
OUT.options = opt;
OUT.foldByQuartet = folds;
OUT.geometryQC = geometryQC;
OUT.designQC = designQC;
OUT.designQC.maxWeightedCondition = maxWeightedCondition;
OUT.fullR2 = fullR2;
OUT.uniqueR2 = uniqueR2;
OUT.coefficients = coefficients;
OUT.amplitude = amplitude;
OUT.summary = summary;
OUT.clusterInference = cluster;
fprintf(['Comp4 IT directed orientation: %d sites, %d/80 quartets, ' ...
    '%d bins; design condition %.2f, cross-animal |r| %.2f.\n'], ...
    nSites, nQuartets, nBins, designQC.conditionNumber, ...
    designQC.maxCrossAnimalCorrelation);
for object = 1:2
    significant = cluster.observed(object).clusters( ...
        [cluster.observed(object).clusters.significant]);
    for index = 1:numel(significant)
        fprintf('  %s positive cluster: %g-%g ms, corrected p=%.4g.\n', ...
            cluster.objectNames{object}, significant(index).startMs, ...
            significant(index).endMs, significant(index).correctedP);
    end
end

fig = plotTimecourses(OUT, opt.Visible);
if opt.SaveOutputs
    outputDir = char(opt.OutputDir);
    if isempty(outputDir)
        outputDir = fullfile(cfg.resultsRoot, 'Comp4', 'orientation');
    end
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    stem = fullfile(outputDir, 'comp4_IT_directed_orientation_10ms');
    save([stem '.mat'], 'OUT', '-v7.3');
    print(fig, [stem '.png'], '-dpng', '-r180');
    savefig(fig, [stem '.fig']);
    fprintf('Saved time-resolved analysis: %s\n', stem);
end
if ~opt.Visible
    close(fig);
end
end

function [angles, pairs, QC] = makeDesign(Tall, quartets, monkeyCues, crocCues)
n = numel(quartets);
angles = nan(n, 2);
pairs = nan(n, 2, 2);
pose = nan(n, 4);
maxWithinQuartet = 0;
for index = 1:n
    q = quartets(index);
    stimuli = (q-1)*4 + (1:4);
    for position = 1:4
        stim = stimuli(position);
        m = apply_comp4_similarity(monkeyCues, Tall(stim).monkeyTransform);
        c = apply_comp4_similarity(crocCues, Tall(stim).crocodileTransform);
        theta = [atan2(m(2,2)-m(1,2), m(2,1)-m(1,1)), ...
            atan2(c(2,2)-c(1,2), c(2,1)-c(1,1))];
        if position == 1
            angles(index,:) = theta;
            pose(index,:) = [Tall(stim).monkeyTransform.targetOrigin, ...
                Tall(stim).monkeyTransform.scale, ...
                Tall(stim).crocodileTransform.scale];
        else
            maxWithinQuartet = max(maxWithinQuartet, ...
                max(abs(angle(exp(1i*(theta - angles(index,:)))))));
        end
    end
    assert(maxWithinQuartet < 1e-8, ...
        'Object orientation changes within quartet %d.', q);
    for pair = 1:2
        members = stimuli((pair-1)*2 + (1:2));
        attended = string({Tall(members).attendedObject});
        colors = string({Tall(members).attendedColor});
        assert(all(attended == attended(1)) && ...
            all(sort(colors) == ["purple", "yellow"]), ...
            'Quartet %d is not color-balanced within attended condition.', q);
        condition = 1 + (attended(1) == "crocodile");
        pairs(index,condition,:) = members;
    end
    assert(all(reshape(pairs(index,:,:),1,[]) > 0), ...
        'Quartet %d lacks one attended-object condition.', q);
end
QC.maxWithinQuartetOrientationDifferenceRadians = maxWithinQuartet;
QC.nColorBalancedQuartets = n;
QC.axisLandmarks = 'Canonical cue1 and cue2 for each animal.';
harmonics = [cos(angles(:,1)), sin(angles(:,1)), ...
    cos(angles(:,2)), sin(angles(:,2))];
pose = pose(:,std(pose,0,1) > 1e-10);
if isempty(pose)
    QC.maxOrientationPoseCorrelation = NaN;
else
    correlations = corr(harmonics,pose);
    QC.maxOrientationPoseCorrelation = max(abs(correlations(:)));
end
end

function folds = makeFolds(nQuartets, nFolds, nRepeats)
folds = zeros(nQuartets, nRepeats);
for repeat = 1:nRepeats
    order = randperm(nQuartets);
    folds(order,repeat) = mod(0:nQuartets-1, nFolds) + 1;
end
assert(all(folds(:) >= 1) && all(folds(:) <= nFolds), ...
    'Invalid grouped quartet folds.');
end

function [Y, V] = pairResponses(binned, trialsByStimulus, pairs, base, sd)
nQuartets = size(pairs,1);
nBins = size(binned,2);
Y = nan(nQuartets,2,nBins);
V = nan(nQuartets,2,nBins);
for q = 1:nQuartets
    for attended = 1:2
        first = pairs(q,attended,1);
        second = pairs(q,attended,2);
        rows1 = trialsByStimulus{first};
        rows2 = trialsByStimulus{second};
        mu1 = mean(binned(rows1,:),1);
        mu2 = mean(binned(rows2,:),1);
        variance1 = var(binned(rows1,:),0,1);
        variance2 = var(binned(rows2,:),0,1);
        Y(q,attended,:) = (0.5*(mu1+mu2)-base)/sd;
        V(q,attended,:) = 0.25*(variance1/numel(rows1) + ...
            variance2/numel(rows2))/sd^2;
    end
end
assert(all(isfinite(Y(:))) && all(isfinite(V(:))) && all(V(:) >= 0), ...
    'Invalid color-balanced response or sampling variance.');
end

function [fullR2, uniqueR2] = crossValidateBin(X, y, w, folds, nFolds)
sse = zeros(1,4);
for repeat = 1:size(folds,2)
    for fold = 1:nFolds
        test = folds(:,repeat) == fold;
        train = ~test;
        columns = {[1 2 3 4 5], [1 4 5], [1 2 3], 1};
        for model = 1:4
            c = columns{model};
            beta = weightedFit(X(train,c), y(train), w(train));
            error = y(test) - X(test,c)*beta;
            sse(model) = sse(model) + sum(w(test).*error.^2);
        end
    end
end
assert(sse(4) > 0, 'Null-model held-out error must be positive.');
fullR2 = 1 - sse(1)/sse(4);
uniqueR2 = [(sse(2)-sse(1))/sse(4), ...
    (sse(3)-sse(1))/sse(4)];
end

function beta = weightedFit(X, y, w)
rootWeight = sqrt(w(:));
beta = (X .* rootWeight) \ (y(:) .* rootWeight);
end

function S = summarizeSiteTuning(uniqueR2, amplitude, nBootstrap)
nSites = size(uniqueR2,1);
nBins = size(uniqueR2,2);
S.uniqueMedian = nan(2,2,nBins);
S.unique95CI = nan(2,2,nBins,2);
S.amplitudeMedian = nan(2,2,nBins);
S.deltaMedian = nan(2,nBins);
S.delta95CI = nan(2,nBins,2);
S.amplitudeDeltaMedian = nan(2,nBins);
S.amplitudeDelta95CI = nan(2,nBins,2);
for object = 1:2
    for attended = 1:2
        values = reshape(uniqueR2(:,:,attended,object),nSites,nBins);
        amplitudes = reshape(amplitude(:,:,attended,object),nSites,nBins);
        S.uniqueMedian(object,attended,:) = median(values,1);
        S.amplitudeMedian(object,attended,:) = median(amplitudes,1);
        S.unique95CI(object,attended,:,:) = ...
            reshape(bootstrapMedianCI(values,nBootstrap),1,1,nBins,2);
    end
    unattended = 3-object;
    difference = reshape(uniqueR2(:,:,object,object) - ...
        uniqueR2(:,:,unattended,object),nSites,nBins);
    amplitudeDifference = reshape(amplitude(:,:,object,object) - ...
        amplitude(:,:,unattended,object),nSites,nBins);
    S.deltaMedian(object,:) = median(difference,1);
    S.delta95CI(object,:,:) = ...
        reshape(bootstrapMedianCI(difference,nBootstrap),1,nBins,2);
    S.amplitudeDeltaMedian(object,:) = median(amplitudeDifference,1);
    S.amplitudeDelta95CI(object,:,:) = ...
        reshape(bootstrapMedianCI(amplitudeDifference,nBootstrap), ...
        1,nBins,2);
end
S.bootstrapUnit = 'Site, resampled with the same row across all bins.';
S.nSites = nSites;
S.nBootstrap = nBootstrap;
end

function C = testPositiveClusters(uniqueR2, timeWindows, opt)
nSites = size(uniqueR2,1);
nBins = size(uniqueR2,2);
delta = nan(nSites,nBins,2);
for object = 1:2
    delta(:,:,object) = uniqueR2(:,:,object,object) - ...
        uniqueR2(:,:,3-object,object);
end
threshold = tinv(1-opt.ClusterFormingAlpha,nSites-1);
template = struct('startMs',{},'endMs',{},'mass',{}, ...
    'correctedP',{},'significant',{});
observed = repmat(struct('clusters',template,'tStatistic',[]),2,1);
for object = 1:2
    observed(object).tStatistic = oneSampleT(delta(:,:,object));
end
maxNull = zeros(opt.ClusterPermutations,1);
for permutation = 1:opt.ClusterPermutations
    signs = 2*(rand(nSites,1)>=0.5)-1;
    for object = 1:2
        t = oneSampleT(delta(:,:,object).*signs);
        [~,~,masses] = positiveClusters(t,threshold);
        if ~isempty(masses)
            maxNull(permutation) = max(maxNull(permutation),max(masses));
        end
    end
end
for object = 1:2
    [starts,ends,masses] = positiveClusters( ...
        observed(object).tStatistic,threshold);
    clusters = repmat(struct('startMs',NaN,'endMs',NaN, ...
        'mass',NaN,'correctedP',NaN,'significant',false), ...
        numel(starts),1);
    for index = 1:numel(starts)
        clusters(index).startMs = timeWindows(starts(index),1);
        clusters(index).endMs = timeWindows(ends(index),2);
        clusters(index).mass = masses(index);
        clusters(index).correctedP = ...
            (1+nnz(maxNull>=masses(index)))/(opt.ClusterPermutations+1);
        clusters(index).significant = ...
            clusters(index).correctedP < opt.ClusterAlpha;
    end
    observed(object).clusters = clusters;
end
C = struct();
C.description = ['One-sided positive cluster-mass site sign-flip test ' ...
    'of attended-minus-unattended unique R2. One sign is shared across ' ...
    'both animals and all bins for each site; the maximum cluster mass ' ...
    'across both animals controls the familywise error.'];
C.objectNames = {'monkey','crocodile'};
C.clusterFormingAlpha = opt.ClusterFormingAlpha;
C.clusterAlpha = opt.ClusterAlpha;
C.permutations = opt.ClusterPermutations;
C.thresholdT = threshold;
C.observed = observed;
C.maxClusterMassNull = maxNull;
end

function t = oneSampleT(values)
n = size(values,1);
t = mean(values,1) ./ (std(values,0,1)/sqrt(n));
t(~isfinite(t)) = 0;
end

function [starts,ends,masses] = positiveClusters(t,threshold)
transitions = diff([false, t>threshold, false]);
starts = find(transitions==1);
ends = find(transitions==-1)-1;
masses = zeros(numel(starts),1);
for index = 1:numel(starts)
    masses(index) = sum(t(starts(index):ends(index)));
end
end

function ci = bootstrapMedianCI(values, nBootstrap)
nSites = size(values,1);
nBins = size(values,2);
boot = nan(nBootstrap,nBins);
for sample = 1:nBootstrap
    rows = randi(nSites,nSites,1);
    boot(sample,:) = median(values(rows,:),1);
end
ci = prctile(boot,[2.5 97.5],1)';
end

function fig = plotTimecourses(OUT, visible)
if visible
    state = 'on';
else
    state = 'off';
end
fig = figure('Color','w','Visible',state, ...
    'Position',[80 60 1320 1050], ...
    'Name','Comp4 IT animal-orientation tuning');
layout = tiledlayout(fig,3,2,'TileSpacing','compact', ...
    'Padding','compact');
colors = [0.12 0.54 0.34; 0.37 0.44 0.55];
names = {'Monkey','Crocodile'};
topAxes = gobjects(1,2);
bottomAxes = gobjects(1,2);
amplitudeAxes = gobjects(1,2);
for object = 1:2
    topAxes(object) = nexttile(layout,object);
    hold(topAxes(object),'on');
    for row = 1:2
        if row == 1
            attended = object;
        else
            attended = 3-object;
        end
        trace = reshape(OUT.summary.uniqueMedian(object,attended,:),1,[]);
        ci = reshape(OUT.summary.unique95CI(object,attended,:,:),[],2);
        fill(topAxes(object),[OUT.timeCentersMs fliplr(OUT.timeCentersMs)], ...
            [ci(:,1)' fliplr(ci(:,2)')],colors(row,:), ...
            'FaceAlpha',0.13,'EdgeColor','none','HandleVisibility','off');
        plot(topAxes(object),OUT.timeCentersMs,trace, ...
            'Color',colors(row,:),'LineWidth',1.6);
    end
    xline(topAxes(object),0,':','HandleVisibility','off');
    yline(topAxes(object),0,':','HandleVisibility','off');
    xlim(topAxes(object),[-200 500]);
    grid(topAxes(object),'on');
    title(topAxes(object),[names{object} ' orientation']);
    ylabel(topAxes(object),'Unique held-out R^2');
    legend(topAxes(object),{'Attended / foreground', ...
        'Unattended / background'},'Location','northwest');

    bottomAxes(object) = nexttile(layout,object+2);
    hold(bottomAxes(object),'on');
    difference = OUT.summary.deltaMedian(object,:);
    ci = reshape(OUT.summary.delta95CI(object,:,:),[],2);
    fill(bottomAxes(object),[OUT.timeCentersMs fliplr(OUT.timeCentersMs)], ...
        [ci(:,1)' fliplr(ci(:,2)')],colors(1,:), ...
        'FaceAlpha',0.15,'EdgeColor','none');
    plot(bottomAxes(object),OUT.timeCentersMs,difference, ...
        'Color',colors(1,:),'LineWidth',1.7);
    xline(bottomAxes(object),0,':');
    yline(bottomAxes(object),0,':');
    xlim(bottomAxes(object),[-200 500]);
    grid(bottomAxes(object),'on');
    ylabel(bottomAxes(object),'Attended - unattended R^2');
    xlabel(bottomAxes(object),'Time from stimulus onset (ms)');

    amplitudeAxes(object) = nexttile(layout,object+4);
    hold(amplitudeAxes(object),'on');
    amplitudeDifference = OUT.summary.amplitudeDeltaMedian(object,:);
    amplitudeCI = reshape( ...
        OUT.summary.amplitudeDelta95CI(object,:,:),[],2);
    fill(amplitudeAxes(object), ...
        [OUT.timeCentersMs fliplr(OUT.timeCentersMs)], ...
        [amplitudeCI(:,1)' fliplr(amplitudeCI(:,2)')],colors(1,:), ...
        'FaceAlpha',0.15,'EdgeColor','none');
    plot(amplitudeAxes(object),OUT.timeCentersMs,amplitudeDifference, ...
        'Color',colors(1,:),'LineWidth',1.7);
    xline(amplitudeAxes(object),0,':');
    yline(amplitudeAxes(object),0,':');
    xlim(amplitudeAxes(object),[-200 500]);
    grid(amplitudeAxes(object),'on');
    ylabel(amplitudeAxes(object),'Attended - unattended amplitude (SD)');
    xlabel(amplitudeAxes(object),'Time from stimulus onset (ms)');
end
ylimTop = [min(cellfun(@(a) min(ylim(a)),num2cell(topAxes))), ...
    max(cellfun(@(a) max(ylim(a)),num2cell(topAxes)))];
ylimBottom = [min(cellfun(@(a) min(ylim(a)),num2cell(bottomAxes))), ...
    max(cellfun(@(a) max(ylim(a)),num2cell(bottomAxes)))];
set(topAxes,'YLim',ylimTop);
set(bottomAxes,'YLim',ylimBottom);
ylimAmplitude = [min(cellfun(@(a) min(ylim(a)),num2cell(amplitudeAxes))), ...
    max(cellfun(@(a) max(ylim(a)),num2cell(amplitudeAxes)))];
set(amplitudeAxes,'YLim',ylimAmplitude);
for object = 1:2
    clusters = OUT.clusterInference.observed(object).clusters;
    for index = 1:numel(clusters)
        if clusters(index).significant
            y = ylimBottom(2)-0.025*diff(ylimBottom);
            plot(bottomAxes(object),[clusters(index).startMs, ...
                clusters(index).endMs],[y y], ...
                'Color',[0.1 0.1 0.1],'LineWidth',3);
        end
    end
end
title(layout,sprintf(['IT directed animal-orientation tuning | ' ...
    '%d sites, %d quartets, 10-ms bins'], ...
    numel(OUT.siteIndexGlobal),numel(OUT.quartet)));
end
