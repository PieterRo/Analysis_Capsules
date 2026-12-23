function OUT = Correlate_CompBack100_Attention_Animal_Decoders(varargin)
% Correlate held-out V1/V4 attention evidence with IT attended-animal evidence.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'BootstrapSamples',3000);
addParameter(p,'RandomSeed',241002);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.InputRoot),'metadata');
decoderFile = fullfile(metadataDir, ...
    'comp_back100_attention_decoder_growth_distance_global_bins_insample_min1.mat');
assert(isfile(decoderFile),'CompBack100 full-object attention decoder is missing.');
A = load(decoderFile,'OUT'); D = A.OUT;
assert(strcmpi(D.dataset,'comp_back100') && ...
    strcmpi(D.evaluationNote,'insample') && ...
    numel(D.eligibleQuartets)==80 && ...
    D.options.SNRThreshold==0.7 && D.options.Alpha==0.25, ...
    'Saved decoder design differs from the expected CompBack100 run.');
S = load(D.sourceSelectionFile,'OUT'); selection = S.OUT.siteTable;
m = matfile(D.sourceTrialFile);
info = double(m.ALLMAT);
tb = double(m.tb(1,:));
[nChannels,nAllTrials,nTimes] = size(m,'ALLMUA');
assert(nChannels==1024 && size(info,1)==nAllTrials && ...
    nTimes==numel(tb) && isequal(tb,-200:499), ...
    'Raw MUA time base or trial layout changed.');
eligible = double(D.eligibleQuartets(:));
trial = find(info(:,9)==1 & ismember(ceil(info(:,1)/4),eligible));
stimulus = double(info(trial,1));
quartet = ceil(stimulus/4);
[known,quartetIndex] = ismember(quartet,eligible);
assert(all(known) && numel(trial)>=1000, ...
    'Too few correct trials in the saved decoder quartets.');
attentionLabel = 2*(info(trial,4)==2)-1;
frontAnimal = info(trial,5);
swap = info(trial,4)==1;
frontAnimal(swap) = 3-frontAnimal(swap);
animalLabel = 2*(frontAnimal==2)-1; % +1 monkey, -1 crocodile.
assert(all(ismember(frontAnimal,[1 2])) && ...
    all(ismember(attentionLabel,[-1 1])), ...
    'Foreground animal or attention class could not be determined.');

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldIndex = zeros(numel(trial),1);
for stim = unique(stimulus(:)).'
    rows = find(stimulus==stim);
    assert(numel(rows)>=2, ...
        'Stimulus %d has too few correct trials for two folds.',stim);
    rows = rows(randperm(numel(rows)));
    assignment = repmat([1;2],ceil(numel(rows)/2),1);
    foldIndex(rows) = assignment(1:numel(rows));
end
assert(all(ismember(foldIndex,[1 2])), ...
    'A correct trial was not assigned to a fold.');

areaNames = ["V1";"V4";"IT"];
sites = cell(3,1);
for a = 1:3
    assert(D.area{a}.area==areaNames(a));
    sites{a} = double(D.area{a}.sites(:));
end
allSites = vertcat(sites{:});
assert(numel(unique(allSites))==numel(allSites) && ...
    all(isfinite(selection.muSpont(allSites))) && ...
    all(selection.sdSpont(allSites)>0), ...
    'Selected decoder sites overlap or have invalid normalization.');
windowSamples = find(tb>=300 & tb<500);
assert(numel(windowSamples)==200,'The decoder response window changed.');
response = nan(numel(trial),numel(allSites));
for first = 1:20:numel(trial)
    rows = first:min(first+19,numel(trial));
    firstTrial = trial(rows(1));
    lastTrial = trial(rows(end));
    raw = double(m.ALLMUA(1:1024,firstTrial:lastTrial,windowSamples));
    raw = raw(allSites,trial(rows)-firstTrial+1,:);
    response(rows,:) = mean(raw,3,'omitnan').';
    if mod(first-1,400)==0
        fprintf('Decoder correlations: read %d/%d trials.\n', ...
            rows(end),numel(trial));
    end
end
response = bsxfun(@rdivide,bsxfun(@minus,response, ...
    double(selection.muSpont(allSites)).'), ...
    double(selection.sdSpont(allSites)).');
assert(all(isfinite(response(:))),'Selected MUA window contains NaNs.');

score = nan(numel(trial),3);
accuracy = nan(3,2);
model = cell(3,2);
offset = 0;
for a = 1:3
    nSites = numel(sites{a});
    local = response(:,offset+(1:nSites));
    offset = offset+nSites;
    signs = double(D.area{a}.signByQuartet);
    assert(isequal(size(signs),[nSites numel(eligible)]), ...
        'Saved quartet RF signs do not match selected sites.');
    label = attentionLabel;
    if a==3
        label = animalLabel;
        signs = ones(size(signs));
    end
    for fold = 1:2
        train = foldIndex~=fold;
        test = ~train;
        trainQuartetMean = nan(numel(eligible),nSites);
        for k = 1:numel(eligible)
            rows = train & quartetIndex==k;
            assert(any(rows),'Training fold lacks quartet %d.',eligible(k));
            trainQuartetMean(k,:) = mean(local(rows,:),1);
        end
        features = local-trainQuartetMean(quartetIndex,:);
        features = features.*signs(:,quartetIndex).';
        variable = std(features(train,:),0,1)>1e-8;
        assert(nnz(variable)>=2,'%s has too few variable sites.', ...
            areaNames(a));
        [B,stats] = lassoglm(features(train,variable), ...
            label(train)==1,'binomial','Alpha',D.options.Alpha, ...
            'NumLambda',D.options.NumLambda,'CV',3);
        selectedLambda = stats.Index1SE;
        score(test,a) = features(test,variable)*B(:,selectedLambda)+ ...
            stats.Intercept(selectedLambda);
        accuracy(a,fold) = mean((score(test,a)>0)==(label(test)==1));
        model{a,fold} = struct('sites',sites{a},'variable',variable, ...
            'weights',B(:,selectedLambda), ...
            'intercept',stats.Intercept(selectedLambda), ...
            'lambda',stats.Lambda(selectedLambda), ...
            'nNonzero',nnz(abs(B(:,selectedLambda))>1e-8), ...
            'nTrain',nnz(train),'nTest',nnz(test));
        fprintf('%s fold %d: held-out accuracy %.1f%%; %d weights.\n', ...
            areaNames(a),fold,100*accuracy(a,fold), ...
            model{a,fold}.nNonzero);
    end
end
assert(all(isfinite(score(:))),'A decoder lacks held-out scores.');
targetAligned = score(:,1:2).*attentionLabel;
fixedIT = score(:,3);
exactStimulusResidual = nan(size(score));
residual = nan(size(score));
for stim = unique(stimulus(:)).'
    rows = stimulus==stim;
    values = [targetAligned(rows,:) fixedIT(rows)];
    exactStimulusResidual(rows,:) = values-mean(values,1);
    for fold = 1:2
        local = rows & foldIndex==fold;
        assert(nnz(local)>=1,'Stimulus %d lacks fold %d.',stim,fold);
        values = [targetAligned(local,:) fixedIT(local)];
        residual(local,:) = values-mean(values,1);
    end
end
assert(all(isfinite(residual(:))) && ...
    all(sum(residual.^2,1)>0), ...
    'Exact-stimulus decoder residuals are invalid.');

summaryRows = cell(4,1);
for a = 1:2
    for animal = [2 1] % Monkey first, crocodile second.
        row = 2*(a-1)+(3-animal);
        use = frontAnimal==animal;
        observed = corr(residual(use,a),residual(use,3));
        boot = nan(opt.BootstrapSamples,1);
        areaQuartets = unique(quartet(use));
        for b = 1:opt.BootstrapSamples
            draw = areaQuartets(randi(numel(areaQuartets), ...
                numel(areaQuartets),1));
            sample = cell(numel(draw),1);
            for k = 1:numel(draw)
                sample{k} = find(use & quartet==draw(k));
            end
            rows = vertcat(sample{:});
            boot(b) = corr(residual(rows,a),residual(rows,3));
        end
        confidence = prctile(boot,[2.5 97.5]);
        animalName = "monkey";
        if animal==1; animalName = "crocodile"; end
        summaryRows{row} = table(areaNames(a),animalName, ...
            nnz(use),numel(unique(stimulus(use))), ...
            numel(areaQuartets),observed,confidence(1),confidence(2), ...
            'VariableNames',{'lowerArea','attendedAnimal','nTrials', ...
            'nStimuli','nQuartets','pearsonR','ciLow','ciHigh'});
    end
end
summary = vertcat(summaryRows{:});
OUT = struct();
OUT.description = ['Two-fold held-out elastic-net decoder scores. V1/V4 ' ...
    'use the saved full-object RF mask and quartet sign convention; ' ...
    'their scores are aligned to the attended class. IT predicts ' ...
    'monkey attended (+1) versus crocodile attended (-1). Main ' ...
    'scores are centered within exact stimulus and held-out fold ' ...
    'before conditional Pearson correlations; this removes shared ' ...
    'fold offsets. Intervals resample quartets.'];
OUT.caveat = ['IT attended animal is also foreground animal. A sign ' ...
    'reversal partly follows the target-aligned lower-area axis; ' ...
    'interpret correlation magnitudes and controls, not sign alone.'];
OUT.summary = summary;
OUT.accuracy = table(areaNames,accuracy(:,1),accuracy(:,2), ...
    'VariableNames',{'area','fold1','fold2'});
OUT.trialIndex = trial;
OUT.stimulus = stimulus;
OUT.quartet = quartet;
OUT.attendedAnimalCode = frontAnimal;
OUT.foldIndex = foldIndex;
OUT.targetAlignedScore = targetAligned;
OUT.itMonkeyPositiveScore = fixedIT;
OUT.exactStimulusResiduals = exactStimulusResidual;
OUT.stimulusAndFoldResiduals = residual;
OUT.models = model;
OUT.sourceDecoderFile = decoderFile;
OUT.sourceTrialFile = D.sourceTrialFile;
OUT.options = opt;
outputMetadata = fullfile(char(opt.OutputRoot),'metadata');
outputFigures = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(outputMetadata); mkdir(outputMetadata); end
if ~isfolder(outputFigures); mkdir(outputFigures); end
stem = 'comp_back100_V1_V4_attention_IT_animal_decoder_noise';
OUT.resultFile = fullfile(outputMetadata,[stem '.mat']);
OUT.summaryFile = fullfile(outputMetadata,[stem '_summary.csv']);
OUT.accuracyFile = fullfile(outputMetadata,[stem '_accuracy.csv']);
OUT.figureFile = fullfile(outputFigures,[stem '.png']);
writetable(summary,OUT.summaryFile);
writetable(OUT.accuracy,OUT.accuracyFile);
save(OUT.resultFile,'OUT','-v7.3');
drawFigure(summary,OUT.figureFile);
disp(OUT.accuracy);
disp(summary);
end

function drawFigure(summary,figureFile)
h = figure('Color','w','Visible','off','Position',[60 60 1050 540]);
hold on;
for a = 1:2
    for condition = 1:2
        row = 2*(a-1)+condition;
        x = a+(condition-1.5)*0.22;
        color = [0.75 0.27 0.19];
        if condition==2; color = [0.21 0.45 0.69]; end
        plot([x x],[summary.ciLow(row) summary.ciHigh(row)], ...
            '-','Color',color,'LineWidth',2.5);
        plot(x,summary.pearsonR(row),'o','MarkerFaceColor',color, ...
            'MarkerEdgeColor',color,'MarkerSize',10);
    end
end
monkeyHandle = plot(nan,nan,'o','MarkerFaceColor',[0.75 0.27 0.19], ...
    'MarkerEdgeColor',[0.75 0.27 0.19]);
crocodileHandle = plot(nan,nan,'o', ...
    'MarkerFaceColor',[0.21 0.45 0.69], ...
    'MarkerEdgeColor',[0.21 0.45 0.69]);
yline(0,':','Color',[0.35 0.35 0.35], ...
    'HandleVisibility','off');
xlim([0.5 2.5]); xticks(1:2); xticklabels({'V1-IT','V4-IT'});
ylabel('Decoder residual correlation (Pearson r)');
title({'CompBack100 | full-object attention versus IT animal decoder', ...
    '300-500 ms; stimulus-and-fold centered; 95% quartet-bootstrap intervals'});
legend([monkeyHandle crocodileHandle], ...
    {'Monkey attended','Crocodile attended'},'Location','best');
grid on;
print(h,figureFile,'-dpng','-r200');
close(h);
end
