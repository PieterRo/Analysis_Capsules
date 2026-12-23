function OUT = Analyze_CompBack100_Visual_Responsiveness(varargin)
% Compare visible-animal and IT quartet responses to spontaneous activity.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'ReferenceThreshold',0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
responseFile = fullfile(metadataDir, ...
    'comp_back100_responses_3window_raw_N.mat');
visibilityFile = fullfile(metadataDir, ...
    'comp_back100_rf_visible_object_N.mat');
assert(isfile(responseFile) && isfile(visibilityFile), ...
    'Response cache or RF visibility is missing.');
S = load(responseFile,'OUT');
G = load(visibilityFile,'OUT');
R = S.OUT;
V = G.OUT;
assert(strcmp(R.signalSource,'raw ALLMUA') && R.onlyCorrect && ...
    isequal(double(R.timeWindows),[-200 0;40 240;300 500]) && ...
    isequal(size(R.meanAct),[1024 320 3]) && ...
    isequal(size(V.visibleClass),[1024 320]), ...
    'Response or visibility definitions differ from CompNat.');
nSites = 1024;
nStimuli = 320;
muSpont = nan(nSites,1);
sdSpont = nan(nSites,1);
nSpontObservations = zeros(nSites,1);
for site = 1:nSites
    weights = double(squeeze(R.nObservations(site,:,1))).';
    means = double(squeeze(R.meanAct(site,:,1))).';
    meanSquares = double(squeeze(R.meanSqAct(site,:,1))).';
    valid = weights>0 & isfinite(means) & isfinite(meanSquares);
    nSpontObservations(site) = sum(weights(valid));
    if nSpontObservations(site)<=1
        continue;
    end
    muSpont(site) = sum(weights(valid).*means(valid))/ ...
        nSpontObservations(site);
    secondMoment = sum(weights(valid).*meanSquares(valid))/ ...
        nSpontObservations(site);
    variance = max(0,secondMoment-muSpont(site)^2);
    sdSpont(site) = sqrt(variance*nSpontObservations(site)/ ...
        (nSpontObservations(site)-1));
end
metrics = struct();
objectNames = {'crocodile','monkey'};
windowNames = {'early','late'};
for objectClass = 1:2
    name = objectNames{objectClass};
    group = V.visibleClass==objectClass;
    for window = 1:2
        [mu,nTrials,nStimuliUsed] = weightedGroupMean( ...
            R,group,window+1);
        label = windowNames{window};
        metrics.(name).(['mu' upperFirst(label)]) = mu;
        metrics.(name).(['nTrials' upperFirst(label)]) = nTrials;
        metrics.(name).(['nStimuli' upperFirst(label)]) = ...
            nStimuliUsed;
        metrics.(name).(label) = (mu-muSpont)./sdSpont;
    end
end
fourScores = [metrics.crocodile.early ...
    metrics.crocodile.late metrics.monkey.early ...
    metrics.monkey.late];
maxFour = rowMaximum(fourScores);
[~,bestIndex] = max(fourScores,[],2,'omitnan');
conditionNames = ["crocodile early";"crocodile late"; ...
    "monkey early";"monkey late"];
bestCondition = conditionNames(bestIndex);
bestCondition(~isfinite(maxFour)) = "none";

itSites = (769:1024).';
nQuartets = nStimuli/4;
quartetScores = nan(numel(itSites),nQuartets,2);
quartetNTrials = zeros(numel(itSites),nQuartets,2);
for quartet = 1:nQuartets
    stimuli = 4*(quartet-1)+(1:4);
    for window = 1:2
        values = double(R.meanAct(itSites,stimuli,window+1));
        weights = double(R.nObservations(itSites,stimuli,window+1));
        valid = weights>0 & isfinite(values);
        values(~valid) = 0;
        weights(~valid) = 0;
        quartetNTrials(:,quartet,window) = sum(weights,2);
        mu = sum(weights.*values,2)./ ...
            quartetNTrials(:,quartet,window);
        mu(quartetNTrials(:,quartet,window)==0) = NaN;
        quartetScores(:,quartet,window) = ...
            (mu-muSpont(itSites))./sdSpont(itSites);
    end
end
flat = reshape(quartetScores,numel(itSites),[]);
maxITQuartet = rowMaximum(flat);
[~,bestITIndex] = max(flat,[],2,'omitnan');
bestITQuartet = mod(bestITIndex-1,nQuartets)+1;
bestITWindow = ceil(bestITIndex/nQuartets);
bestITQuartet(~isfinite(maxITQuartet)) = NaN;
bestITWindow(~isfinite(maxITQuartet)) = NaN;

site = (1:nSites).';
area = repmat("unknown",nSites,1);
area(1:512) = "V1";
area(513:768) = "V4";
area(769:1024) = "IT";
itQuartetMax = nan(nSites,1);
itQuartetMax(itSites) = maxITQuartet;
siteTable = table(site,area,V.inBounds,muSpont,sdSpont, ...
    nSpontObservations,metrics.crocodile.early, ...
    metrics.crocodile.late,metrics.monkey.early, ...
    metrics.monkey.late,maxFour,bestCondition,itQuartetMax, ...
    'VariableNames',{'site','area','hasInBoundsRF', ...
    'muSpont','sdSpont','nSpontObservations', ...
    'crocodileEarly','crocodileLate','monkeyEarly', ...
    'monkeyLate','maxFour','bestCondition','itQuartetMax'});
areaNames = ["V1";"V4";"IT"];
nAreaSites = zeros(3,1);
nInBoundsRF = zeros(3,1);
nValidFour = zeros(3,1);
nAboveReference = zeros(3,1);
nAboveITQuartetReference = nan(3,1);
medianMaxFour = nan(3,1);
for a = 1:3
    select = area==areaNames(a);
    nAreaSites(a) = nnz(select);
    nInBoundsRF(a) = nnz(select & V.inBounds);
    nValidFour(a) = nnz(select & isfinite(maxFour));
    nAboveReference(a) = nnz(select & ...
        maxFour>opt.ReferenceThreshold);
    medianMaxFour(a) = median(maxFour(select),'omitnan');
    if a==3
        nAboveITQuartetReference(a) = nnz( ...
            maxITQuartet>opt.ReferenceThreshold);
    end
end
summary = table(areaNames,nAreaSites,nInBoundsRF, ...
    nValidFour,nAboveReference,nAboveITQuartetReference, ...
    medianMaxFour);
OUT = struct();
OUT.description = ['Visible-animal early/late response relative to ' ...
    'pooled spontaneous mean and SD. IT quartet scores pool all four ' ...
    'foreground/background images of a geometry, independent of RF.'];
OUT.siteTable = siteTable;
OUT.summary = summary;
OUT.metrics = metrics;
OUT.itQuartetScores = quartetScores;
OUT.itQuartetNTrials = quartetNTrials;
OUT.itQuartetStimuli = reshape(1:nStimuli,4,nQuartets).';
OUT.itMaxQuartet = maxITQuartet;
OUT.itBestQuartet = bestITQuartet;
OUT.itBestQuartetWindow = bestITWindow;
OUT.referenceThreshold = opt.ReferenceThreshold;
OUT.timeWindows = R.timeWindows;
OUT.sampledTimeWindows = R.sampledTimeWindows;
OUT.sourceResponseFile = responseFile;
OUT.sourceVisibilityFile = visibilityFile;
OUT.rfProvenanceNote = V.rfProvenanceNote;
if ~isfolder(metadataDir)
    mkdir(metadataDir);
end
outputFile = fullfile(metadataDir, ...
    'comp_back100_visual_responsiveness_object_windows_N.mat');
save(outputFile,'OUT','-v7.3');
OUT.outputFile = outputFile;
fprintf('CompBack100 visual responsiveness, reference threshold %.1f:\n', ...
    opt.ReferenceThreshold);
disp(summary);
fprintf('IT quartet metric: %d finite sites across %d quartets x 2 windows.\n', ...
    nnz(isfinite(maxITQuartet)),nQuartets);
fprintf('Saved %s\n',outputFile);
end

function [mu,nTrials,nStimuli] = weightedGroupMean(R,group,window)
nSites = size(R.meanAct,1);
mu = nan(nSites,1);
nTrials = zeros(nSites,1);
nStimuli = zeros(nSites,1);
for site = 1:nSites
    response = double(squeeze(R.meanAct(site,:,window))).';
    weights = double(squeeze(R.nObservations(site,:,window))).';
    valid = group(site,:).' & weights>0 & isfinite(response);
    nTrials(site) = sum(weights(valid));
    nStimuli(site) = nnz(valid);
    if nTrials(site)>0
        mu(site) = sum(weights(valid).*response(valid))/nTrials(site);
    end
end
end

function value = rowMaximum(values)
value = max(values,[],2,'omitnan');
value(all(~isfinite(values),2)) = NaN;
end

function value = upperFirst(value)
value = [upper(value(1)) value(2:end)];
end
