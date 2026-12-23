function OUT = Build_CompBack100_Response_Cache(varargin)
% Cache correct-trial raw MUA in the existing three responsiveness windows.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'ChunkTrials',40, ...
    @(x) isnumeric(x) && isscalar(x) && x>=1 && x==floor(x));
addParameter(p,'Verbose',false,@(x) islogical(x) && isscalar(x));
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
assert(isfile(trialFile) && isfile(sessionFile), ...
    'A required Comp_back100 response input is missing.');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
tb = double(m.tb(1,:));
[nSites,nAllTrials,nTimes] = size(m,'ALLMUA');
S = load(sessionFile,'ALLMAT');
conditions = double(S.ALLMAT);
nStimuli = size(conditions,1);
assert(nSites==1024 && nStimuli==320 && ...
    size(trialInfo,1)==nAllTrials && numel(tb)==nTimes && ...
    size(trialInfo,2)>=9 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=nStimuli & ...
    trialInfo(:,1)==floor(trialInfo(:,1))) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9) && ...
    all(ismember(unique(trialInfo(:,9)),[-1 1])), ...
    'Raw trial dimensions, conditions, or outcomes are invalid.');
stimulus = trialInfo(:,1);
include = trialInfo(:,9)==1;
nTrialsAll = accumarray(stimulus,1,[nStimuli 1]);
nTrials = accumarray(stimulus(include),1,[nStimuli 1]);
timeWindows = [-200 0;40 240;300 500];
nWindows = size(timeWindows,1);
sampledTimeWindows = nan(nWindows,2);
windowSamples = cell(nWindows,1);
for window = 1:nWindows
    samples = find(tb>=timeWindows(window,1) & ...
        tb<=timeWindows(window,2));
    assert(~isempty(samples), ...
        'Response window %s does not overlap the time base.', ...
        mat2str(timeWindows(window,:)));
    windowSamples{window} = samples;
    sampledTimeWindows(window,:) = tb(samples([1 end]));
end
sumAct = zeros(nSites,nStimuli,nWindows);
sumSqAct = zeros(nSites,nStimuli,nWindows);
nObservations = zeros(nSites,nStimuli,nWindows,'uint16');
for first = 1:opt.ChunkTrials:nAllTrials
    last = min(nAllTrials,first+opt.ChunkTrials-1);
    trials = first:last;
    selected = include(trials);
    if opt.Verbose
        fprintf('CompBack100 response cache: trials %d-%d / %d\n', ...
            first,last,nAllTrials);
    end
    if ~any(selected)
        continue;
    end
    block = double(m.ALLMUA(:,trials,:));
    block = block(:,selected,:);
    stimulusChunk = stimulus(trials(selected));
    levels = unique(stimulusChunk);
    for window = 1:nWindows
        segment = block(:,:,windowSamples{window});
        trialMean = mean(segment,3,'omitnan');
        trialMeanSq = mean(segment.^2,3,'omitnan');
        for levelIndex = 1:numel(levels)
            stim = levels(levelIndex);
            use = stimulusChunk==stim;
            values = trialMean(:,use);
            squaredValues = trialMeanSq(:,use);
            sumAct(:,stim,window) = sumAct(:,stim,window)+ ...
                sum(values,2,'omitnan');
            sumSqAct(:,stim,window) = sumSqAct(:,stim,window)+ ...
                sum(squaredValues,2,'omitnan');
            nObservations(:,stim,window) = ...
                nObservations(:,stim,window)+ ...
                uint16(sum(isfinite(values),2));
        end
    end
end
denominator = double(nObservations);
meanAct = sumAct./denominator;
meanSqAct = sumSqAct./denominator;
meanAct(denominator==0) = NaN;
meanSqAct(denominator==0) = NaN;
expected = repmat(reshape(double(nTrials),1,nStimuli,1), ...
    nSites,1,nWindows);
missing = expected-denominator;
assert(all(missing(:)>=0), ...
    'Observed site-trial counts exceed the stimulus trial counts.');
OUT = struct();
OUT.description = ['Correct-trial averages of raw ALLMUA for every ' ...
    'Comp_back100 site and stimulus; no site selection.'];
OUT.meanAct = meanAct;
OUT.meanSqAct = meanSqAct;
OUT.nObservations = nObservations;
OUT.nTrials = nTrials;
OUT.nTrialsAll = nTrialsAll;
OUT.stimList = (1:nStimuli).';
OUT.timeWindows = timeWindows;
OUT.sampledTimeWindows = sampledTimeWindows;
OUT.tb = tb;
OUT.onlyCorrect = true;
OUT.nIncludedTrials = nnz(include);
OUT.nAllTrials = nAllTrials;
OUT.signalSource = 'raw ALLMUA';
OUT.sourceTrialFile = trialFile;
OUT.sourceSessionFile = sessionFile;
OUT.nMissingSiteStimulusWindows = nnz(missing>0);
OUT.nMissingObservations = sum(missing(:));
if ~isfolder(metadataDir)
    mkdir(metadataDir);
end
outputFile = fullfile(metadataDir, ...
    'comp_back100_responses_3window_raw_N.mat');
save(outputFile,'OUT','-v7.3');
OUT.outputFile = outputFile;
fprintf('CompBack100 response cache: %d/%d correct trials, %d sites, %d stimuli.\n', ...
    OUT.nIncludedTrials,nAllTrials,nSites,nStimuli);
fprintf('Windows: %s; sampled: %s; missing observations: %d\n', ...
    mat2str(timeWindows),mat2str(sampledTimeWindows), ...
    OUT.nMissingObservations);
fprintf('Saved %s\n',outputFile);
end
