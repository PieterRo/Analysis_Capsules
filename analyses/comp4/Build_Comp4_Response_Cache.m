function OUT = Build_Comp4_Response_Cache(varargin)
%BUILD_COMP4_RESPONSE_CACHE Average raw Comp4 MUA in three standard windows.

p = inputParser;
p.addParameter('TimeWindows', [-200 0; 40 240; 300 500], ...
    @(x) isnumeric(x) && isequal(size(x), [3 2]));
p.addParameter('OnlyCorrect', true, @(x) islogical(x) && isscalar(x));
p.addParameter('ChunkTrials', 40, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Verbose', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
conditionFile = fullfile(metadataDir, 'comp4_stimulus_conditions.mat');
assert(isfile(trialFile), 'Missing %s.', trialFile);
assert(isfile(conditionFile), 'Missing %s.', conditionFile);

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
tb = double(m.tb(1,:));
[nSites, nAllTrials, nTimes] = size(m, 'ALLMUA');
assert(nSites == 1024, 'Expected 1,024 channels, found %d.', nSites);
assert(size(ALLMAT,1) == nAllTrials && numel(tb) == nTimes, ...
    'ALLMAT, ALLMUA, and tb dimensions disagree.');

C = load(conditionFile, 'stimulusConditions');
nStimuli = height(C.stimulusConditions);
stimulus = ALLMAT(:,1);
assert(all(stimulus == floor(stimulus)) && ...
    all(stimulus >= 1 & stimulus <= nStimuli), ...
    'Trial stimulus IDs are invalid.');

trialInclude = true(nAllTrials, 1);
if opt.OnlyCorrect
    assert(size(ALLMAT,2) >= 9, ...
        'ALLMAT lacks the expected correctness column 9.');
    trialInclude = ALLMAT(:,9) == 1;
end
nTrialsAll = accumarray(stimulus, 1, [nStimuli 1], @sum, 0);
nTrials = accumarray(stimulus(trialInclude), 1, ...
    [nStimuli 1], @sum, 0);

nWindows = size(opt.TimeWindows, 1);
windowSamples = cell(nWindows, 1);
sampledTimeWindows = nan(nWindows, 2);
for window = 1:nWindows
    sample = find(tb >= opt.TimeWindows(window,1) & ...
        tb <= opt.TimeWindows(window,2));
    assert(~isempty(sample), 'Window %s does not overlap tb.', ...
        mat2str(opt.TimeWindows(window,:)));
    windowSamples{window} = sample;
    sampledTimeWindows(window,:) = tb(sample([1 end]));
end

sumAct = zeros(nSites, nStimuli, nWindows);
sumSqAct = zeros(nSites, nStimuli, nWindows);
nObservations = zeros(nSites, nStimuli, nWindows, 'uint16');

chunkStarts = 1:opt.ChunkTrials:nAllTrials;
for chunkIndex = 1:numel(chunkStarts)
    firstTrial = chunkStarts(chunkIndex);
    lastTrial = min(nAllTrials, firstTrial + opt.ChunkTrials - 1);
    trials = firstTrial:lastTrial;
    includeChunk = trialInclude(trials);
    if opt.Verbose
        fprintf('Comp4 response cache: trials %d-%d / %d\n', ...
            firstTrial, lastTrial, nAllTrials);
    end
    if ~any(includeChunk)
        continue;
    end

    block = double(m.ALLMUA(:, trials, :));
    block = block(:, includeChunk, :);
    stimulusChunk = stimulus(trials(includeChunk));
    stimulusLevels = unique(stimulusChunk);

    for window = 1:nWindows
        sample = windowSamples{window};
        windowBlock = block(:,:,sample);
        trialMean = mean(windowBlock, 3, 'omitnan');
        trialMeanSq = mean(windowBlock.^2, 3, 'omitnan');
        for levelIndex = 1:numel(stimulusLevels)
            stim = stimulusLevels(levelIndex);
            select = stimulusChunk == stim;
            values = trialMean(:,select);
            squaredValues = trialMeanSq(:,select);
            sumAct(:,stim,window) = sumAct(:,stim,window) + ...
                sum(values, 2, 'omitnan');
            sumSqAct(:,stim,window) = sumSqAct(:,stim,window) + ...
                sum(squaredValues, 2, 'omitnan');
            nObservations(:,stim,window) = ...
                nObservations(:,stim,window) + ...
                uint16(sum(isfinite(values), 2));
        end
    end
end

denominator = double(nObservations);
meanAct = sumAct ./ denominator;
meanSqAct = sumSqAct ./ denominator;
meanAct(denominator == 0) = NaN;
meanSqAct(denominator == 0) = NaN;

OUT = struct();
OUT.description = ['Correct-trial averages of raw ALLMUA for all Nilson ' ...
    'Comp4 sites and stimuli. No site selection or normalization applied.'];
OUT.meanAct = meanAct;
OUT.meanSqAct = meanSqAct;
OUT.nObservations = nObservations;
OUT.nTrials = nTrials;
OUT.nTrialsAll = nTrialsAll;
OUT.stimList = (1:nStimuli).';
OUT.timeWindows = double(opt.TimeWindows);
OUT.sampledTimeWindows = sampledTimeWindows;
OUT.tb = tb;
OUT.onlyCorrect = opt.OnlyCorrect;
OUT.correctnessColumn = 9;
OUT.correctValue = 1;
OUT.nIncludedTrials = nnz(trialInclude);
OUT.nAllTrials = nAllTrials;
OUT.signalSource = 'raw ALLMUA';
OUT.sourceTrialFile = trialFile;
OUT.sourceConditionFile = conditionFile;
expectedObservations = repmat(reshape(double(nTrials), ...
    1, nStimuli, 1), nSites, 1, nWindows);
missingObservations = expectedObservations - denominator;
OUT.nMissingSiteStimulusWindows = nnz(missingObservations > 0);
OUT.nMissingObservations = sum(missingObservations(:));
fprintf(['Comp4 response cache: %d/%d trials, %d sites, %d stimuli; ' ...
    'correct-only=%d.\n'], OUT.nIncludedTrials, nAllTrials, nSites, ...
    nStimuli, opt.OnlyCorrect);
fprintf('Requested windows: %s; sampled windows: %s.\n', ...
    mat2str(OUT.timeWindows), mat2str(OUT.sampledTimeWindows));
fprintf('Stimuli with zero included trials: %d.\n', nnz(nTrials == 0));

if opt.SaveOutputs
    if exist(metadataDir, 'dir') ~= 7
        mkdir(metadataDir);
    end
    outputFile = fullfile(metadataDir, ...
        'comp4_responses_3window_raw_N.mat');
    save(outputFile, 'OUT', '-v7.3');
    OUT.outputFile = outputFile;
    fprintf('Saved %s\n', outputFile);
end
end
