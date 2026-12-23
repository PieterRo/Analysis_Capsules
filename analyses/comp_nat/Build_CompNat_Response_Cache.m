function OUT = Build_CompNat_Response_Cache(varargin)
% Cache correct-trial raw MUA in the three Comp4 responsiveness windows.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();

parser = inputParser;
addParameter(parser, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
addParameter(parser, 'ChunkTrials', 40, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(parser, 'Verbose', false, @(x) islogical(x) && isscalar(x));
parse(parser, varargin{:});
opt = parser.Results;
metadataDir = fullfile(char(opt.OutputRoot), 'metadata');

trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp_nat', ...
    'ObjAtt_Shapes_comp_nat_MUA_trials.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
assert(exist(trialFile, 'file') == 2, 'Missing %s.', trialFile);
assert(exist(sessionFile, 'file') == 2, 'Missing %s.', sessionFile);

m = matfile(trialFile);
ALLMAT = double(m.ALLMAT);
tb = double(m.tb(1,:));
[nSites, nAllTrials, nTimes] = size(m, 'ALLMUA');
S = load(sessionFile, 'ALLMAT');
nStimuli = size(S.ALLMAT, 1);
assert(nSites == 1024 && nStimuli == 160 && ...
    size(ALLMAT,1) == nAllTrials && numel(tb) == nTimes, ...
    'Unexpected comp_nat neural-data dimensions.');
stimulus = ALLMAT(:,1);
assert(all(stimulus == floor(stimulus) & ...
    stimulus >= 1 & stimulus <= nStimuli), ...
    'Invalid stimulus IDs in neural trial ALLMAT.');
assert(all(max(abs(ALLMAT(:,1:8) - S.ALLMAT(stimulus,:)), [], 2) < 1e-9), ...
    'Neural stimulus definitions differ from the May-6 session table.');
assert(all(ismember(unique(ALLMAT(:,9)), [-1 1])), ...
    'Expected completed-trial outcomes -1 and 1 in column 9.');

trialInclude = ALLMAT(:,9) == 1;
nTrialsAll = accumarray(stimulus, 1, [nStimuli 1], @sum, 0);
nTrials = accumarray(stimulus(trialInclude), 1, ...
    [nStimuli 1], @sum, 0);
timeWindows = [-200 0; 40 240; 300 500];
nWindows = size(timeWindows, 1);
windowSamples = cell(nWindows, 1);
sampledTimeWindows = nan(nWindows, 2);
for window = 1:nWindows
    sample = find(tb >= timeWindows(window,1) & ...
        tb <= timeWindows(window,2));
    assert(~isempty(sample), 'Window %s does not overlap tb.', ...
        mat2str(timeWindows(window,:)));
    windowSamples{window} = sample;
    sampledTimeWindows(window,:) = tb(sample([1 end]));
end

sumAct = zeros(nSites, nStimuli, nWindows);
sumSqAct = zeros(nSites, nStimuli, nWindows);
nObservations = zeros(nSites, nStimuli, nWindows, 'uint16');
for firstTrial = 1:opt.ChunkTrials:nAllTrials
    lastTrial = min(nAllTrials, firstTrial + opt.ChunkTrials - 1);
    trials = firstTrial:lastTrial;
    includeChunk = trialInclude(trials);
    if opt.Verbose
        fprintf('CompNat response cache: trials %d-%d / %d\n', ...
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
expectedObservations = repmat(reshape(double(nTrials), ...
    1, nStimuli, 1), nSites, 1, nWindows);
missingObservations = expectedObservations - denominator;

OUT = struct();
OUT.description = ['Correct-trial averages of raw ALLMUA for all Nilson ' ...
    'comp_nat sites and stimuli. No site selection or normalization applied.'];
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
OUT.nIncludedTrials = nnz(trialInclude);
OUT.nAllTrials = nAllTrials;
OUT.signalSource = 'raw ALLMUA';
OUT.sourceTrialFile = trialFile;
OUT.sourceSessionFile = sessionFile;
OUT.nMissingSiteStimulusWindows = nnz(missingObservations > 0);
OUT.nMissingObservations = sum(missingObservations(:));

if exist(metadataDir, 'dir') ~= 7
    mkdir(metadataDir);
end
outputFile = fullfile(metadataDir, 'comp_nat_responses_3window_raw_N.mat');
save(outputFile, 'OUT', '-v7.3');
OUT.outputFile = outputFile;
fprintf('CompNat response cache: %d/%d trials, %d sites, %d stimuli.\n', ...
    OUT.nIncludedTrials, nAllTrials, nSites, nStimuli);
fprintf('Requested windows: %s; sampled windows: %s.\n', ...
    mat2str(timeWindows), mat2str(sampledTimeWindows));
fprintf('Missing observations: %d; saved %s\n', ...
    OUT.nMissingObservations, outputFile);
end
