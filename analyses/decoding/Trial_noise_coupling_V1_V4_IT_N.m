function OUT = Trial_noise_coupling_V1_V4_IT_N(varargin)
%TRIAL_NOISE_COUPLING_V1_V4_IT_N Window-mean stimulus residual coupling.

p = inputParser;
p.addParameter('ChunkTrials', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('ITSelection', 'functional', ...
    @(x) any(strcmpi(string(x), ["functional" "decoder"])));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSelection = lower(string(opt.ITSelection));

cfg = config();
priorData = load(fullfile(cfg.repoRoot, 'results', ...
    'Population_coupling_V1_V4_IT_N.mat'), 'OUT');
P = priorData.OUT;
areaSites = P.areaSites;
functionalSelection = [];
if itSelection == "functional"
    functionalSelection = IT_functional_inclusion_N();
    areaSites{3} = functionalSelection.siteIndexGlobal( ...
        functionalSelection.included);
end
globalSites = double(vertcat(areaSites{:}));
areaPosition = cell(1, 3);
firstPosition = 1;
for area = 1:3
    areaPosition{area} = firstPosition:(firstPosition + ...
        numel(areaSites{area}) - 1);
    firstPosition = areaPosition{area}(end) + 1;
end
assert(numel(unique(globalSites)) == numel(globalSites), ...
    'The selected V1, V4, and IT site lists overlap.');
trialIndex = double(P.trialIndex(:));
stimulus = double(P.stimulus(:));
nSites = numel(globalSites);
nTrials = numel(trialIndex);
assert(issorted(trialIndex) && numel(stimulus) == nTrials && ...
    all(stimulus >= 1 & stimulus <= 384), ...
    'The existing common trial set is not aligned.');

m = matfile(fullfile(cfg.dataRoot, 'Mr Nilson', ...
    'ObjAtt_lines_MUA_trials.mat'));
tb = double(m.tb);
tb = tb(:)';
[nChannels, nAllTrials, nTimes] = size(m, 'ALLMUA');
assert(nChannels >= max(globalSites) && ...
    nAllTrials >= max(trialIndex) && nTimes == numel(tb), ...
    'ALLMUA does not match the common trial/site list.');
timeMask = [tb >= -200 & tb <= 0; tb >= 300 & tb < 500];
assert(sum(timeMask(1, :)) == 201 && ...
    sum(timeMask(2, :)) == 200, ...
    'Expected 1-ms samples in the two requested windows.');

response = nan(nSites, nTrials, 2);
timer = tic;
lastReport = 0;
fprintf('Trial noise coupling: %d trials, %d sites; reading window means.\n', ...
    nTrials, nSites);
for first = 1:opt.ChunkTrials:nTrials
    rows = first:min(first + opt.ChunkTrials - 1, nTrials);
    firstTrial = trialIndex(rows(1));
    lastTrial = trialIndex(rows(end));
    block = double(m.ALLMUA(1:1024, firstTrial:lastTrial, :));
    raw = block(globalSites, trialIndex(rows) - firstTrial + 1, :);
    assert(all(isfinite(raw(:))), ...
        'A selected trial contains non-finite MUA.');
    for w = 1:2
        response(:, rows, w) = mean(raw(:, :, timeMask(w, :)), 3);
    end
    elapsed = toc(timer);
    if elapsed - lastReport >= 20 || rows(end) == nTrials
        remaining = elapsed * (nTrials / rows(end) - 1);
        fprintf('  Window means %d/%d trials; elapsed %.0f s, ETA %.0f s.\n', ...
            rows(end), nTrials, elapsed, remaining);
        lastReport = elapsed;
    end
end

residual = nan(size(response));
for stim = 1:384
    rows = find(stimulus == stim);
    if isempty(rows)
        continue;
    end
    for w = 1:2
        average = mean(response(:, rows, w), 2);
        residual(:, rows, w) = response(:, rows, w) - average;
    end
end
assert(all(isfinite(residual(:))), 'A selected residual is non-finite.');

onCurve = true(nSites, 384);
v1Data = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'Tall_V1');
v4Data = load(fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), 'Tall_V4');
for stim = 1:384
    T1 = v1Data.Tall_V1(stim).T;
    T4 = v4Data.Tall_V4(stim).T;
    v1Site = double(areaSites{1}(:));
    v4Site = double(areaSites{2}(:)) - 512;
    roleV1 = string(T1.assignment(v1Site));
    roleV4 = string(T4.assignment(v4Site));
    onCurve(areaPosition{1}, stim) = ...
        (roleV1 == "target" | roleV1 == "distractor") & ...
        ~logical(T1.overlap(v1Site));
    onCurve(areaPosition{2}, stim) = ...
        (roleV4 == "target" | roleV4 == "distractor") & ...
        ~logical(T4.overlap(v4Site));
end

coupling = repmat(struct('r', [], 'nTrials', []), 2, 3);
siteResidualSD = nan(nSites, 2);
for w = 1:2
    x = residual(:, :, w);
    siteResidualSD(:, w) = std(x, 0, 2);
    assert(all(siteResidualSD(:, w) > 0), ...
        'A selected site has no trial residual variance.');
    z = x ./ siteResidualSD(:, w);
    for population = 1:3
        popRows = areaPosition{population};
        populationSum = sum(z(popRows, :), 1);
        r = nan(nSites, 1);
        nUsed = zeros(nSites, 1);
        for source = 1:3
            for site = areaPosition{source}
                if w == 1 || source == 3
                    use = true(1, nTrials);
                else
                    use = onCurve(site, stimulus)';
                end
                y = populationSum;
                if source == population
                    y = y - z(site, :);
                end
                nUsed(site) = nnz(use);
                if nUsed(site) >= 5
                    r(site) = corr(x(site, use)', y(use)', ...
                        'Type', 'Pearson');
                end
            end
        end
        coupling(w, population).r = r;
        coupling(w, population).nTrials = nUsed;
    end
end

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.regionNames = P.regionNames;
OUT.globalSites = globalSites;
OUT.areaSites = areaSites;
OUT.areaPosition = areaPosition;
OUT.ITSelection = char(itSelection);
if ~isempty(functionalSelection)
    OUT.ITFunctionalSelection = functionalSelection;
end
OUT.trialIndex = trialIndex;
OUT.stimulus = stimulus;
OUT.windowSampled = [-200 0; 300 499];
OUT.windowMeanResponse = response;
OUT.stimulusResidual = residual;
OUT.siteResidualSD = siteResidualSD;
OUT.coupling = coupling;
OUT.populationDefinition = ['Sum of all other selected channels after ' ...
    'each channel is residualized per stimulus and standardized over ' ...
    'the common trials. No Gaussian smoothing.'];
OUT.sourceDefinition = 'One unsmoothed window-mean MUA value per trial.';
OUT.lateFocalRule = ['V1/V4 focal RF on target or distractor curve, ' ...
    'overlap excluded; IT focal sites always included. Population ' ...
    'channels are not RF-masked.'];

windowNames = {'Prestimulus', 'Late stimulus'};
for w = 1:2
    fprintf('%s median trial-noise coupling (source -> population):\n', ...
        windowNames{w});
    for source = 1:3
        medians = nan(1, 3);
        for population = 1:3
            medians(population) = median( ...
                coupling(w, population).r(areaPosition{source}), ...
                'omitnan');
        end
        fprintf('  %s: V1 %.3f, V4 %.3f, IT %.3f\n', ...
            P.regionNames{source}, medians);
    end
end

if opt.SaveOutputs
    if itSelection == "functional"
        filename = 'Trial_noise_coupling_V1_V4_ITfunctional_N.mat';
    else
        filename = 'Trial_noise_coupling_V1_V4_IT_N.mat';
    end
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', filename);
    save(OUT.resultFile, 'OUT', '-v7.3');
    fprintf('Saved %s\n', OUT.resultFile);
end
end
