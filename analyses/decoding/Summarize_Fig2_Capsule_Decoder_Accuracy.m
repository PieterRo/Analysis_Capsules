function T = Summarize_Fig2_Capsule_Decoder_Accuracy(outputDir)
% Score fixed fits on the Fig. 2 correlation trials before residualization.
cfg = config();
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(cfg.repoRoot, 'tmp', 'fig2_capsule_decoder_accuracy');
end
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
areas = {'V1','V4','IT'};
tasks = {'Attention','Color'};
stream = RandStream('mt19937ar', 'Seed', 281126);
nBootstrap = 5000;
T = table();
for m = 1:2
    monkeys = {'Nilson','Figaro'};
    code = 'NF';
    name = monkeys{m};
    stem = [lower(name) '_capsule_decoder_noise'];
    S = load(fullfile(cfg.repoRoot, 'tmp', stem, [stem '.mat']), 'OUT');
    noise = S.OUT;
    assert(isequal(noise.sampledWindows(1,:), [300 499]));
    assert(isequal(noise.labels, {'A_V1','A_V4','A_IT','C_V1','C_V4','C_IT'}));
    files = cellfun(@(p) load(p, 'OUT'), noise.readoutFiles, 'UniformOutput', false);
    assert(all(cellfun(@(p) isequal(p.OUT.responseWindow,[300 500]), files)));
    bad = site_session_exclusions(code(m));
    [~,~,quartet] = unique(noise.quartet(:));
    nQuartets = max(quartet);
    draw = randi(stream, nQuartets, nQuartets, nBootstrap);
    [~,~,group] = unique([noise.day(:), noise.stimulus(:)], 'rows');
    counts = accumarray(group,1);
    assert(isequal(counts, noise.counts(:)));
    for d = 1:2
        for a = 1:3
            area = areas{a};
            src = d;
            if a == 3; src = 2+d; end
            D = files{src}.OUT.(area);
            [found, rows] = ismember(noise.trial(:), D.trialIndex(:));
            assert(all(found) && numel(unique(rows)) == numel(rows));
            if isfield(D, 'trialScore')
                assert(m == 2 && d == 1 && a < 3);
                score = D.trialScore(rows);
                label = 2*double(D.trialLabel(rows)) - 1;
                stimulus = D.trialStimulus(rows);
                selected = D.trialQuartet(rows);
                sites = D.sites;
                weights = D.weights;
            else
                score = D.finalClassScore(rows);
                label = D.classLabel(rows);
                stimulus = D.stimulus(rows);
                selected = D.quartet(rows);
                sites = D.siteIndexGlobal;
                weights = D.finalCoefficient;
            end
            score = score(:);
            label = double(label(:));
            assert(isequal(stimulus(:), noise.stimulus(:)) && ...
                isequal(selected(:), noise.quartet(:)));
            [score, excluded] = applySiteDays(score, D, rows, sites, weights, bad, noise.day(:));
            col = a + 3*(d-1);
            if isfield(noise,'excludedSiteDays')
                assert(excluded == noise.excludedSiteDays(col));
            else
                assert(excluded == 0);
            end
            meanByGroup = accumarray(group,score) ./ counts;
            error = max(abs((score-meanByGroup(group)) - noise.scores(:,col,1)));
            assert(error < 1e-4, 'Matched readout residual reconstruction failed: %.4g.', error);
            assert(all(isfinite(score)) && isequal(unique(label),[-1;1]));
            predicted = 2 * (score >= 0) - 1;
            correct = predicted == label;
            [accuracy, sem] = bootstrapAccuracy(quartet,nQuartets,draw,label,correct);
            row = table(string(code(m)), string(area), string(tasks{d}), ...
                100*accuracy, 100*sem, 100*mean(correct), numel(score), nQuartets, ...
                sum(label==1), sum(label==-1), numel(sites), nnz(weights), excluded, ...
                error, string(noise.readoutFiles{src}), ...
                'VariableNames',{'Monkey','Area','Decoder','BalancedAccuracyPct', ...
                'QuartetBootstrapSEMPP','CorrectPct','Trials','Quartets','PositiveTrials', ...
                'NegativeTrials','Sites','NonzeroWeights','ExcludedSiteDays', ...
                'ResidualReconstructionError','DecoderFile'});
            T = [T; row]; %#ok<AGROW>
        end
    end
end
assert(height(T)==12);
if ~isfolder(outputDir); mkdir(outputDir); end
writetable(T, fullfile(outputDir, 'Fig2_capsule_decoder_accuracy_NF.csv'));
disp(T(:,{'Monkey','Area','Decoder','BalancedAccuracyPct','QuartetBootstrapSEMPP','Trials'}));
end

function [score, n] = applySiteDays(score, D, rows, sites, weight, bad, day)
n = 0;
for k = 1:height(bad)
    col = find(sites(:) == bad.siteGlobal(k) & weight(:)~=0);
    use = day == bad.day(k);
    if isempty(col) || ~any(use); continue; end
    assert(isscalar(col) && isfield(D,'fullDataFeatureMatrix'), ...
        'Saved score contributions unavailable for this site-day exclusion.');
    score(use) = score(use) - double(D.fullDataFeatureMatrix(rows(use),col)) * weight(col);
    n = n + 1;
end
end

function [accuracy, sem] = bootstrapAccuracy(q, nQuartets, draw, label, correct)
recall = zeros(2,1);
bootstrapRecall = nan(2,size(draw,2));
for d = 1:2
    use = label == 2*d-3;
    n = accumarray(q,double(use),[nQuartets 1]);
    hit = accumarray(q,double(use & correct),[nQuartets 1]);
    recall(d) = sum(hit) / sum(n);
    bootstrapRecall(d,:) = sum(hit(draw),1) ./ sum(n(draw),1);
end
assert(all(isfinite(bootstrapRecall(:))));
accuracy = mean(recall);
sem = std(mean(bootstrapRecall,1));
end
