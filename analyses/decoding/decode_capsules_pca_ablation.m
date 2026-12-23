function OUT = decode_capsules_pca_ablation(monkey, outputDir, nRandom)
% Cumulative within-area and pooled PCA removal with fixed late readouts.
cfg = config();
monkey = validatestring(monkey, {'Nilson','Figaro'});
if isempty(outputDir)
    outputDir = fullfile(cfg.repoRoot, 'tmp', [lower(monkey) '_capsule_pca_ablation']);
end
if isempty(nRandom); nRandom = 1000; end
validateattributes(nRandom, {'numeric'}, {'scalar','integer','positive','finite'});
maxK = 30;
if strcmp(monkey,'Nilson')
    [trialInfo, D] = Decode_Nilson_Capsules_Without_GCCA([], 1, 0, 'readouts');
else
    [trialInfo, D] = Decode_Figaro_Capsules_Without_GCCA([], 1, 0, 'readouts');
end
P = load(fullfile(cfg.repoRoot, 'tmp', ...
    [lower(monkey) '_capsule_gcca_ablation_K30_random1000'], ...
    [monkey '_capsules_GCCA_ablation.mat']), 'OUT');
archived = P.OUT;
assert(isequal(trialInfo.trial, archived.trial, trialInfo.trial(:)));
areas = {'V1','V4','IT'};
decoders = {'Attention','Color'};
for a = 1:3
    name = areas{a};
    assert(isequal(D.sites{a}, archived.(name).sites));
    assert(isequal(D.models{1,a}.score, archived.(name).attentionScore(:,1)));
    assert(isequal(D.models{2,a}.score, archived.(name).colorScore(:,1)));
    assert(isequal(D.models{1,a}.label, archived.(name).attentionLabel));
    assert(isequal(D.models{2,a}.label, archived.(name).colorLabel));
end
fitData = {D.late};
windows = {'Late'};
preInfo = [];
if strcmp(monkey,'Nilson')
    [~,~,preInfo,pre] = fit_capsule_prestimulus_gcca( ...
        fullfile(cfg.dataRoot, 'Mr Nilson'), 11, trialInfo.trial, ...
        D.sites, D.rawScale, [], 0, []);
    fitData{2} = pre;
    windows{2} = 'Prestimulus';
end

pooled = pooledReadout(D.models, trialInfo.quartet);
poolRandom = zeros(nRandom, maxK + 1, 2, 3);
stream = RandStream('mt19937ar', 'Seed', 281126);
for draw = 1:nRandom
    [Q,~] = qr(randn(stream, size(pooled.attention,2), maxK), 0);
    poolRandom(draw,:,:,:) = scorePooled(D.models, pooled, Q);
end
fprintf('Scored %d rank-matched pooled random bases.\n', nRandom);
methods = {'WithinArea','Pooled'};
OUT = struct('trial',trialInfo.trial, 'responseWindow',trialInfo.responseWindow, ...
    'sites',{D.sites}, 'prestimulus',preInfo, 'removed',0:maxK, 'nRandomPooled',nRandom, ...
    'nRandomWithinArea',archived.nRandom, 'pooledRandom',poolRandom, ...
    'preprocessing',['Identical fit inputs and site coordinates to GCCA. ' ...
    'PCA used separate within-area bases or one joint covariance basis.'], ...
    'rankDescription','Each panel loses k within-area directions or k total pooled directions.');
OUT.summary = table();
for w = 1:numel(windows)
    fit = fitData{w};
    [Qpool, poolVariance] = leadingPCA([fit{:}], maxK);
    [poolAccuracy, poolScore] = scorePooled(D.models, pooled, Qpool, true);
    OUT.(windows{w}).pooledBasis = Qpool;
    for a = 1:3
        name = areas{a};
        [Qwithin, withinVariance] = leadingPCA(fit{a}, maxK);
        OUT.(windows{w}).(name).withinBasis = Qwithin;
        for d = 1:2
            M = D.models{d,a};
            withinScore = removeDirections(M.score, M.Z * Qwithin, M.weights * Qwithin);
            projected = M.Z - (M.Z * Qwithin) * Qwithin';
            direct = M.score + sum((projected - M.Z) .* M.weights, 2);
            assert(max(abs(direct - withinScore(:,end))) < 1e-9);
            accuracies = {balancedAccuracy(withinScore,M.label), poolAccuracy(1,:,d,a)};
            references = {archived.(name).(['random' decoders{d} 'Accuracy']), poolRandom(:,:,d,a)};
            variances = {withinVariance, poolVariance};
            OUT.(windows{w}).(name).([lower(decoders{d}) 'Scores']) = ...
                {withinScore, poolScore{d,a}};
            for method = 1:2
                accuracy = accuracies{method}(:);
                random = references{method};
                assert(all(abs(random(:,1) - accuracy(1)) < 1e-12));
                band = prctile(100 * random, [2.5 50 97.5], 1)';
                baseline = 100 * accuracy(1);
                actual = 100 * accuracy;
                rows = table(repmat(windows(w),maxK+1,1), repmat(methods(method),maxK+1,1), ...
                    repmat({name},maxK+1,1), repmat(decoders(d),maxK+1,1), ...
                    (0:maxK)', actual, baseline - actual, baseline - band(:,2), ...
                    baseline - band(:,3), baseline - band(:,1), band(:,2) - actual, ...
                    100 * variances{method}, 'VariableNames', ...
                    {'FitWindow','PCAType','Area','Decoder','ComponentsRemoved','AccuracyPct', ...
                    'AccuracyLossPP','RandomMedianLossPP','RandomLowLossPP','RandomHighLossPP', ...
                    'ExcessLossPP','FitVarianceRemovedPct'});
                OUT.summary = [OUT.summary; rows]; %#ok<AGROW>
            end
        end
    end
end
assert(all(OUT.summary.AccuracyLossPP(OUT.summary.ComponentsRemoved == 0) == 0));
assert(all(abs(OUT.summary.ExcessLossPP(OUT.summary.ComponentsRemoved == 0)) < 1e-10));
if ~isfolder(outputDir); mkdir(outputDir); end
stem = fullfile(outputDir,[monkey '_capsules_PCA_ablation']);
writetable(OUT.summary, [stem '.csv']);
save([stem '.mat'], 'OUT');
fprintf('Verified archived zero-removal scores in all six %s readouts.\n', monkey);
disp(OUT.summary(OUT.summary.ComponentsRemoved==30,:));
end

function [Q, fraction] = leadingPCA(X, k)
X = X - mean(X,1);
[~, S, V] = svd(X, 'econ');
componentVariance = diag(S).^2;
Q = V(:,1:k);
assert(norm(Q' * Q - eye(k),'fro') < 1e-10);
fraction = [0; cumsum(componentVariance(1:k)) / sum(componentVariance)];
end

function P = pooledReadout(models, quartet)
% The two sets of readouts share trial data but differ in quartet centering.
X = cell(2,3);
for d = 1:2
    for a = 1:3
        X{d,a} = models{d,a}.Z;
    end
end
P.attention = [X{1,:}];
color = [X{2,:}];
[~,P.first,P.group] = unique(quartet);
P.shift = color(P.first,:) - P.attention(P.first,:);
P.sharedResponse = max(abs(color - P.attention - P.shift(P.group,:)),[],'all') < 1e-10;
if ~P.sharedResponse; P.color = color; end;
P.columns = cell(1,3);
start = 0;
for a = 1:3
    width = size(X{1,a},2);
    P.columns{a} = start + (1:width);
    start = start + width;
    for d = 1:2
        weight = models{d,a}.weights;
        assert(isequal(weight, weight(P.first(P.group),:)));
    end
end
end

function [accuracy, allScores] = scorePooled(models, P, Q, validate)
if nargin < 4; validate = false; end
attention = P.attention * Q;
if P.sharedResponse
    shift = P.shift * Q;
    color = attention + shift(P.group,:);
else
    color = P.color * Q;
end
response = {attention, color};
accuracy = zeros(1,size(Q,2)+1,2,3);
allScores = cell(2,3);
for a = 1:3
    areaQ = Q(P.columns{a},:);
    for d = 1:2
        M = models{d,a};
        weight = M.weights(P.first,:) * areaQ;
        score = removeDirections(M.score, response{d}, weight(P.group,:));
        accuracy(1,:,d,a) = balancedAccuracy(score, M.label);
        if validate
            direct = M.score - sum((response{d} * areaQ') .* M.weights, 2);
            assert(max(abs(direct - score(:,end))) < 1e-9);
            allScores{d,a} = score;
        end
    end
end
end

function score = removeDirections(baseline, response, weight)
score = baseline - [zeros(size(baseline)), cumsum(response .* weight,2)];
end

function accuracy = balancedAccuracy(score, label)
accuracy = 0.5 * (mean(score(label == 1,:) >= 0,1) + ...
    mean(score(label == -1,:) < 0,1));
end
