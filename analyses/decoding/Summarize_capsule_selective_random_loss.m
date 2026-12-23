function T = Summarize_capsule_selective_random_loss(rawFile, outputFile)
% Reference each observed attention-minus-color loss to paired random draws.
cfg = config();
folder = fullfile(cfg.repoRoot, 'tmp', 'capsule_selective_attention_loss');
if nargin < 1 || isempty(rawFile)
    rawFile = fullfile(folder, 'Nilson_Figaro_late_attention_minus_color_loss.csv');
end
if nargin < 2 || isempty(outputFile)
    outputFile = fullfile(folder, 'Nilson_Figaro_late_attention_minus_color_loss_above_random.csv');
end
T = readtable(rawFile, 'TextType', 'string');
assert(height(T) == 558);
assert(max(abs(T.AttentionMinusColorLossPP - (T.AttentionLossPP - T.ColorLossPP))) < 1e-10);
T.RandomMedianSelectiveLossPP = nan(height(T),1);
T.RandomLowSelectiveLossPP = nan(height(T),1);
T.RandomHighSelectiveLossPP = nan(height(T),1);
areas = {'V1','V4','IT'};
methods = {'WithinArea','Pooled','GCCA'};
for monkey = {'Nilson','Figaro'}
    name = monkey{1};
    P = load(fullfile(cfg.repoRoot, 'tmp', [lower(name) '_capsule_pca_ablation'], ...
        [name '_capsules_PCA_ablation.mat']), 'OUT');
    G = load(fullfile(cfg.repoRoot, 'tmp', [lower(name) '_capsule_gcca_ablation_K30_random1000'], ...
        [name '_capsules_GCCA_ablation.mat']), 'OUT');
    assert(isequal(P.OUT.trial, G.OUT.trial));
    assert(isequal(size(P.OUT.pooledRandom), [1000 31 2 3]));
    for a = 1:3
        area = areas{a};
        assert(isequal(P.OUT.sites{a}, G.OUT.(area).sites));
        A = G.OUT.(area).randomAttentionAccuracy;
        C = G.OUT.(area).randomColorAccuracy;
        AP = P.OUT.pooledRandom(:,:,1,a);
        CP = P.OUT.pooledRandom(:,:,2,a);
        assert(isequal(size(A),size(C),size(AP),size(CP),[1000 31]));
        assert(isequal(A(:,1),AP(:,1)) && isequal(C(:,1),CP(:,1)));

        for m = 1:numel(methods)
            if strcmp(methods{m}, 'Pooled')
                band = pairedBand(AP, CP);
            else
                band = pairedBand(A, C);
                check = G.OUT.summary(strcmp(G.OUT.summary.Area, area), :);
                assert(max(abs(check.RandomExcessMedianPP - band(:,2))) < 1e-10);
            end
            rows = find(T.Monkey == string(name) & T.Area == string(area) & ...
                T.Method == string(methods{m}));
            [k, order] = sort(T.ComponentsRemoved(rows));
            assert(isequal(k, (0:30)'));
            rows = rows(order);
            T.RandomLowSelectiveLossPP(rows) = band(:,1);
            T.RandomMedianSelectiveLossPP(rows) = band(:,2);
            T.RandomHighSelectiveLossPP(rows) = band(:,3);
        end
    end
end
T.SelectiveLossAboveRandomPP = T.AttentionMinusColorLossPP - T.RandomMedianSelectiveLossPP;
assert(all(isfinite(T.SelectiveLossAboveRandomPP)));
assert(all(abs(T.SelectiveLossAboveRandomPP(T.ComponentsRemoved == 0)) < 1e-10));
writetable(T, outputFile);
end

function band = pairedBand(attention, color)
% Both decoders are evaluated on each draw before taking a percentile.
difference = 100 * ((attention(:,1) - attention) - (color(:,1) - color));
band = prctile(difference, [2.5 50 97.5], 1)';
end
