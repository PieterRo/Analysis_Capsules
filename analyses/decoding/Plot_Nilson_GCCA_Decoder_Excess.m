function T = Plot_Nilson_GCCA_Decoder_Excess(source, outputDir, monkey)
% Export accuracy, excess loss and random-control comparisons for plotting.
cfg = config();
if nargin < 3 || isempty(monkey); monkey = 'Nilson'; end
monkey = validatestring(monkey, {'Nilson','Figaro'});
stem = [monkey '_capsules_GCCA_ablation'];
if nargin < 1 || isempty(source)
    source = fullfile(cfg.repoRoot, 'tmp', ...
        [lower(monkey) '_capsule_gcca_ablation_K30_random1000'], ...
        [stem '.mat']);
end
if nargin < 2 || isempty(outputDir)
    outputDir = fullfile(cfg.repoRoot, 'tmp', [lower(monkey) '_capsule_gcca_decoder_excess']);
end
S = load(source, 'OUT');
O = S.OUT;
assert(O.nRandom == 1000);
removed = (0:30)';
area = {'V1','V4','IT'};
task = {'Attention','Color'};
T = table();
for d = 1:2
    for a = 1:3
        use = strcmp(O.summary.Area, area{a});
        assert(isequal(O.summary.ComponentsRemoved(use), removed));
        accuracy = O.summary.([task{d} 'AccuracyPct'])(use);
        random = 100 * O.(area{a}).(['random' task{d} 'Accuracy'])';
        assert(isequal(size(random), [31 O.nRandom]));
        assert(all(abs(random(1,:) - accuracy(1)) < 1e-10));
        band = prctile(random, [2.5 50 97.5], 2);
        assert(max(abs(band(:,2) - O.summary.(['Random' task{d} 'MedianPct'])(use))) < 1e-10);
        excess = band(:,2) - accuracy;
        [pointP, panelP] = randomLossRanks(accuracy, random);
        assert(all(panelP >= pointP));
        assert(abs(excess(1)) < 1e-10 && panelP(1) == 1);
        R = table(repmat(area(a), 31, 1), repmat(task(d), 31, 1), ...
            removed, accuracy, band(:,1), band(:,2), band(:,3), ...
            excess, pointP, panelP, panelP < 0.05, ...
            'VariableNames', {'Area','Decoder','ComponentsRemoved','AccuracyPct', ...
            'RandomAccuracyLowPct','RandomAccuracyMedianPct','RandomAccuracyHighPct', ...
            'ExcessLossPP','PointwiseRandomP','AcrossComponentsRandomP','MarkExcess'});
        T = [T; R]; %#ok<AGROW>
        fprintf('%s %s: excess at 30 = %.3f pp; bars at k=%s\n', ...
            area{a}, task{d}, excess(end), mat2str(R.ComponentsRemoved(R.MarkExcess)'));
    end
end
if ~isfolder(outputDir); mkdir(outputDir); end
path = fullfile(outputDir, [monkey '_GCCA_decoder_excess']);
writetable(T, [path '.csv']);
end

function [pointP, panelP] = randomLossRanks(accuracy, random)
% One-sided max statistic over nonzero removal counts, separately by panel.
loss = [accuracy(1) - accuracy, random(1,:) - random];
% Pool the observed and random curves symmetrically for standardization.
mu = mean(loss, 2);
sd = std(loss, 0, 2);
use = sd > 1e-10 & (1:numel(accuracy))' > 1;
z = (loss(use,:) - mu(use)) ./ sd(use);
null = z(:,2:end);
pointP = ones(size(accuracy));
panelP = pointP;
pointP(use) = (1 + sum(null >= z(:,1) - 1e-10, 2)) / size(loss, 2);
panelP(use) = (1 + sum(max(null, [], 1) >= z(:,1) - 1e-10, 2)) / size(loss, 2);
end
