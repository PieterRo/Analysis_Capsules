function OUT = Partialcorr_V4_coupling_attention_sensory_dprime_N(varargin)
%PARTIALCORR_V4_COUPLING_ATTENTION_SENSORY_DPRIME_N Use all V4 sites.

p = inputParser;
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
comparisonData = load(fullfile(cfg.repoRoot, 'results', ...
    'V4_choristers_soloists_N.mat'), 'OUT');
sensoryData = load(fullfile(cfg.repoRoot, 'results', ...
    'V4_coupling_sensoryDprime_matched_N.mat'), 'OUT');
comparison = comparisonData.OUT;
sensory = sensoryData.OUT;
assert(isequal(comparison.globalSites(:), sensory.globalSites(:)) && ...
    all(isfinite(sensory.sensoryDprime(:))), ...
    'The sensory and attention site lists must match and be finite.');

coupling = double(comparison.prestimCoupling(:));
attentionDprime = double(comparison.attentionDprime(:));
sensoryDprime = double(sensory.sensoryDprime(:));
sensorySNR = double(comparison.bestSensorySNR(:));
earlySplitHalf = double(comparison.earlySplitHalfR(:));
values = [coupling, attentionDprime, sensorySNR, earlySplitHalf];
assert(all(isfinite(values(:))), 'Non-finite V4 measure.');

[rawR, rawP] = corr(coupling, attentionDprime, 'Type', 'Pearson');
[partialR, partialP] = partialcorr(coupling, attentionDprime, ...
    sensoryDprime, 'Type', 'Pearson');
[partialRankR, partialRankP] = partialcorr(coupling, ...
    attentionDprime, sensoryDprime, 'Type', 'Spearman');
[partialRWithSNROnly, partialPWithSNROnly] = partialcorr(coupling, ...
    attentionDprime, sensorySNR);
[partialRWithSNR, partialPWithSNR] = partialcorr(coupling, ...
    attentionDprime, [sensoryDprime, sensorySNR]);
[partialRWithQuality, partialPWithQuality] = partialcorr(coupling, ...
    attentionDprime, [sensoryDprime, sensorySNR, earlySplitHalf]);

design = [ones(numel(sensoryDprime), 1), sensoryDprime];
couplingResidual = coupling - design * (design \ coupling);
attentionResidual = attentionDprime - ...
    design * (design \ attentionDprime);
assert(abs(corr(couplingResidual, attentionResidual) - partialR) < 1e-10, ...
    'Residual correlation does not match partial correlation.');

leaveOneOutR = nan(numel(coupling), 1);
for site = 1:numel(coupling)
    use = true(numel(coupling), 1);
    use(site) = false;
    leaveOneOutR(site) = partialcorr(coupling(use), ...
        attentionDprime(use), sensoryDprime(use));
end

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.region = 'V4';
OUT.globalSites = double(comparison.globalSites(:));
OUT.coupling = coupling;
OUT.attentionDprime = attentionDprime;
OUT.sensoryDprime = sensoryDprime;
OUT.couplingResidual = couplingResidual;
OUT.attentionResidual = attentionResidual;
OUT.rawPearsonR = rawR;
OUT.rawPearsonP = rawP;
OUT.partialPearsonR = partialR;
OUT.partialPearsonP = partialP;
OUT.partialSpearmanR = partialRankR;
OUT.partialSpearmanP = partialRankP;
OUT.partialPearsonWithSNROnlyR = partialRWithSNROnly;
OUT.partialPearsonWithSNROnlyP = partialPWithSNROnly;
OUT.partialPearsonWithSNRR = partialRWithSNR;
OUT.partialPearsonWithSNRP = partialPWithSNR;
OUT.partialPearsonWithQualityR = partialRWithQuality;
OUT.partialPearsonWithQualityP = partialPWithQuality;
OUT.leaveOneOutPartialR = leaveOneOutR;
OUT.sensoryDefinition = sensory.sensoryDefinition;

fprintf('V4 coupling-attention: N=%d, raw Pearson r=%.3f p=%.3g.\n', ...
    numel(coupling), rawR, rawP);
fprintf('  Partial | sensory d-prime: Pearson r=%.3f p=%.3g; ', ...
    partialR, partialP);
fprintf('Spearman rho=%.3f p=%.3g.\n', partialRankR, partialRankP);
fprintf('  Partial | SNR alone: r=%.3f p=%.3g.\n', ...
    partialRWithSNROnly, partialPWithSNROnly);
fprintf('  Partial | sensory d-prime + SNR: r=%.3f p=%.3g.\n', ...
    partialRWithSNR, partialPWithSNR);
fprintf('  Partial | d-prime + SNR + early split-half: r=%.3f p=%.3g.\n', ...
    partialRWithQuality, partialPWithQuality);
fprintf('  Leave-one-site-out partial r: %.3f to %.3f.\n', ...
    min(leaveOneOutR), max(leaveOneOutR));

if opt.MakeFigure
    fig = makeFigure(OUT);
    OUT.figureFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_coupling_attention_partial_sensoryDprime_N.png');
    print(fig, OUT.figureFile, '-dpng', '-r180');
    fprintf('Saved %s\n', OUT.figureFile);
end
if opt.SaveOutputs
    OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
        'V4_coupling_attention_partial_sensoryDprime_N.mat');
    save(OUT.resultFile, 'OUT');
    fprintf('Saved %s\n', OUT.resultFile);
end
end

function fig = makeFigure(OUT)
fig = figure('Color', 'w', 'Position', [100 100 1120 500]);
axRaw = subplot(1, 2, 1);
plotPanel(axRaw, OUT.coupling, OUT.attentionDprime, ...
    'Prestimulus population coupling, r', 'Attention d-prime', ...
    sprintf('Unadjusted | r = %.3f, p = %.2g', ...
    OUT.rawPearsonR, OUT.rawPearsonP));
axPartial = subplot(1, 2, 2);
plotPanel(axPartial, OUT.couplingResidual, OUT.attentionResidual, ...
    'Coupling residual after sensory d-prime', ...
    'Attention d-prime residual', ...
    sprintf('Partial Pearson | r = %.3f, p = %.2g', ...
    OUT.partialPearsonR, OUT.partialPearsonP));
sgtitle(sprintf('Nilson V4: coupling and attention across all %d sites', ...
    numel(OUT.globalSites)), 'FontWeight', 'bold');
end

function plotPanel(ax, x, y, xLabel, yLabel, panelTitle)
scatter(ax, x, y, 38, [0.76 0.36 0.25], 'filled', ...
    'MarkerFaceAlpha', 0.72, 'MarkerEdgeColor', 'w', ...
    'MarkerEdgeAlpha', 0.5);
hold(ax, 'on');
fit = polyfit(x, y, 1);
xFit = linspace(min(x), max(x), 100);
plot(ax, xFit, polyval(fit, xFit), '-', ...
    'Color', [0.15 0.24 0.28], 'LineWidth', 2.2);
xlabel(ax, xLabel);
ylabel(ax, yLabel);
title(ax, panelTitle);
grid(ax, 'on');
box(ax, 'off');
set(ax, 'FontSize', 12, 'Layer', 'top');
end
