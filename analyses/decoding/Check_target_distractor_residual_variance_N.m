function OUT = Check_target_distractor_residual_variance_N(varargin)
%CHECK_TARGET_DISTRACTOR_RESIDUAL_VARIANCE_N Compare residual variance by role.

p = inputParser;
p.addParameter('MinTrialsPerRole', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 5 && x == floor(x));
p.addParameter('NumResamples', 10000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 170927, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
noiseFile = fullfile(cfg.repoRoot, 'results', ...
    'Trial_noise_coupling_V1_V4_IT_N.mat');
v1v4File = fullfile(cfg.resultsDir, ...
    ['V1_V4_noise_same_vs_different_capsule_300to500ms_' ...
    'attentionSigP0.05_minTrials20_N.mat']);
lowerITFile = fullfile(cfg.resultsDir, ...
    ['V1_V4_IT_noise_same_vs_different_capsule_300to500ms_' ...
    'lowerAttentionSig_ITpositionP0p05_nearest3deg_minTrials20_N.mat']);
assert(isfile(noiseFile) && isfile(v1v4File) && isfile(lowerITFile), ...
    'A required residual or capsule-role result is missing.');

noiseData = load(noiseFile, 'OUT');
v1v4Data = load(v1v4File, 'OUT');
lowerITData = load(lowerITFile, 'OUT');
N = noiseData.OUT;
V = v1v4Data.OUT;
L = lowerITData.OUT;
assert(isequal(double(N.windowSampled(2, :)), [300 499]), ...
    'Expected exact-stimulus residuals from 300-499 ms.');

areaName = ["V1"; "V4"; "IT"];
sites = {double(V.v1Sites(:)), double(V.v4Sites(:)), ...
    double(L.selectedITSites(:))};
roles = {int8(V.roleV1), int8(V.roleV4), []};
roles{3} = makeITRoles(cfg, sites{3}, L.ITDistanceAdvantagePx);
stimulus = double(N.stimulus(:));
residualAll = double(N.stimulusResidual(:, :, 2));
globalSites = double(N.globalSites(:));

rng(opt.RandomSeed, 'twister');
resultCell = cell(3, 1);
for area = 1:3
    [found, position] = ismember(sites{area}, globalSites);
    assert(all(found), '%s contains a site absent from the residual file.', ...
        areaName(area));
    resultCell{area} = analyzeArea(residualAll(position, :), stimulus, ...
        roles{area}, opt);
    fprintf(['%s: %d/%d sites; geometric residual variance T %.4g, ' ...
        'D %.4g; D/T %.3f; p %.4g.\n'], char(areaName(area)), ...
        resultCell{area}.nEligible, numel(sites{area}), ...
        resultCell{area}.targetGeometricVariance, ...
        resultCell{area}.distractorGeometricVariance, ...
        resultCell{area}.distractorTargetVarianceRatio, ...
        resultCell{area}.pSignFlip);
end
result = vertcat(resultCell{:});

nSitesSelected = cellfun(@numel, sites)';
nSitesEligible = [result.nEligible]';
medianTargetTrials = [result.medianTargetTrials]';
medianDistractorTrials = [result.medianDistractorTrials]';
targetVariance = [result.targetGeometricVariance]';
distractorVariance = [result.distractorGeometricVariance]';
varianceRatio = [result.distractorTargetVarianceRatio]';
meanLog2Ratio = [result.meanLog2Ratio]';
semLog2Ratio = [result.semLog2Ratio]';
pSignFlip = [result.pSignFlip]';
summary = table(areaName, nSitesSelected, nSitesEligible, ...
    medianTargetTrials, medianDistractorTrials, targetVariance, ...
    distractorVariance, varianceRatio, meanLog2Ratio, semLog2Ratio, ...
    pSignFlip, 'VariableNames', {'Area', 'NSitesSelected', ...
    'NSitesEligible', 'MedianTargetTrials', 'MedianDistractorTrials', ...
    'TargetGeometricVariance', 'DistractorGeometricVariance', ...
    'DistractorTargetVarianceRatio', 'MeanLog2Ratio', 'SEMLog2Ratio', ...
    'PSignFlip'});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.sampledWindow = [300 499];
OUT.minimumTrialsPerRole = opt.MinTrialsPerRole;
OUT.areaName = areaName;
OUT.sites = sites;
OUT.result = result;
OUT.summary = summary;
OUT.sourceFiles = {noiseFile, v1v4File, lowerITFile};
OUT.varianceDefinition = ['For each site, pool exact-stimulus residuals ' ...
    'from trials whose stimulus assigns that RF to target or distractor ' ...
    'and calculate the unbiased trial variance.'];
OUT.inferenceDefinition = ['The paired site statistic is log(D/T). ' ...
    'P-values use two-sided sign-flip randomization across sites; error ' ...
    'bars use paired site bootstrap SEM.'];
OUT.options = opt;

stem = 'Target_distractor_residual_variance_attention_sites_300to500ms_N';
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.summaryFile = fullfile(cfg.resultsDir, [stem '_summary.csv']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);
fig = makeFigure(OUT, opt);
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summary, OUT.summaryFile);
    set(fig, 'PaperUnits', 'inches', ...
        'PaperPosition', [0 0 11.5 5.8], 'PaperSize', [11.5 5.8]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.summaryFile, OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end
end

function R = analyzeArea(residual, stimulus, role, opt)
assert(size(role, 1) == size(residual, 1) && ...
    size(role, 2) >= max(stimulus), 'Role and residual dimensions differ.');
nSites = size(residual, 1);
targetVariance = nan(nSites, 1);
distractorVariance = nan(nSites, 1);
nTarget = zeros(nSites, 1);
nDistractor = zeros(nSites, 1);
for site = 1:nSites
    trialRole = role(site, stimulus);
    target = trialRole == 1;
    distractor = trialRole == -1;
    nTarget(site) = nnz(target);
    nDistractor(site) = nnz(distractor);
    if nTarget(site) >= opt.MinTrialsPerRole
        targetVariance(site) = var(residual(site, target), 0, 2);
    end
    if nDistractor(site) >= opt.MinTrialsPerRole
        distractorVariance(site) = var(residual(site, distractor), 0, 2);
    end
end
eligible = isfinite(targetVariance) & targetVariance > 0 & ...
    isfinite(distractorVariance) & distractorVariance > 0;
assert(any(eligible), 'No site has valid target and distractor variance.');
targetVariance = targetVariance(eligible);
distractorVariance = distractorVariance(eligible);
logTarget = log(targetVariance);
logDistractor = log(distractorVariance);
logRatio = logDistractor - logTarget;
n = numel(logRatio);

bootstrapIndex = randi(n, n, opt.NumResamples);
bootstrapLogTarget = mean(logTarget(bootstrapIndex), 1)';
bootstrapLogDistractor = mean(logDistractor(bootstrapIndex), 1)';
bootstrapLogRatio = mean(logRatio(bootstrapIndex), 1)';
signFlip = 2 * (rand(opt.NumResamples, n) >= 0.5) - 1;
nullMean = mean(signFlip .* logRatio', 2);
observedMean = mean(logRatio);
pSignFlip = (1 + nnz(abs(nullMean) >= abs(observedMean))) / ...
    (opt.NumResamples + 1);

R = struct();
R.eligible = eligible;
R.nEligible = n;
R.nTargetTrials = nTarget(eligible);
R.nDistractorTrials = nDistractor(eligible);
R.medianTargetTrials = median(R.nTargetTrials);
R.medianDistractorTrials = median(R.nDistractorTrials);
R.targetVariance = targetVariance;
R.distractorVariance = distractorVariance;
R.logVarianceRatio = logRatio;
R.targetGeometricVariance = exp(mean(logTarget));
R.distractorGeometricVariance = exp(mean(logDistractor));
R.targetLogSEM = sampleSD(bootstrapLogTarget);
R.distractorLogSEM = sampleSD(bootstrapLogDistractor);
R.distractorTargetVarianceRatio = exp(observedMean);
R.meanLog2Ratio = observedMean / log(2);
R.semLog2Ratio = sampleSD(bootstrapLogRatio) / log(2);
R.logRatioCI = percentile(bootstrapLogRatio, [2.5 97.5]) / log(2);
R.pSignFlip = pSignFlip;
end

function roles = makeITRoles(cfg, sites, distanceThresholdPx)
data = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'ALLCOORDS', 'RTAB384');
localSites = sites - 768;
T = data.Tall_IT(1).T;
center = [double(T.x_px(localSites)), double(T.y_px(localSites))];
hasCenter = all(isfinite(center), 2) & center(:, 1) >= 1 & ...
    center(:, 1) <= 1024 & center(:, 2) >= 1 & center(:, 2) <= 768;
sampleIndex = nan(numel(sites), 1);
sampleIndex(hasCenter) = sub2ind([768 1024], ...
    round(center(hasCenter, 2)), round(center(hasCenter, 1)));
roles = zeros(numel(sites), numel(data.Tall_IT), 'int8');
fprintf('Reconstructing IT nearest-capsule roles.\n');
for stimulus = 1:numel(data.Tall_IT)
    [~, masks] = render_stim_with_masks2(data.ALLCOORDS, data.RTAB384, ...
        stimulus, 'ImageSize', [1024 768], 'DrawDots', false);
    distanceTarget = bwdist(masks.figArm);
    distanceDistractor = bwdist(masks.backArm);
    advantage = nan(numel(sites), 1);
    advantage(hasCenter) = distanceDistractor(sampleIndex(hasCenter)) - ...
        distanceTarget(sampleIndex(hasCenter));
    roles(advantage >= distanceThresholdPx, stimulus) = 1;
    roles(advantage <= -distanceThresholdPx, stimulus) = -1;
    if mod(stimulus, 48) == 0 || stimulus == numel(data.Tall_IT)
        fprintf('  IT geometry %d/%d stimuli.\n', stimulus, ...
            numel(data.Tall_IT));
    end
end
end

function fig = makeFigure(OUT, opt)
visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = figure('Color', 'w', 'Visible', visibility, ...
    'Position', [80 80 1500 720]);
targetColor = [0.84 0.25 0.12];
distractorColor = [0.10 0.39 0.70];
groupX = 1:3;

ax1 = subplot(1, 2, 1);
set(ax1, 'Position', [0.075 0.145 0.405 0.69]);
hold(ax1, 'on');
target = [OUT.result.targetGeometricVariance]';
distractor = [OUT.result.distractorGeometricVariance]';
targetSEM = [OUT.result.targetLogSEM]';
distractorSEM = [OUT.result.distractorLogSEM]';
values = [target distractor];
logSEM = [targetSEM distractorSEM];
offset = [-0.18 0.18];
colors = {targetColor, distractorColor};
handles = gobjects(1, 2);
for condition = 1:2
    x = groupX + offset(condition);
    handles(condition) = bar(ax1, x, values(:, condition), 0.32, ...
        'FaceColor', colors{condition}, 'EdgeColor', 'none');
    low = values(:, condition) - ...
        exp(log(values(:, condition)) - logSEM(:, condition));
    high = exp(log(values(:, condition)) + logSEM(:, condition)) - ...
        values(:, condition);
    errorbar(ax1, x, values(:, condition), low, high, 'k', ...
        'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 7);
end
set(ax1, 'YScale', 'log', 'XTick', groupX, ...
    'XTickLabel', cellstr(OUT.areaName));
ylabel(ax1, 'Geometric mean residual variance (MUA^2)');
title(ax1, 'Residual variance by RF role');
legend(ax1, handles, {'RF on target', 'RF on distractor'}, ...
    'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
styleAxes(ax1);

ax2 = subplot(1, 2, 2);
set(ax2, 'Position', [0.56 0.145 0.405 0.69]);
hold(ax2, 'on');
ratio = [OUT.result.meanLog2Ratio]';
ratioSEM = [OUT.result.semLog2Ratio]';
bar(ax2, groupX, ratio, 0.56, 'FaceColor', [0.42 0.42 0.42], ...
    'EdgeColor', 'none');
errorbar(ax2, groupX, ratio, ratioSEM, ratioSEM, 'k', ...
    'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 8);
for area = 1:3
    points = OUT.result(area).logVarianceRatio / log(2);
    jitter = linspace(-0.13, 0.13, numel(points))';
    [~, order] = sort(points);
    jittered = zeros(size(jitter));
    jittered(order) = jitter;
    scatter(ax2, area + jittered, points, 18, ...
        'MarkerFaceColor', [0.25 0.25 0.25], ...
        'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.42);
end
plot(ax2, [0.5 3.5], [0 0], ':', 'Color', [0.3 0.3 0.3], ...
    'HandleVisibility', 'off');
set(ax2, 'XTick', groupX, 'XTickLabel', cellstr(OUT.areaName));
ylabel(ax2, 'log_2 distractor/target variance');
title(ax2, 'Within-site distractor/target variance ratio');
styleAxes(ax2);
limits = ylim(ax2);
labelY = limits(2) - 0.045 * diff(limits);
for area = 1:3
    p = OUT.result(area).pSignFlip;
    color = [0.35 0.35 0.35];
    weight = 'normal';
    if p < 0.05
        color = [0.72 0.08 0.08];
        weight = 'bold';
    end
    text(ax2, area, labelY, formatPValue(p), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'Color', color, 'FontWeight', weight, 'FontSize', 9);
end

annotation(fig, 'textbox', [0.02 0.948 0.96 0.04], ...
    'String', ['Nilson exact-stimulus residual variance, 300-500 ms | ' ...
    'attention-selected sites'], 'HorizontalAlignment', 'center', ...
    'EdgeColor', 'none', 'FontSize', 15, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.04 0.014 0.92 0.045], ...
    'String', ['Error bars: paired site-bootstrap SEM. P-values: ' ...
    'two-sided sign-flip test of log(D/T), uncorrected. Minimum 20 trials ' ...
    'per RF role.'], 'HorizontalAlignment', 'center', 'EdgeColor', 'none', ...
    'FontSize', 9, 'Color', [0.25 0.25 0.25]);
end

function styleAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 11.5, ...
    'LineWidth', 1, 'YGrid', 'on', 'GridAlpha', 0.12, 'Layer', 'top', ...
    'XLim', [0.5 3.5]);
end

function label = formatPValue(p)
if p < 0.001
    label = 'p<0.001';
else
    label = sprintf('p=%.3f', p);
end
end

function value = sampleSD(x)
x = double(x(isfinite(x)));
average = mean(x);
value = sqrt(sum((x - average).^2) / (numel(x) - 1));
end

function q = percentile(x, requested)
x = sort(double(x(isfinite(x))));
assert(~isempty(x), 'Cannot compute a percentile of an empty vector.');
q = nan(size(requested));
for index = 1:numel(requested)
    position = 1 + (numel(x) - 1) * requested(index) / 100;
    lower = floor(position);
    upper = ceil(position);
    fraction = position - lower;
    q(index) = x(lower) * (1 - fraction) + x(upper) * fraction;
end
end
