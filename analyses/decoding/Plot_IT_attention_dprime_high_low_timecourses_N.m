function OUT = Plot_IT_attention_dprime_high_low_timecourses_N(varargin)
%PLOT_IT_ATTENTION_DPRIME_HIGH_LOW_TIMECOURSES_N Aligned IT T/D responses.

p = inputParser;
p.addParameter('GroupSize', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
summaryData = load(fullfile(cfg.repoRoot, 'results', ...
    'Attention_dprime_rotational_proximity_IT_N.mat'), 'OUT');
decoderData = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_IT_combined_nearestCurve_respSNR0p7_N.mat'), ...
    'OUT');
responseData = load(fullfile(cfg.matDir, ...
    'Resp_capsules_N_d12.mat'), 'R');
snrData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
geometryData = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange');

A = summaryData.OUT;
D = decoderData.OUT.IT;
R = responseData.R;
sites = double(A.globalSites(:));
assert(isequal(sites, double(D.siteIndexGlobal(:))), ...
    'IT site order differs between the d-prime summary and decoder.');
assert(all(isfinite(A.selectedAttentionDprime)), ...
    'All selected attention d-primes should be finite.');
assert(size(R.meanAct, 2) == 384 && ...
    size(R.meanAct, 3) == size(R.timeWindows, 1), ...
    'Unexpected dimensions in Resp_capsules_N_d12.mat.');

timeMs = mean(double(R.timeWindows), 2);
allITSites = double(geometryData.RFrange(:));
snr = compute_snr_per_color_region( ...
    snrData.R, geometryData.Tall_IT, allITSites);
[foundSNR, snrRows] = ismember(sites, allITSites);
assert(all(foundSNR), 'A selected IT site is absent from the SNR mapping.');
baseline = double(snr.muSpont(snrRows));
noiseSD = double(snr.sdSpont(snrRows));
assert(all(isfinite(baseline)) && all(isfinite(noiseSD) & noiseSD > 0), ...
    'The selected IT sites require finite spontaneous normalization.');
response = double(R.meanAct(sites, :, :));
response = (response - reshape(baseline, [], 1, 1)) ./ ...
    reshape(noiseSD, [], 1, 1);

dprime = double(A.selectedAttentionDprime(:));
[~, order] = sort(dprime, 'descend');
highRows = order(1:opt.GroupSize);
lowRows = order(end-opt.GroupSize+1:end);
high = buildGroup('Highest attention d-prime', highRows, ...
    A, D, response, sites, timeMs);
low = buildGroup('Lowest attention d-prime', lowRows, ...
    A, D, response, sites, timeMs);
rotationIsSelected = isfinite(A.rotationalDprime) & ...
    (~isfinite(A.proximityDprime) | ...
    A.rotationalDprime >= A.proximityDprime);
rotationRows = find(rotationIsSelected);
[~, rotationOrder] = sort(double(A.rotationalDprime(rotationRows)), ...
    'descend');
topRotationRows = rotationRows(rotationOrder(1:10));
topRotation = buildGroup('Highest rotation d-prime', topRotationRows, ...
    A, D, response, sites, timeMs);
assert(topRotation.nRotation == 10 && topRotation.nProximity == 0, ...
    'The rotation-only group unexpectedly contains a proximity site.');

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = makeFigure(high, low, timeMs, visibility);
pngFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_attention_dprime_high_low20_TD_timecourses_N.png');
pdfFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_attention_dprime_high_low20_TD_timecourses_N.pdf');
saveFigure(fig, pngFile, pdfFile);
close(fig);
rotationFig = makeRotationFigure(topRotation, timeMs, visibility);
rotationPng = fullfile(cfg.repoRoot, 'results', ...
    'IT_attention_rotation_top10_TD_timecourse_N.png');
rotationPdf = fullfile(cfg.repoRoot, 'results', ...
    'IT_attention_rotation_top10_TD_timecourse_N.pdf');
saveFigure(rotationFig, rotationPng, rotationPdf);
close(rotationFig);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.groupSize = opt.GroupSize;
OUT.timeMs = timeMs;
OUT.high = high;
OUT.low = low;
OUT.topRotation = topRotation;
OUT.directionWidthDeg = double(A.directionWidthDeg);
OUT.distanceAdvantageDeg = double(A.distanceAdvantageDeg);
OUT.selectionDefinition = ['Sites are ranked by the maximum available ' ...
    'preference-aligned rotation or proximity attention d-prime. No ' ...
    'cross-validation or cross-validated R-squared criterion is used.'];
OUT.alignmentDefinition = ['Rotation uses target directions within ' ...
    'plus/minus 30 degrees of the preferred axis versus the opposite ' ...
    'axis. Proximity uses quartets with at least a 3-degree target-versus-' ...
    'distractor nearest-curve distance advantage, aligned to the fitted ' ...
    'site preference. The two color variants are averaged within each ' ...
    'condition, then quartets are averaged equally within site.'];
OUT.responseDefinition = ['Mean normMUA in spontaneous-SD units. Figure ' ...
    'bands are SEM across sites; site is the unit of averaging.'];
OUT.pngFile = pngFile;
OUT.pdfFile = pdfFile;
OUT.rotationPng = rotationPng;
OUT.rotationPdf = rotationPdf;
OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_attention_dprime_high_low20_TD_timecourses_N.mat');
save(OUT.resultFile, 'OUT');

printGroup(high);
printGroup(low);
printGroup(topRotation);
fprintf('Saved %s\nSaved %s\nSaved %s\nSaved %s\n', ...
    pngFile, pdfFile, rotationPng, rotationPdf);
end

function group = buildGroup(name, rows, A, D, response, sites, timeMs)
nSites = numel(rows);
nTimes = numel(timeMs);
target = nan(nSites, nTimes);
distractor = nan(nSites, nTimes);
mechanism = strings(nSites, 1);
nQuartets = zeros(nSites, 1);
for index = 1:nSites
    row = rows(index);
    [signByQuartet, mechanism(index)] = preferenceSign(A, D, row);
    [target(index, :), distractor(index, :), nQuartets(index)] = ...
        alignedTimeCourses(squeeze(response(row, :, :)), signByQuartet);
end

group = struct();
group.name = name;
group.rows = rows;
group.sites = sites(rows);
group.dprime = double(A.selectedAttentionDprime(rows));
group.rotationalDprime = double(A.rotationalDprime(rows));
group.proximityDprime = double(A.proximityDprime(rows));
group.mechanism = mechanism;
group.nQuartets = nQuartets;
group.targetBySite = target;
group.distractorBySite = distractor;
group.targetMean = mean(target, 1, 'omitnan');
group.distractorMean = mean(distractor, 1, 'omitnan');
group.targetSEM = std(target, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(target), 1));
group.distractorSEM = std(distractor, 0, 1, 'omitnan') ./ ...
    sqrt(sum(isfinite(distractor), 1));
group.differenceMean = mean(target - distractor, 1, 'omitnan');
group.nRotation = nnz(mechanism == "rotation");
group.nProximity = nnz(mechanism == "proximity");
end

function [signByQuartet, mechanism] = preferenceSign(A, D, site)
nQuartets = numel(D.targetDirectionDegByQuartet);
rotation = double(A.rotationalDprime(site));
proximity = double(A.proximityDprime(site));
useProximity = isfinite(proximity) && ...
    (~isfinite(rotation) || proximity > rotation);
signByQuartet = zeros(nQuartets, 1);
if useProximity
    mechanism = "proximity";
    coefficient = double(A.proximityCoefficient(site));
    advantage = double(D.proximityAdvantageBySiteQuartet(site, :))';
    use = isfinite(advantage) & ...
        abs(advantage) >= double(A.distanceAdvantagePx);
    signByQuartet(use) = sign(coefficient .* advantage(use));
else
    mechanism = "rotation";
    errorDeg = angleDifference(double(D.targetDirectionDegByQuartet(:)), ...
        double(A.directionPreferenceDeg(site)));
    signByQuartet(abs(errorDeg) <= double(A.directionWidthDeg) / 2) = 1;
    signByQuartet(abs(abs(errorDeg) - 180) <= ...
        double(A.directionWidthDeg) / 2) = -1;
end
end

function [targetMean, distractorMean, nQuartets] = ...
        alignedTimeCourses(response, signByQuartet)
nTimes = size(response, 2);
targetByQuartet = nan(numel(signByQuartet), nTimes);
distractorByQuartet = nan(numel(signByQuartet), nTimes);
for quartet = find(signByQuartet(:) ~= 0)'
    members = quartetMembers(quartet);
    pairA = members([1 3]);
    pairB = members([2 4]);
    if signByQuartet(quartet) > 0
        targetStimuli = pairA;
        distractorStimuli = pairB;
    else
        targetStimuli = pairB;
        distractorStimuli = pairA;
    end
    targetByQuartet(quartet, :) = ...
        mean(response(targetStimuli, :), 1, 'omitnan');
    distractorByQuartet(quartet, :) = ...
        mean(response(distractorStimuli, :), 1, 'omitnan');
end
validQuartet = any(isfinite(targetByQuartet), 2) & ...
    any(isfinite(distractorByQuartet), 2);
nQuartets = nnz(validQuartet);
targetMean = mean(targetByQuartet(validQuartet, :), 1, 'omitnan');
distractorMean = mean(distractorByQuartet(validQuartet, :), 1, 'omitnan');
end

function difference = angleDifference(angleDeg, referenceDeg)
difference = mod(angleDeg - referenceDeg + 180, 360) - 180;
end

function fig = makeFigure(high, low, timeMs, visibility)
fig = figure('Color', 'w', 'Position', [60 100 1560 700], ...
    'Visible', visibility);
layout = tiledlayout(fig, 1, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
layout.OuterPosition = [0.045 0.14 0.92 0.75];
groups = {high, low};
allValues = [high.targetMean + high.targetSEM, ...
    high.targetMean - high.targetSEM, ...
    high.distractorMean + high.distractorSEM, ...
    high.distractorMean - high.distractorSEM, ...
    low.targetMean + low.targetSEM, low.targetMean - low.targetSEM, ...
    low.distractorMean + low.distractorSEM, ...
    low.distractorMean - low.distractorSEM];
yLimits = [min(allValues) max(allValues)];
padding = max(0.15, 0.08 * diff(yLimits));
yLimits = yLimits + [-padding padding];
for index = 1:2
    ax = nexttile(layout);
    plotGroup(ax, groups{index}, timeMs, yLimits);
end

sgtitle(fig, ['Nilson IT: target versus distractor at each site''s ' ...
    'preferred attentional relation'], 'FontSize', 21, ...
    'FontWeight', 'bold');
annotation(fig, 'textbox', [0.07 0.025 0.86 0.07], ...
    'String', ['Rotation: target direction within +/-30 deg of the fitted ' ...
    'preferred axis; proximity: >=3 deg nearest-curve distance advantage. ' ...
    'Color variants and eligible quartets are averaged equally within ' ...
    'site. Shading = SEM across 20 sites. Descriptive analysis; no ' ...
    'cross-validation.'], 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 12, ...
    'Color', [0.25 0.28 0.29]);
end

function fig = makeRotationFigure(group, timeMs, visibility)
fig = figure('Color', 'w', 'Position', [100 80 1000 760], ...
    'Visible', visibility);
ax = axes('Parent', fig, 'Position', [0.12 0.19 0.83 0.66]);
allValues = [group.targetMean + group.targetSEM, ...
    group.targetMean - group.targetSEM, ...
    group.distractorMean + group.distractorSEM, ...
    group.distractorMean - group.distractorSEM];
yLimits = [min(allValues) max(allValues)];
padding = max(0.15, 0.08 * diff(yLimits));
yLimits = yLimits + [-padding padding];
plotGroup(ax, group, timeMs, yLimits);
annotation(fig, 'textbox', [0.08 0.91 0.84 0.055], ...
    'String', ['Nilson IT: rotation-only target versus distractor ' ...
    'time course'], 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 21, ...
    'FontWeight', 'bold');
annotation(fig, 'textbox', [0.08 0.035 0.84 0.075], ...
    'String', ['Ten largest rotation d-primes among sites for which ' ...
    'rotation is the selected attention measure. T and D are aligned ' ...
    'using only target directions within +/-30 deg of the preferred ' ...
    'axis and the opposite axis. Shading = SEM across sites; no ' ...
    'proximity information and no cross-validation.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 12, 'Color', [0.25 0.28 0.29]);
end

function plotGroup(ax, group, timeMs, yLimits)
hold(ax, 'on');
stimulusPatch = patch(ax, [0 500 500 0], ...
    [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], ...
    [0.94 0.95 0.95], 'EdgeColor', 'none');
stimulusPatch.FaceAlpha = 0.55;
latePatch = patch(ax, [300 500 500 300], ...
    [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], ...
    [0.99 0.94 0.78], 'EdgeColor', 'none');
latePatch.FaceAlpha = 0.55;

targetColor = [0.82 0.22 0.13];
distractorColor = [0.16 0.43 0.55];
drawBand(ax, timeMs, group.targetMean, group.targetSEM, targetColor);
drawBand(ax, timeMs, group.distractorMean, group.distractorSEM, ...
    distractorColor);
targetLine = plot(ax, timeMs, group.targetMean, '-', ...
    'Color', targetColor, 'LineWidth', 3.0);
distractorLine = plot(ax, timeMs, group.distractorMean, '-', ...
    'Color', distractorColor, 'LineWidth', 3.0);
plot(ax, [0 0], yLimits, '-', 'Color', [0.25 0.27 0.28], ...
    'LineWidth', 1.1);
set(ax, 'XLim', [timeMs(1) timeMs(end)], 'YLim', yLimits, ...
    'FontSize', 13, 'LineWidth', 1.0, 'Box', 'off', ...
    'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.15;
xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', 14);
ylabel(ax, 'Response (spontaneous SD)', 'FontSize', 14);
title(ax, sprintf(['%s (N=%d)\nd'' %.3f-%.3f | ' ...
    '%d rotation, %d proximity'], group.name, numel(group.sites), ...
    min(group.dprime), ...
    max(group.dprime), group.nRotation, group.nProximity), ...
    'FontSize', 16, 'FontWeight', 'bold');
legend(ax, [targetLine distractorLine], ...
    {'T at preferred relation', 'D at preferred relation'}, ...
    'Location', 'northwest', 'FontSize', 12, 'Box', 'off');
end

function drawBand(ax, x, average, sem, color)
use = isfinite(x) & isfinite(average(:)) & isfinite(sem(:));
xUse = x(use);
upper = average(use)' + sem(use)';
lower = average(use)' - sem(use)';
band = fill(ax, [xUse; flipud(xUse)], [upper; flipud(lower)], ...
    color, 'EdgeColor', 'none');
band.FaceAlpha = 0.18;
end

function saveFigure(fig, pngFile, pdfFile)
set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 13.5 6.2], ...
    'PaperSize', [13.5 6.2]);
print(fig, pngFile, '-dpng', '-r180');
print(fig, pdfFile, '-dpdf', '-painters');
end

function printGroup(group)
late = false(size(group.targetMean));
% The stored time axis is copied into the caller output; summarize T-D over
% the same 300-500 ms bins using the final 20 samples (10-ms bins).
late(max(1, numel(late)-19):end) = true;
fprintf(['%s: d-prime %.3f to %.3f; rotation %d, proximity %d; ' ...
    'median eligible quartets %.1f; late T-D %.3f spontaneous SD.\n'], ...
    group.name, min(group.dprime), max(group.dprime), ...
    group.nRotation, group.nProximity, median(group.nQuartets), ...
    mean(group.differenceMean(late), 'omitnan'));
end

function members = quartetMembers(quartet)
block = floor((quartet - 1) / 2);
if mod(quartet, 2) == 1
    offsets = [1 2 5 6];
else
    offsets = [3 4 7 8];
end
members = 8 * block + offsets;
end
