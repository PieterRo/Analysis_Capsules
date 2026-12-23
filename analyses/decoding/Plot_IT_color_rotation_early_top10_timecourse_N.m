function OUT = Plot_IT_color_rotation_early_top10_timecourse_N(varargin)
%PLOT_IT_COLOR_ROTATION_EARLY_TOP10_TIMECOURSE_N Early color rotation in IT.

p = inputParser;
p.addParameter('GroupSize', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('DirectionWidthDeg', 60, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 180);
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
directionData = load(fullfile(cfg.resultsDir, ...
    'Color_direction_tuning_IT_respSNR0p7_N.mat'), 'OUT');
decoderData = load(fullfile(cfg.resultsDir, ...
    'Color_configuration_decoder_elastic_net_CV_IT_combined_respSNR0p7_N.mat'), ...
    'OUT');
responseData = load(fullfile(cfg.matDir, ...
    'Resp_capsules_N_d12.mat'), 'R');
snrData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
geometryData = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange');

E = directionData.OUT;
D = decoderData.OUT.IT;
R = responseData.R;
Rsnr = snrData.R;
sites = double(D.siteIndexGlobal(:));
localRows = sites - 768;
assert(all(localRows >= 1 & localRows <= 256) && ...
    numel(D.colorDirectionDegByQuartet) == 96, ...
    'Unexpected IT site mapping or color geometry.');
assert(all(double(Rsnr.timeWindows(2, :)) == [40 240]), ...
    'The expected early 40-240 ms response summary is absent.');

theta = double(D.colorDirectionDegByQuartet(:));
preference = double(E.early.preferredDirectionDeg(localRows));
amplitude = double(E.early.directionAmplitude(localRows));
mu = reshape(double(Rsnr.meanAct(sites, :, 2)), numel(sites), 384);
meanSq = reshape(double(Rsnr.meanSqAct(sites, :, 2)), numel(sites), 384);
variance = max(meanSq - mu.^2, 0);
nTrials = double(Rsnr.nTrials(:));

directionDprime = nan(numel(sites), 1);
nDirectionQuartets = zeros(numel(sites), 1);
for site = 1:numel(sites)
    signByQuartet = directionSigns(theta, preference(site), ...
        amplitude(site), opt.DirectionWidthDeg);
    [directionDprime(site), nDirectionQuartets(site)] = quartetDprime( ...
        mu(site, :), variance(site, :), nTrials, signByQuartet, 8);
end
validRows = find(isfinite(directionDprime));
[~, order] = sort(directionDprime(validRows), 'descend');
assert(numel(order) >= opt.GroupSize, ...
    'Fewer than %d sites have finite early direction d-prime.', opt.GroupSize);
rows = validRows(order(1:opt.GroupSize));

allITSites = double(geometryData.RFrange(:));
snr = compute_snr_per_color_region(Rsnr, geometryData.Tall_IT, allITSites);
[foundSNR, snrRows] = ismember(sites, allITSites);
assert(all(foundSNR), 'A selected IT site is absent from the SNR mapping.');
baseline = double(snr.muSpont(snrRows));
noiseSD = double(snr.sdSpont(snrRows));
assert(all(isfinite(baseline)) && all(isfinite(noiseSD) & noiseSD > 0), ...
    'The selected IT sites require finite spontaneous normalization.');
response = double(R.meanAct(sites, :, :));
response = (response - reshape(baseline, [], 1, 1)) ./ ...
    reshape(noiseSD, [], 1, 1);
timeMs = mean(double(R.timeWindows), 2);

nTimes = numel(timeMs);
yellowPreferred = nan(opt.GroupSize, nTimes);
purplePreferred = nan(opt.GroupSize, nTimes);
nQuartets = zeros(opt.GroupSize, 1);
for index = 1:opt.GroupSize
    row = rows(index);
    signByQuartet = directionSigns(theta, preference(row), ...
        amplitude(row), opt.DirectionWidthDeg);
    [yellowPreferred(index, :), purplePreferred(index, :), ...
        nQuartets(index)] = alignedColorTimeCourses( ...
        squeeze(response(row, :, :)), signByQuartet);
end

group = struct();
group.sites = sites(rows);
group.directionDprime = directionDprime(rows);
group.preferenceDeg = preference(rows);
group.nQuartets = nQuartets;
group.yellowPreferredBySite = yellowPreferred;
group.purplePreferredBySite = purplePreferred;
group.yellowPreferredMean = mean(yellowPreferred, 1, 'omitnan');
group.purplePreferredMean = mean(purplePreferred, 1, 'omitnan');
group.yellowPreferredSEM = std(yellowPreferred, 0, 1, 'omitnan') ./ ...
    sqrt(sum(isfinite(yellowPreferred), 1));
group.purplePreferredSEM = std(purplePreferred, 0, 1, 'omitnan') ./ ...
    sqrt(sum(isfinite(purplePreferred), 1));
group.differenceMean = mean(yellowPreferred - purplePreferred, 1, 'omitnan');

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
selectionWindow = [40 240];
fig = makeFigure(group, timeMs, selectionWindow, ...
    opt.DirectionWidthDeg, visibility);
pngFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_rotation_early40to240_top10_timecourse_N.png');
pdfFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_rotation_early40to240_top10_timecourse_N.pdf');
saveFigure(fig, pngFile, pdfFile);
close(fig);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.timeMs = timeMs;
OUT.selectionWindow = selectionWindow;
OUT.groupSize = opt.GroupSize;
OUT.directionWidthDeg = opt.DirectionWidthDeg;
OUT.group = group;
OUT.selectionDefinition = ['Largest preference-aligned color-direction ' ...
    'd-primes calculated in 40-240 ms. Preferred color direction is ' ...
    'fitted in the same early window. No proximity or cross-validation ' ...
    'criterion is used.'];
OUT.responseDefinition = ['Yellow-at-preferred-direction versus purple-' ...
    'at-preferred-direction response in spontaneous-SD units. Target ' ...
    'status is balanced within color configuration and quartets are ' ...
    'averaged equally within site. Figure bands are SEM across sites.'];
OUT.pngFile = pngFile;
OUT.pdfFile = pdfFile;
OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_rotation_early40to240_top10_timecourse_N.mat');
save(OUT.resultFile, 'OUT');

windowMask = timeMs >= selectionWindow(1) & timeMs <= selectionWindow(2);
fprintf('Top early color-rotation sites:');
fprintf(' %d', group.sites);
fprintf('\nEarly direction d-prime:');
fprintf(' %.3f', group.directionDprime);
fprintf(['\nEarly direction d-prime range %.3f to %.3f; median eligible ' ...
    'quartets %.1f; 40-240 ms preferred-minus-opposite %.3f ' ...
    'spontaneous SD.\n'], min(group.directionDprime), ...
    max(group.directionDprime), median(group.nQuartets), ...
    mean(group.differenceMean(windowMask), 'omitnan'));
fprintf('Saved %s\nSaved %s\n', pngFile, pdfFile);
end

function signByQuartet = directionSigns(theta, preference, amplitude, width)
signByQuartet = zeros(numel(theta), 1);
if ~(isfinite(preference) && isfinite(amplitude) && amplitude > 0)
    return;
end
errorDeg = angleDifference(theta, preference);
signByQuartet(abs(errorDeg) <= width / 2) = 1;
signByQuartet(abs(abs(errorDeg) - 180) <= width / 2) = -1;
end

function [dprime, nQuartets] = quartetDprime( ...
        mu, variance, nTrials, signByQuartet, minimumQuartets)
delta = nan(numel(signByQuartet), 1);
pooledVariance = nan(numel(signByQuartet), 1);
for quartet = find(signByQuartet(:) ~= 0)'
    members = quartetMembers(quartet);
    if any(nTrials(members) < 4) || any(~isfinite(mu(members))) || ...
            any(~isfinite(variance(members)))
        continue;
    end
    pairA = members([1 4]);
    pairB = members([2 3]);
    if signByQuartet(quartet) > 0
        preferred = pairA;
        opposite = pairB;
    else
        preferred = pairB;
        opposite = pairA;
    end
    delta(quartet) = mean(mu(preferred)) - mean(mu(opposite));
    pooledVariance(quartet) = 0.5 * ...
        (mean(variance(preferred)) + mean(variance(opposite)));
end
use = isfinite(delta) & isfinite(pooledVariance);
nQuartets = nnz(use);
dprime = NaN;
if nQuartets >= minimumQuartets
    denominator = sqrt(mean(pooledVariance(use)));
    if denominator > 0
        dprime = mean(delta(use)) / denominator;
    end
end
end

function [yellowMean, purpleMean, nQuartets] = ...
        alignedColorTimeCourses(response, signByQuartet)
nTimes = size(response, 2);
yellowByQuartet = nan(numel(signByQuartet), nTimes);
purpleByQuartet = nan(numel(signByQuartet), nTimes);
for quartet = find(signByQuartet(:) ~= 0)'
    members = quartetMembers(quartet);
    pairA = members([1 4]);
    pairB = members([2 3]);
    if signByQuartet(quartet) > 0
        yellowStimuli = pairA;
        purpleStimuli = pairB;
    else
        yellowStimuli = pairB;
        purpleStimuli = pairA;
    end
    yellowByQuartet(quartet, :) = ...
        mean(response(yellowStimuli, :), 1, 'omitnan');
    purpleByQuartet(quartet, :) = ...
        mean(response(purpleStimuli, :), 1, 'omitnan');
end
validQuartet = any(isfinite(yellowByQuartet), 2) & ...
    any(isfinite(purpleByQuartet), 2);
nQuartets = nnz(validQuartet);
yellowMean = mean(yellowByQuartet(validQuartet, :), 1, 'omitnan');
purpleMean = mean(purpleByQuartet(validQuartet, :), 1, 'omitnan');
end

function fig = makeFigure(group, timeMs, selectionWindow, ...
        directionWidthDeg, visibility)
fig = figure('Color', 'w', 'Position', [100 80 1000 760], ...
    'Visible', visibility);
ax = axes('Parent', fig, 'Position', [0.12 0.19 0.83 0.66]);
allValues = [group.yellowPreferredMean + group.yellowPreferredSEM, ...
    group.yellowPreferredMean - group.yellowPreferredSEM, ...
    group.purplePreferredMean + group.purplePreferredSEM, ...
    group.purplePreferredMean - group.purplePreferredSEM];
yLimits = [min(allValues) max(allValues)];
padding = max(0.15, 0.08 * diff(yLimits));
yLimits = yLimits + [-padding padding];

hold(ax, 'on');
stimulusPatch = patch(ax, [0 500 500 0], ...
    [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], ...
    [0.94 0.95 0.95], 'EdgeColor', 'none');
stimulusPatch.FaceAlpha = 0.55;
selectionPatch = patch(ax, ...
    [selectionWindow(1) selectionWindow(2) selectionWindow(2) selectionWindow(1)], ...
    [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], ...
    [0.99 0.94 0.78], 'EdgeColor', 'none');
selectionPatch.FaceAlpha = 0.60;

yellow = [0.91 0.67 0.03];
purple = [0.48 0.25 0.65];
drawBand(ax, timeMs, group.yellowPreferredMean, ...
    group.yellowPreferredSEM, yellow);
drawBand(ax, timeMs, group.purplePreferredMean, ...
    group.purplePreferredSEM, purple);
yellowLine = plot(ax, timeMs, group.yellowPreferredMean, '-', ...
    'Color', yellow, 'LineWidth', 3.0);
purpleLine = plot(ax, timeMs, group.purplePreferredMean, '-', ...
    'Color', purple, 'LineWidth', 3.0);
plot(ax, [0 0], yLimits, '-', 'Color', [0.25 0.27 0.28], ...
    'LineWidth', 1.1);
set(ax, 'XLim', [timeMs(1) timeMs(end)], 'YLim', yLimits, ...
    'FontSize', 13, 'LineWidth', 1.0, 'Box', 'off', 'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.15;
xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', 14);
ylabel(ax, 'Response (spontaneous SD)', 'FontSize', 14);
title(ax, sprintf(['Highest early color-rotation d-prime (N=%d)\n' ...
    '40-240 ms direction d'' %.3f-%.3f | rotation only'], ...
    numel(group.sites), min(group.directionDprime), ...
    max(group.directionDprime)), 'FontSize', 16, 'FontWeight', 'bold');
legend(ax, [yellowLine purpleLine], ...
    {'Yellow at preferred direction', 'Purple at preferred direction'}, ...
    'Location', 'northwest', 'FontSize', 12, 'Box', 'off');

annotation(fig, 'textbox', [0.08 0.91 0.84 0.055], ...
    'String', ['Nilson IT: early-window rotation-only color ' ...
    'time course'], 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 21, ...
    'FontWeight', 'bold');
annotation(fig, 'textbox', [0.08 0.035 0.84 0.075], ...
    'String', sprintf(['Sites and preferred directions are determined ' ...
    'from 40-240 ms. Conditions place yellow versus purple within ' ...
    '+/-%g deg of the preferred direction. Target status is balanced; ' ...
    'shading = SEM across sites; no proximity information and no ' ...
    'cross-validation.'], directionWidthDeg / 2), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 12, 'Color', [0.25 0.28 0.29]);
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

function difference = angleDifference(angleDeg, referenceDeg)
difference = mod(angleDeg - referenceDeg + 180, 360) - 180;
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
