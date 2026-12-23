function OUT = Plot_IT_color_rotation_top10_timecourse_N(varargin)
%PLOT_IT_COLOR_ROTATION_TOP10_TIMECOURSE_N Rotation-only IT color response.

p = inputParser;
p.addParameter('GroupSize', 10, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
summaryData = load(fullfile(cfg.repoRoot, 'results', ...
    'Color_dprime_V1_V4_IT_N.mat'), 'OUT');
decoderData = load(fullfile(cfg.resultsDir, ...
    'Color_configuration_decoder_elastic_net_CV_IT_combined_respSNR0p7_N.mat'), ...
    'OUT');
responseData = load(fullfile(cfg.matDir, ...
    'Resp_capsules_N_d12.mat'), 'R');
snrData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
geometryData = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange');

C = summaryData.OUT;
D = decoderData.OUT.IT;
R = responseData.R;
sites = double(D.siteIndexGlobal(:));
directionDprime = double(C.ITDirectionDprime(:));
proximityDprime = double(C.ITProximityDprime(:));
assert(numel(sites) == numel(directionDprime) && ...
    numel(D.colorDirectionDegByQuartet) == 96, ...
    'The corrected color summary and IT decoder site lists differ.');
assert(size(R.meanAct, 2) == 384 && ...
    size(R.meanAct, 3) == size(R.timeWindows, 1), ...
    'Unexpected dimensions in Resp_capsules_N_d12.mat.');

directionIsSelected = isfinite(directionDprime) & ...
    (~isfinite(proximityDprime) | directionDprime >= proximityDprime);
candidateRows = find(directionIsSelected);
[~, order] = sort(directionDprime(candidateRows), 'descend');
assert(numel(order) >= opt.GroupSize, ...
    'Fewer than %d IT sites have selected direction color d-prime.', ...
    opt.GroupSize);
rows = candidateRows(order(1:opt.GroupSize));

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
timeMs = mean(double(R.timeWindows), 2);
theta = double(D.colorDirectionDegByQuartet(:));
preference = double(D.fullDataDirectionPreferenceDeg(:));
directionWidthDeg = double(C.directionWidthDeg);

nTimes = numel(timeMs);
yellowPreferred = nan(opt.GroupSize, nTimes);
purplePreferred = nan(opt.GroupSize, nTimes);
nQuartets = zeros(opt.GroupSize, 1);
for index = 1:opt.GroupSize
    row = rows(index);
    errorDeg = angleDifference(theta, preference(row));
    signByQuartet = zeros(96, 1);
    signByQuartet(abs(errorDeg) <= directionWidthDeg / 2) = 1;
    signByQuartet(abs(abs(errorDeg) - 180) <= ...
        directionWidthDeg / 2) = -1;
    [yellowPreferred(index, :), purplePreferred(index, :), ...
        nQuartets(index)] = alignedColorTimeCourses( ...
        squeeze(response(row, :, :)), signByQuartet);
end

group = struct();
group.sites = sites(rows);
group.directionDprime = directionDprime(rows);
group.proximityDprime = proximityDprime(rows);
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
fig = makeFigure(group, timeMs, directionWidthDeg, visibility);
pngFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_rotation_top10_timecourse_N.png');
pdfFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_rotation_top10_timecourse_N.pdf');
saveFigure(fig, pngFile, pdfFile);
close(fig);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.timeMs = timeMs;
OUT.groupSize = opt.GroupSize;
OUT.directionWidthDeg = directionWidthDeg;
OUT.group = group;
OUT.selectionDefinition = ['Largest color-direction d-primes among IT ' ...
    'sites for which direction d-prime is at least as large as the ' ...
    'available color-proximity d-prime. No cross-validation criterion.'];
OUT.responseDefinition = ['Yellow-at-preferred-direction versus purple-' ...
    'at-preferred-direction response in spontaneous-SD units. Target ' ...
    'status is balanced by averaging the two corresponding stimuli in ' ...
    'each color configuration, then quartets are averaged equally within ' ...
    'site. Figure bands are SEM across sites.'];
OUT.pngFile = pngFile;
OUT.pdfFile = pdfFile;
OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_rotation_top10_timecourse_N.mat');
save(OUT.resultFile, 'OUT');

late = timeMs >= 300 & timeMs <= 500;
fprintf('Top color-rotation sites:');
fprintf(' %d', group.sites);
fprintf('\nDirection d-prime:');
fprintf(' %.3f', group.directionDprime);
fprintf(['\nDirection d-prime range %.3f to %.3f; median eligible ' ...
    'quartets %.1f; late preferred-minus-opposite %.3f spontaneous SD.\n'], ...
    min(group.directionDprime), max(group.directionDprime), ...
    median(group.nQuartets), mean(group.differenceMean(late), 'omitnan'));
fprintf('Saved %s\nSaved %s\n', pngFile, pdfFile);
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

function fig = makeFigure(group, timeMs, directionWidthDeg, visibility)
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
latePatch = patch(ax, [300 500 500 300], ...
    [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], ...
    [0.99 0.94 0.78], 'EdgeColor', 'none');
latePatch.FaceAlpha = 0.55;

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
title(ax, sprintf(['Highest color-rotation d-prime (N=%d)\n' ...
    'direction d'' %.3f-%.3f | rotation only'], numel(group.sites), ...
    min(group.directionDprime), max(group.directionDprime)), ...
    'FontSize', 16, 'FontWeight', 'bold');
legend(ax, [yellowLine purpleLine], ...
    {'Yellow at preferred direction', 'Purple at preferred direction'}, ...
    'Location', 'northwest', 'FontSize', 12, 'Box', 'off');

annotation(fig, 'textbox', [0.08 0.91 0.84 0.055], ...
    'String', ['Nilson IT: rotation-only color-configuration ' ...
    'time course'], 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 21, ...
    'FontWeight', 'bold');
annotation(fig, 'textbox', [0.08 0.035 0.84 0.075], ...
    'String', sprintf(['Ten largest direction color d-primes for which ' ...
    'direction is the selected color measure. Conditions place yellow ' ...
    'versus purple within +/-%g deg of the site-preferred direction. ' ...
    'Target status is balanced; shading = SEM across sites; no proximity ' ...
    'information and no cross-validation.'], directionWidthDeg / 2), ...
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
