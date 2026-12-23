function OUT = Validate_IT_color_attention_dprime_N(varargin)
%VALIDATE_IT_COLOR_ATTENTION_DPRIME_N Inspect corrected IT d-prime measures.

p = inputParser;
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.addParameter('GroupSize', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
colorSummary = load(fullfile(cfg.repoRoot, 'results', ...
    'Color_dprime_V1_V4_IT_N.mat'), 'OUT');
attentionSummary = load(fullfile(cfg.repoRoot, 'results', ...
    'Attention_dprime_rotational_proximity_IT_N.mat'), 'OUT');
colorDecoder = load(fullfile(cfg.resultsDir, ...
    'Color_configuration_decoder_elastic_net_CV_IT_combined_respSNR0p7_N.mat'), ...
    'OUT');
attentionDecoder = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_IT_combined_nearestCurve_respSNR0p7_N.mat'), ...
    'OUT');
directionProfiles = load(fullfile(cfg.resultsDir, ...
    'Color_direction_tuning_IT_respSNR0p7_N.mat'), 'OUT');
responseData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
geometryData = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange');
calibration = load(fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat'), 'pixperdeg');

C = colorSummary.OUT;
A = attentionSummary.OUT;
CD = colorDecoder.OUT.IT;
AD = attentionDecoder.OUT.IT;
DP = directionProfiles.OUT;
itSites = double(A.globalSites(:));
assert(isequal(itSites, double(C.globalSites(C.globalSites >= 769))) && ...
    isequal(itSites, double(CD.siteIndexGlobal(:))) && ...
    isequal(itSites, double(AD.siteIndexGlobal(:))) && ...
    isequal(itSites, double(DP.siteIndexGlobal(:))), ...
    'IT site order differs between corrected summaries and decoders.');
assert(all(isfinite(C.ITSelectedDprime)) && ...
    all(isfinite(A.selectedAttentionDprime)), ...
    'The corrected IT measures should retain every site.');

visibility = 'off';
if opt.Visible
    visibility = 'on';
end

colorProfiles = selectColorProfiles(C, CD, DP, itSites, ...
    double(calibration.pixperdeg));
[colorFig, colorLimits] = makeColorFigure(colorProfiles, visibility);
colorPng = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_dprime_high_low_examples_N.png');
colorPdf = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_dprime_high_low_examples_N.pdf');
saveFigure(colorFig, colorPng, colorPdf, [13.5 13.0]);

allITSites = double(geometryData.RFrange(:));
snrAll = compute_snr_per_color_region( ...
    responseData.R, geometryData.Tall_IT, allITSites);
[foundSNR, snrRows] = ismember(itSites, allITSites);
assert(all(foundSNR), 'A selected IT site is absent from the SNR mapping.');
lateResponse = reshape(double(responseData.R.meanAct(itSites, :, 3)), ...
    numel(itSites), 384);
normalizedLate = (lateResponse - double(snrAll.muSpont(snrRows))) ./ ...
    double(snrAll.sdSpont(snrRows));
assert(all(isfinite(normalizedLate(:))), ...
    'The IT stimulus-response summary contains non-finite values.');
attentionGroups = buildAttentionGroups( ...
    A, AD, normalizedLate, itSites, opt.GroupSize);
attentionFig = makeAttentionFigure(attentionGroups, visibility);
attentionPng = fullfile(cfg.repoRoot, 'results', ...
    'IT_attention_dprime_top_bottom20_target_distractor_N.png');
attentionPdf = fullfile(cfg.repoRoot, 'results', ...
    'IT_attention_dprime_top_bottom20_target_distractor_N.pdf');
saveFigure(attentionFig, attentionPng, attentionPdf, [14.0 7.5]);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.colorProfiles = colorProfiles;
OUT.colorYLimits = colorLimits;
OUT.attentionGroups = attentionGroups;
OUT.colorPng = colorPng;
OUT.colorPdf = colorPdf;
OUT.attentionPng = attentionPng;
OUT.attentionPdf = attentionPdf;
OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_color_attention_dprime_validation_N.mat');
save(OUT.resultFile, 'OUT');
OUT.colorFigure = colorFig;
OUT.attentionFigure = attentionFig;

fprintf('Color examples high: %d %.3f; %d %.3f.\n', ...
    colorProfiles(1).site, colorProfiles(1).selectedDprime, ...
    colorProfiles(2).site, colorProfiles(2).selectedDprime);
fprintf('Color examples low: %d %.3f; %d %.3f.\n', ...
    colorProfiles(3).site, colorProfiles(3).selectedDprime, ...
    colorProfiles(4).site, colorProfiles(4).selectedDprime);
fprintf('Attention top %d d-prime range %.3f to %.3f.\n', ...
    opt.GroupSize, min(attentionGroups.high.dprime), ...
    max(attentionGroups.high.dprime));
fprintf('Attention bottom %d d-prime range %.3f to %.3f.\n', ...
    opt.GroupSize, min(attentionGroups.low.dprime), ...
    max(attentionGroups.low.dprime));
fprintf('Saved %s\nSaved %s\n', colorPdf, attentionPdf);
end

function profiles = selectColorProfiles(C, D, DP, sites, pixelsPerDegree)
score = abs(double(C.ITSelectedDprime(:)));
[~, order] = sort(score, 'descend');
selectedRows = [order(1:2); order(end-1:end)];
group = {'High #1', 'High #2', 'Low #2', 'Low #1'};
empty = struct('site', [], 'group', '', 'selectedDprime', [], ...
    'directionDprime', [], 'proximityDprime', [], ...
    'selectedMechanism', '', 'directionX', [], 'proximityX', [], ...
    'responseDifference', []);
profiles = repmat(empty, 4, 1);

for index = 1:4
    row = selectedRows(index);
    responseDifference = quartetResponseDifference(DP, row);
    directionDprime = double(C.ITDirectionDprime(row));
    proximityDprime = double(C.ITProximityDprime(row));
    selectedMechanism = 'direction';
    if isfinite(proximityDprime) && ...
            (~isfinite(directionDprime) || proximityDprime > directionDprime)
        selectedMechanism = 'proximity';
    end
    directionX = angleDifference( ...
        double(D.colorDirectionDegByQuartet(:)), ...
        double(D.fullDataDirectionPreferenceDeg(row)));
    proximityX = double(D.localColorContrastBySiteQuartet(row, :))' ./ ...
        pixelsPerDegree;
    coefficient = double(D.fullDataNearestCurveCoefficient(row));
    if isfinite(coefficient) && coefficient ~= 0
        proximityX = sign(coefficient) * proximityX;
    end

    profiles(index).site = sites(row);
    profiles(index).group = group{index};
    profiles(index).selectedDprime = score(row);
    profiles(index).directionDprime = directionDprime;
    profiles(index).proximityDprime = proximityDprime;
    profiles(index).selectedMechanism = selectedMechanism;
    profiles(index).directionX = directionX;
    profiles(index).proximityX = proximityX;
    profiles(index).responseDifference = responseDifference;
end
end

function difference = quartetResponseDifference(D, site)
pairA = double(D.complementaryConfigurations(:, 1));
pairB = double(D.complementaryConfigurations(:, 2));
response = reshape(double(D.configurationResponse(site, :, 3)), [], 1);
difference = response(pairA) - response(pairB);
end

function [fig, yLimits] = makeColorFigure(profile, visibility)
allResponse = vertcat(profile.responseDifference);
limit = max(abs(allResponse), [], 'omitnan');
if ~(isfinite(limit) && limit > 0)
    limit = 1;
end
yLimits = 1.06 * [-limit limit];
fig = figure('Color', 'w', 'Position', [60 30 1540 1480], ...
    'Visible', visibility);
layout = tiledlayout(fig, 4, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
layout.OuterPosition = [0.035 0.075 0.93 0.85];

for row = 1:4
    axDirection = nexttile;
    plotDirectionProfile(axDirection, profile(row), yLimits);
    axProximity = nexttile;
    plotProximityProfile(axProximity, profile(row), yLimits);
end
sgtitle(fig, ['Nilson IT: corrected color d-prime examples ' ...
    '(target-balanced, 300-500 ms)'], ...
    'FontSize', 21, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.08 0.005 0.84 0.035], ...
    'String', ['Each dot is one quartet: class-A minus class-B response ' ...
        '(spontaneous SD). Orange axes mark the profile supplying the ' ...
        'maximum color d-prime. Curves show binned means, not model fits.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11.5, 'Color', [0.25 0.28 0.29]);
end

function plotDirectionProfile(ax, profile, yLimits)
x = profile.directionX;
y = profile.responseDifference;
scatter(ax, x, y, 18, [0.60 0.62 0.63], 'filled', ...
    'MarkerFaceAlpha', 0.55);
hold(ax, 'on');
edges = -180:30:180;
[center, average, sem] = binnedSummary(x, y, edges);
errorbar(ax, center, average, sem, '-o', 'Color', [0.48 0.28 0.66], ...
    'MarkerFaceColor', [0.48 0.28 0.66], 'LineWidth', 2, ...
    'MarkerSize', 5);
yline(ax, 0, ':', 'Color', [0.45 0.47 0.48]);
xline(ax, 0, ':', 'Color', [0.82 0.58 0.10]);
xlim(ax, [-180 180]);
ylim(ax, yLimits);
set(ax, 'XTick', -180:90:180, 'FontSize', 12, 'Layer', 'top');
grid(ax, 'on');
box(ax, 'off');
xlabel(ax, 'Purple-to-yellow angle relative to preference (deg)');
ylabel(ax, 'A - B response (spontaneous SD)');
selected = strcmp(profile.selectedMechanism, 'direction');
formatSelectedAxes(ax, selected);
title(ax, sprintf('%s | site %d | direction d'' = %.3f%s', ...
    profile.group, profile.site, profile.directionDprime, ...
    selectedLabel(selected)), 'FontSize', 14, 'FontWeight', 'bold');
end

function plotProximityProfile(ax, profile, yLimits)
x = profile.proximityX;
y = profile.responseDifference;
valid = isfinite(x) & isfinite(y);
if ~any(valid)
    set(ax, 'XLim', [0 1], 'YLim', [0 1], 'XTick', [], 'YTick', [], ...
        'Color', [0.97 0.97 0.97], 'Box', 'on', ...
        'XColor', [0.78 0.79 0.79], 'YColor', [0.78 0.79 0.79]);
    hold(ax, 'on');
    title(ax, sprintf('site %d | proximity unavailable', profile.site), ...
        'FontSize', 14, 'FontWeight', 'bold', ...
        'Color', [0.25 0.27 0.28]);
    text(ax, 0.5, 0.55, 'RF center unavailable', ...
        'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'Color', [0.25 0.27 0.28], 'Clipping', 'off');
    text(ax, 0.5, 0.42, sprintf('proximity d'' = NaN\nselected d'' = %.3f', ...
        profile.selectedDprime), 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'FontSize', 12, ...
        'Color', [0.25 0.27 0.28], 'Clipping', 'off');
    return;
end
scatter(ax, x(valid), y(valid), 18, [0.60 0.62 0.63], 'filled', ...
    'MarkerFaceAlpha', 0.55);
hold(ax, 'on');
edges = linspace(min(x(valid)), max(x(valid)), 9);
[center, average, sem] = binnedSummary(x(valid), y(valid), edges);
errorbar(ax, center, average, sem, '-o', 'Color', [0.12 0.52 0.49], ...
    'MarkerFaceColor', [0.12 0.52 0.49], 'LineWidth', 2, ...
    'MarkerSize', 5);
yline(ax, 0, ':', 'Color', [0.45 0.47 0.48]);
xline(ax, 0, ':', 'Color', [0.82 0.58 0.10]);
ylim(ax, yLimits);
set(ax, 'FontSize', 12, 'Layer', 'top');
grid(ax, 'on');
box(ax, 'off');
xlabel(ax, 'Preference-aligned RF color proximity (deg)');
ylabel(ax, 'A - B response (spontaneous SD)');
selected = strcmp(profile.selectedMechanism, 'proximity');
formatSelectedAxes(ax, selected);
title(ax, sprintf('site %d | proximity d'' = %.3f | max d'' = %.3f%s', ...
    profile.site, profile.proximityDprime, profile.selectedDprime, ...
    selectedLabel(selected)), 'FontSize', 14, 'FontWeight', 'bold');
end

function suffix = selectedLabel(selected)
suffix = '';
if selected
    suffix = ' | SELECTED';
end
end

function formatSelectedAxes(ax, selected)
if selected
    set(ax, 'XColor', [0.82 0.35 0.14], 'YColor', [0.82 0.35 0.14], ...
        'LineWidth', 1.8);
end
end

function [center, average, sem] = binnedSummary(x, y, edges)
center = 0.5 * (edges(1:end-1) + edges(2:end));
average = nan(size(center));
sem = nan(size(center));
for bin = 1:numel(center)
    use = x >= edges(bin) & x < edges(bin + 1);
    if bin == numel(center)
        use = x >= edges(bin) & x <= edges(bin + 1);
    end
    use = use & isfinite(x) & isfinite(y);
    if any(use)
        average(bin) = mean(y(use));
        sem(bin) = std(y(use)) / sqrt(nnz(use));
    end
end
end

function groups = buildAttentionGroups(A, D, normalizedLate, sites, groupSize)
dprime = double(A.selectedAttentionDprime(:));
[~, order] = sort(dprime, 'descend');
highRows = order(1:groupSize);
lowRows = order(end-groupSize+1:end);
groups = struct();
groups.high = buildAttentionGroup('Highest attention d-prime', highRows, ...
    A, D, normalizedLate, sites);
groups.low = buildAttentionGroup('Lowest attention d-prime', lowRows, ...
    A, D, normalizedLate, sites);
groups.responseDefinition = ['Mean 300-500 ms response in spontaneous-SD ' ...
    'units, first averaged within each selected quartet and then across ' ...
    'quartets. Target and distractor labels refer to which item occupies ' ...
    'the site-preferred relation.'];
end

function group = buildAttentionGroup(name, rows, A, D, normalizedLate, sites)
n = numel(rows);
targetResponse = nan(n, 1);
distractorResponse = nan(n, 1);
mechanism = strings(n, 1);
for index = 1:n
    site = rows(index);
    [signByQuartet, mechanism(index)] = attentionPreferenceSign(A, D, site);
    [targetResponse(index), distractorResponse(index)] = ...
        alignedAttentionResponses(normalizedLate(site, :), signByQuartet);
end
group = struct();
group.name = name;
group.rows = rows;
group.sites = sites(rows);
group.dprime = double(A.selectedAttentionDprime(rows));
group.mechanism = mechanism;
group.targetResponse = targetResponse;
group.distractorResponse = distractorResponse;
group.difference = targetResponse - distractorResponse;
end

function [signByQuartet, mechanism] = attentionPreferenceSign(A, D, site)
nQuartets = numel(D.targetDirectionDegByQuartet);
rotational = double(A.rotationalDprime(site));
proximity = double(A.proximityDprime(site));
useProximity = isfinite(proximity) && ...
    (~isfinite(rotational) || proximity > rotational);
signByQuartet = zeros(nQuartets, 1);
if useProximity
    mechanism = "proximity";
    coefficient = double(A.proximityCoefficient(site));
    advantage = double(D.proximityAdvantageBySiteQuartet(site, :))';
    use = isfinite(advantage) & ...
        abs(advantage) >= double(A.distanceAdvantagePx);
    signByQuartet(use) = sign(coefficient * advantage(use));
else
    mechanism = "rotation";
    errorDeg = angleDifference( ...
        double(D.targetDirectionDegByQuartet(:)), ...
        double(A.directionPreferenceDeg(site)));
    signByQuartet(abs(errorDeg) <= A.directionWidthDeg / 2) = 1;
    signByQuartet(abs(abs(errorDeg) - 180) <= ...
        A.directionWidthDeg / 2) = -1;
end
end

function [targetMean, distractorMean] = ...
        alignedAttentionResponses(response, signByQuartet)
targetByQuartet = nan(numel(signByQuartet), 1);
distractorByQuartet = nan(numel(signByQuartet), 1);
for q = find(signByQuartet(:) ~= 0)'
    members = quartetMembers(q);
    pairA = members([1 3]);
    pairB = members([2 4]);
    if signByQuartet(q) > 0
        target = pairA;
        distractor = pairB;
    else
        target = pairB;
        distractor = pairA;
    end
    targetByQuartet(q) = mean(response(target));
    distractorByQuartet(q) = mean(response(distractor));
end
targetMean = mean(targetByQuartet, 'omitnan');
distractorMean = mean(distractorByQuartet, 'omitnan');
end

function members = quartetMembers(q)
block = floor((q - 1) / 2);
if mod(q, 2) == 1
    offsets = [1 2 5 6];
else
    offsets = [3 4 7 8];
end
members = 8 * block + offsets;
end

function fig = makeAttentionFigure(groups, visibility)
fig = figure('Color', 'w', 'Position', [80 80 1450 720], ...
    'Visible', visibility);
layout = tiledlayout(fig, 1, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
layout.OuterPosition = [0.045 0.13 0.91 0.76];
allValues = [groups.high.targetResponse; groups.high.distractorResponse; ...
    groups.low.targetResponse; groups.low.distractorResponse];
yLimits = [min(allValues) max(allValues)];
padding = max(0.2, 0.10 * diff(yLimits));
yLimits = yLimits + [-padding padding];
drawAttentionGroup(nexttile, groups.high, [0.82 0.35 0.14], yLimits);
drawAttentionGroup(nexttile, groups.low, [0.20 0.47 0.67], yLimits);
sgtitle(fig, ['Nilson IT: target versus distractor response for sites with ' ...
    'high and low corrected attention d-prime'], ...
    'FontSize', 20, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.08 0.015 0.84 0.055], ...
    'String', ['T = target occupies the site-preferred direction/location; ' ...
        'D = distractor occupies that same relation. Responses are ' ...
        'baseline-subtracted and normalized by spontaneous SD; each thin ' ...
        'line is one site and thick lines show group means +/- SEM.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11.5, 'Color', [0.25 0.28 0.29]);
end

function drawAttentionGroup(ax, group, color, yLimits)
x = [1 2];
hold(ax, 'on');
for site = 1:numel(group.sites)
    plot(ax, x, [group.distractorResponse(site), ...
        group.targetResponse(site)], '-', 'Color', [0.78 0.79 0.79], ...
        'LineWidth', 0.8);
end
scatter(ax, ones(size(group.distractorResponse)), ...
    group.distractorResponse, 26, color, 'filled', ...
    'MarkerFaceAlpha', 0.45);
scatter(ax, 2 * ones(size(group.targetResponse)), ...
    group.targetResponse, 26, color, 'filled', ...
    'MarkerFaceAlpha', 0.45);
average = [mean(group.distractorResponse), mean(group.targetResponse)];
sem = [std(group.distractorResponse), std(group.targetResponse)] ./ ...
    sqrt(numel(group.sites));
plot(ax, x, average, '-', 'Color', color, 'LineWidth', 3.2);
errorbar(ax, x, average, sem, 'o', 'Color', color, ...
    'MarkerFaceColor', 'w', 'MarkerSize', 9, 'LineWidth', 2.2, ...
    'CapSize', 12);
set(ax, 'XLim', [0.65 2.35], 'XTick', x, ...
    'XTickLabel', {'D at preferred relation', 'T at preferred relation'}, ...
    'YLim', yLimits, 'FontSize', 13, 'Layer', 'top');
ylabel(ax, 'Late response (spontaneous SD)');
grid(ax, 'on');
box(ax, 'off');
title(ax, sprintf(['%s | N=%d\nd'' %.3f to %.3f | ' ...
    'mean T-D = %.3f'], group.name, numel(group.sites), ...
    min(group.dprime), max(group.dprime), mean(group.difference)), ...
    'FontSize', 15, 'FontWeight', 'bold');
end

function difference = angleDifference(first, second)
difference = mod(first - second + 180, 360) - 180;
end

function saveFigure(fig, pngFile, pdfFile, paperSize)
set(fig, 'PaperUnits', 'inches', 'PaperSize', paperSize, ...
    'PaperPosition', [0 0 paperSize]);
print(fig, pngFile, '-dpng', '-r260');
print(fig, pdfFile, '-dpdf', '-painters');
end
