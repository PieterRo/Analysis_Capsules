function OUT = Plot_IT_dominant_color_tuning_timecourse_N(varargin)
%PLOT_IT_DOMINANT_COLOR_TUNING_TIMECOURSE_N Preferred versus nonpreferred.

p = inputParser;
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
p.addParameter('DirectionHalfWidthDeg', 30, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 90);
p.addParameter('MinConditions', 8, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
directionData = load(fullfile(cfg.resultsDir, ...
    'Color_direction_tuning_IT_respSNR0_N.mat'), 'OUT');
positionData = load(fullfile(cfg.resultsDir, ...
    'Color_tuning_IT_nearest_curve_respSNR0_N.mat'), 'OUT');
responseData = load(fullfile(cfg.matDir, 'Resp_capsules_N_d12.mat'), 'R');
snrData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
geometryData = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), ...
    'Tall_IT', 'RFrange');

D = directionData.OUT;
P = positionData.OUT;
R = responseData.R;
sites = double(geometryData.RFrange(:));
nSites = numel(sites);
assert(nSites == 256 && size(R.meanAct, 2) == 384, ...
    'Expected 256 IT sites and 384 stimuli.');

directionP = nan(nSites, 1);
directionPreference = nan(nSites, 1);
[foundDirection, directionRow] = ismember(sites, ...
    double(D.siteIndexGlobal(:)));
directionP(foundDirection) = double( ...
    D.late.pValue(directionRow(foundDirection)));
directionPreference(foundDirection) = double( ...
    D.late.preferredDirectionDeg(directionRow(foundDirection)));

positionP = nan(nSites, 1);
positionBeta = nan(nSites, 1);
[foundPosition, positionRow] = ismember(sites, ...
    double(P.siteIndexGlobal(:)));
positionLocal = nan(nSites, 1);
positionLocal(foundPosition) = double( ...
    P.siteIndexLocal(positionRow(foundPosition)));
positionP(foundPosition) = double( ...
    P.late.pValue(positionLocal(foundPosition)));
positionBeta(foundPosition) = double( ...
    P.late.beta(positionLocal(foundPosition)));

directionWins = isfinite(directionP) & ...
    (~isfinite(positionP) | directionP <= positionP);
positionWins = isfinite(positionP) & ...
    (~isfinite(directionP) | positionP < directionP);
selectedP = min([directionP positionP], [], 2, 'omitnan');
selectedP(~isfinite(directionP) & ~isfinite(positionP)) = NaN;
selected = isfinite(selectedP) & selectedP < opt.Alpha & ...
    (directionWins | positionWins);

snr = compute_snr_per_color_region(snrData.R, geometryData.Tall_IT, sites);
baseline = double(snr.muSpont(:));
noiseSD = double(snr.sdSpont(:));
validNormalization = isfinite(baseline) & isfinite(noiseSD) & noiseSD > 0;
selected = selected & validNormalization;

response = double(R.meanAct(sites, :, :));
response = (response - reshape(baseline, [], 1, 1)) ./ ...
    reshape(noiseSD, [], 1, 1);
timeMs = mean(double(R.timeWindows), 2);
nTimes = numel(timeMs);
preferredBySite = nan(nSites, nTimes);
nonpreferredBySite = nan(nSites, nTimes);
nPreferredConditions = zeros(nSites, 1);
nNonpreferredConditions = zeros(nSites, 1);

quartet = stimulusToQuartet((1:384)');
theta = double(D.stimulusThetaDeg(:));
for site = find(selected(:))'
    siteResponse = squeeze(response(site, :, :));
    if directionWins(site)
        errorDeg = angleDifference(theta, directionPreference(site));
        preferredStimulus = abs(errorDeg) <= opt.DirectionHalfWidthDeg;
        nonpreferredStimulus = abs(abs(errorDeg) - 180) <= ...
            opt.DirectionHalfWidthDeg;
        [preferredBySite(site, :), nonpreferredBySite(site, :), ...
            nPreferredConditions(site), nNonpreferredConditions(site)] = ...
            averageByQuartet(siteResponse, quartet, preferredStimulus, ...
            nonpreferredStimulus);
    else
        row = positionRow(site);
        pairPreference = positionBeta(site) .* ...
            double(P.signedDistancePx(row, :));
        use = isfinite(pairPreference) & pairPreference ~= 0;
        pairA = double(P.pairsA(:));
        pairB = double(P.pairsB(:));
        preferredStimulus = pairA;
        nonpreferredStimulus = pairB;
        swap = pairPreference(:) < 0;
        preferredStimulus(swap) = pairB(swap);
        nonpreferredStimulus(swap) = pairA(swap);
        [preferredBySite(site, :), nonpreferredBySite(site, :), ...
            nPreferredConditions(site), nNonpreferredConditions(site)] = ...
            averageByPair(siteResponse, preferredStimulus(use), ...
            nonpreferredStimulus(use));
    end
end

enoughConditions = nPreferredConditions >= opt.MinConditions & ...
    nNonpreferredConditions >= opt.MinConditions;
included = selected & enoughConditions & ...
    all(isfinite(preferredBySite), 2) & ...
    all(isfinite(nonpreferredBySite), 2);
assert(any(included), 'No IT sites have both requested time courses.');

preferred = preferredBySite(included, :);
nonpreferred = nonpreferredBySite(included, :);
difference = preferred - nonpreferred;
preferredMean = mean(preferred, 1);
nonpreferredMean = mean(nonpreferred, 1);
differenceMean = mean(difference, 1);
nIncluded = nnz(included);
preferredSEM = std(preferred, 0, 1) / sqrt(nIncluded);
nonpreferredSEM = std(nonpreferred, 0, 1) / sqrt(nIncluded);
differenceSEM = std(difference, 0, 1) / sqrt(nIncluded);

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = makeFigure(timeMs, preferredMean, nonpreferredMean, ...
    preferredSEM, nonpreferredSEM, differenceMean, differenceSEM, ...
    nnz(included & directionWins), nnz(included & positionWins), visibility);

stem = 'IT_dominant_color_tuning_preferred_vs_nonpreferred_timecourse_N';
OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.alpha = opt.Alpha;
OUT.directionHalfWidthDeg = opt.DirectionHalfWidthDeg;
OUT.timeMs = timeMs;
OUT.globalSites = sites;
OUT.directionP = directionP;
OUT.positionP = positionP;
OUT.selectedP = selectedP;
OUT.directionWins = directionWins;
OUT.positionWins = positionWins;
OUT.included = included;
OUT.includedSites = sites(included);
OUT.nDirection = nnz(included & directionWins);
OUT.nPosition = nnz(included & positionWins);
OUT.nPreferredConditions = nPreferredConditions(included);
OUT.nNonpreferredConditions = nNonpreferredConditions(included);
OUT.preferredBySite = preferred;
OUT.nonpreferredBySite = nonpreferred;
OUT.preferredMean = preferredMean;
OUT.nonpreferredMean = nonpreferredMean;
OUT.preferredSEM = preferredSEM;
OUT.nonpreferredSEM = nonpreferredSEM;
OUT.differenceMean = differenceMean;
OUT.differenceSEM = differenceSEM;
OUT.selectionDefinition = ['For each site, compare the uncorrected late ' ...
    'rotational and nearest-curve color p-values. Use the effect with the ' ...
    'smaller p-value and retain the site when that p-value is below alpha.'];
OUT.directionConditionDefinition = sprintf(['Preferred: purple-to-yellow ' ...
    'direction within +/-%g degrees of the fitted preference; ' ...
    'nonpreferred: within +/-%g degrees of the opposite direction.'], ...
    opt.DirectionHalfWidthDeg, opt.DirectionHalfWidthDeg);
OUT.positionConditionDefinition = ['Within each complementary color-swap ' ...
    'pair, preferred is the member whose signed nearest-curve predictor ' ...
    'has the response-favouring sign of the fitted positional coefficient.'];
OUT.responseDefinition = ['Stimulus mean MUA minus spontaneous mean, divided ' ...
    'by spontaneous SD. Conditions are averaged equally within site; ' ...
    'curves and SEM are then computed across the same sites.'];
OUT.resultFile = fullfile(cfg.resultsDir, [stem '.mat']);
OUT.figureFile = fullfile(cfg.resultsDir, [stem '.png']);
OUT.figurePdf = fullfile(cfg.resultsDir, [stem '.pdf']);

if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10.5 7.2], ...
        'PaperSize', [10.5 7.2]);
    print(fig, OUT.figureFile, '-dpng', '-r220');
    print(fig, OUT.figurePdf, '-dpdf', '-painters');
    fprintf('Saved %s\nSaved %s\nSaved %s\n', ...
        OUT.resultFile, OUT.figureFile, OUT.figurePdf);
end
if ~opt.Visible
    close(fig);
else
    OUT.figure = fig;
end

late = timeMs >= 300 & timeMs <= 500;
fprintf(['Dominant color time course: %d sites (%d rotational, %d ' ...
    'positional); late preferred-minus-nonpreferred %.3f spontaneous SD.\n'], ...
    nIncluded, OUT.nDirection, OUT.nPosition, ...
    mean(differenceMean(late), 'omitnan'));
end

function [preferredMean, nonpreferredMean, nPreferred, nNonpreferred] = ...
        averageByQuartet(response, quartet, preferredStimulus, ...
        nonpreferredStimulus)
nTimes = size(response, 2);
preferredByQuartet = nan(96, nTimes);
nonpreferredByQuartet = nan(96, nTimes);
for q = 1:96
    preferred = find(quartet == q & preferredStimulus);
    nonpreferred = find(quartet == q & nonpreferredStimulus);
    if isempty(preferred) || isempty(nonpreferred)
        continue;
    end
    preferredByQuartet(q, :) = mean(response(preferred, :), 1, 'omitnan');
    nonpreferredByQuartet(q, :) = ...
        mean(response(nonpreferred, :), 1, 'omitnan');
end
valid = all(isfinite(preferredByQuartet), 2) & ...
    all(isfinite(nonpreferredByQuartet), 2);
nPreferred = nnz(valid);
nNonpreferred = nnz(valid);
preferredMean = mean(preferredByQuartet(valid, :), 1, 'omitnan');
nonpreferredMean = mean(nonpreferredByQuartet(valid, :), 1, 'omitnan');
end

function [preferredMean, nonpreferredMean, nPreferred, nNonpreferred] = ...
        averageByPair(response, preferredStimulus, nonpreferredStimulus)
preferredByPair = response(preferredStimulus, :);
nonpreferredByPair = response(nonpreferredStimulus, :);
valid = all(isfinite(preferredByPair), 2) & ...
    all(isfinite(nonpreferredByPair), 2);
nPreferred = nnz(valid);
nNonpreferred = nnz(valid);
preferredMean = mean(preferredByPair(valid, :), 1, 'omitnan');
nonpreferredMean = mean(nonpreferredByPair(valid, :), 1, 'omitnan');
end

function fig = makeFigure(timeMs, preferred, nonpreferred, preferredSEM, ...
        nonpreferredSEM, difference, differenceSEM, nDirection, nPosition, ...
        visibility)
fig = figure('Color', 'w', 'Position', [100 80 1050 720], ...
    'Visible', visibility);
ax = axes(fig, 'Position', [0.11 0.18 0.84 0.70]);
hold(ax, 'on');
allValues = [preferred + preferredSEM, preferred - preferredSEM, ...
    nonpreferred + nonpreferredSEM, nonpreferred - nonpreferredSEM];
yLimits = [min(allValues) max(allValues)];
padding = max(0.12, 0.08 * diff(yLimits));
yLimits = yLimits + [-padding padding];
stimulusPatch = patch(ax, [0 500 500 0], ...
    [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], ...
    [0.94 0.95 0.95], 'EdgeColor', 'none');
stimulusPatch.FaceAlpha = 0.55;
latePatch = patch(ax, [300 500 500 300], ...
    [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], ...
    [0.99 0.94 0.78], 'EdgeColor', 'none');
latePatch.FaceAlpha = 0.45;
preferredColor = [0.84 0.23 0.12];
nonpreferredColor = [0.24 0.47 0.72];
drawBand(ax, timeMs, preferred, preferredSEM, preferredColor);
drawBand(ax, timeMs, nonpreferred, nonpreferredSEM, nonpreferredColor);
hPreferred = plot(ax, timeMs, preferred, '-', 'Color', preferredColor, ...
    'LineWidth', 3);
hNonpreferred = plot(ax, timeMs, nonpreferred, '-', ...
    'Color', nonpreferredColor, 'LineWidth', 3);
plot(ax, [0 0], yLimits, '-', 'Color', [0.25 0.27 0.28], ...
    'LineWidth', 1.1, 'HandleVisibility', 'off');
set(ax, 'XLim', [timeMs(1) timeMs(end)], 'YLim', yLimits, ...
    'FontSize', 13, 'LineWidth', 1, 'Box', 'off', 'TickDir', 'out');
grid(ax, 'on');
ax.GridAlpha = 0.15;
xlabel(ax, 'Time from stimulus onset (ms)');
ylabel(ax, 'Response (spontaneous SD)');
title(ax, sprintf(['IT dominant color tuning: preferred versus ' ...
    'nonpreferred\nN=%d (%d rotational, %d positional)'], ...
    nDirection + nPosition, nDirection, nPosition), ...
    'FontSize', 16, 'FontWeight', 'bold');
legend(ax, [hPreferred hNonpreferred], ...
    {'Preferred configuration','Nonpreferred configuration'}, ...
    'Location', 'northwest', 'Box', 'off');
late = timeMs >= 300 & timeMs <= 500;
annotation(fig, 'textbox', [0.10 0.055 0.80 0.055], ...
    'String', sprintf(['Site selected by smaller late positional or ' ...
    'rotational p-value (p<0.05). Mean late difference %.3f +/- %.3f ' ...
    'spontaneous SD; shading = paired-site SEM.'], ...
    mean(difference(late), 'omitnan'), ...
    mean(differenceSEM(late), 'omitnan')), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 11, 'Color', [0.28 0.30 0.31]);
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

function difference = angleDifference(angleDeg, referenceDeg)
difference = mod(angleDeg - referenceDeg + 180, 360) - 180;
end

function quartet = stimulusToQuartet(stimulus)
block = floor((stimulus - 1) / 8);
withinBlock = mod(stimulus - 1, 8) + 1;
quartet = 2 * block + 1 + ...
    (withinBlock >= 3 & withinBlock <= 4 | ...
    withinBlock >= 7 & withinBlock <= 8);
end
