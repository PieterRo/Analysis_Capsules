function OUT = Plot_IT_rotational_attention_dprime_examples_N(varargin)
%PLOT_IT_ROTATIONAL_ATTENTION_DPRIME_EXAMPLES_N Show high/low rotation tuning.

p = inputParser;
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
summaryData = load(fullfile(cfg.repoRoot, 'results', ...
    'Attention_dprime_rotational_proximity_IT_N.mat'), 'OUT');
decoderData = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_elastic_net_CV_IT_combined_nearestCurve_respSNR0p7_N.mat'), ...
    'OUT');
responseData = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');

S = summaryData.OUT;
D = decoderData.OUT.IT;
R = responseData.R;
sites = double(S.globalSites(:));
assert(isequal(sites, double(D.siteIndexGlobal(:))), ...
    'IT site order differs between the d-prime summary and decoder.');
lateWindow = find(all(abs(double(R.timeWindows) - [300 500]) < 1e-9, 2), 1);
assert(~isempty(lateWindow), 'The 300-500 ms response window is absent.');

rotational = S.phenotype == "rotational" | ...
    S.phenotype == "rotational_no_RF";
valid = rotational & isfinite(S.rotationalDprime) & ...
    isfinite(S.rotationalPooledSD) & S.rotationalPooledSD > 0;
candidateRows = find(valid);
[~, highOrder] = sort(double(S.rotationalDprime(candidateRows)), 'descend');
[~, lowOrder] = sort(abs(double(S.rotationalDprime(candidateRows))), 'ascend');
selectedRows = [candidateRows(highOrder(1:2)); candidateRows(lowOrder(1:2))];
labels = {'High rotation #1', 'High rotation #2', ...
    'Low rotation #1', 'Low rotation #2'};

mu = reshape(double(R.meanAct(sites, :, lateWindow)), numel(sites), 384);
variance = reshape(double(R.meanSqAct(sites, :, lateWindow)), ...
    numel(sites), 384) - mu.^2;
variance = max(variance, 0);
nTrials = double(R.nTrials(:));
thetaA = double(D.targetDirectionDegByQuartet(:));

profileTemplate = struct('site', [], 'label', '', 'dprime', [], ...
    'preferenceDeg', [], 'nQuartets', [], 'thetaDeg', [], ...
    'effectSD', [], 'smoothThetaDeg', [], 'smoothEffectSD', [], ...
    'phenotype', '');
profiles = repmat(profileTemplate, 4, 1);
for index = 1:4
    row = selectedRows(index);
    [delta, validQuartet] = quartetContrasts(mu(row, :), ...
        variance(row, :), nTrials);
    effect = delta ./ double(S.rotationalPooledSD(row));
    theta = thetaA(validQuartet);
    effect = effect(validQuartet);
    thetaAll = [theta; mod(theta + 180, 360)];
    effectAll = [effect; -effect];
    [smoothTheta, smoothEffect] = circularGaussianAverage( ...
        thetaAll, effectAll, 20);

    profiles(index).site = sites(row);
    profiles(index).label = labels{index};
    profiles(index).dprime = double(S.rotationalDprime(row));
    profiles(index).preferenceDeg = double(S.directionPreferenceDeg(row));
    profiles(index).nQuartets = double(S.nRotationalQuartets(row));
    profiles(index).thetaDeg = thetaAll;
    profiles(index).effectSD = effectAll;
    profiles(index).smoothThetaDeg = smoothTheta;
    profiles(index).smoothEffectSD = smoothEffect;
    profiles(index).phenotype = char(S.phenotype(row));
end

visibility = 'off';
if opt.Visible
    visibility = 'on';
end
fig = makeFigure(profiles, double(S.directionWidthDeg), visibility);
pngFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_rotational_attention_dprime_high_low_examples_N.png');
pdfFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_rotational_attention_dprime_high_low_examples_N.pdf');
saveFigure(fig, pngFile, pdfFile);

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.responseWindow = [300 500];
OUT.directionWidthDeg = double(S.directionWidthDeg);
OUT.profiles = profiles;
OUT.selectionDefinition = ['High examples are the two largest signed ' ...
    'rotation d-primes among sites classified as rotational or ' ...
    'rotational-no-RF. Low examples are the two rotation d-primes ' ...
    'closest to zero in the same set.'];
OUT.profileDefinition = ['Each point is a color-balanced pair-A minus ' ...
    'pair-B quartet response, expressed in units of the pooled ' ...
    'within-stimulus trial SD used for rotation d-prime. The opposite ' ...
    'direction is added with the opposite sign.'];
OUT.pngFile = pngFile;
OUT.pdfFile = pdfFile;
OUT.resultFile = fullfile(cfg.repoRoot, 'results', ...
    'IT_rotational_attention_dprime_high_low_examples_N.mat');
save(OUT.resultFile, 'OUT');

for index = 1:numel(profiles)
    fprintf('%s: site %d, rotation d-prime %.4f, preference %.1f deg, Nq %d.\n', ...
        profiles(index).label, profiles(index).site, ...
        profiles(index).dprime, profiles(index).preferenceDeg, ...
        profiles(index).nQuartets);
end
fprintf('Saved %s\nSaved %s\n', pngFile, pdfFile);
end

function [delta, valid] = quartetContrasts(mu, variance, nTrials)
nQuartets = 96;
delta = nan(nQuartets, 1);
valid = false(nQuartets, 1);
for quartet = 1:nQuartets
    members = quartetMembers(quartet);
    if any(nTrials(members) < 4) || any(~isfinite(mu(members))) || ...
            any(~isfinite(variance(members)))
        continue;
    end
    pairA = members([1 3]);
    pairB = members([2 4]);
    delta(quartet) = mean(mu(pairA)) - mean(mu(pairB));
    valid(quartet) = true;
end
end

function [thetaGrid, smoothValue] = circularGaussianAverage(theta, value, sigmaDeg)
thetaGrid = (0:2:360)';
smoothValue = nan(size(thetaGrid));
for index = 1:numel(thetaGrid)
    distance = mod(theta - thetaGrid(index) + 180, 360) - 180;
    weight = exp(-0.5 * (distance ./ sigmaDeg).^2);
    use = isfinite(value) & isfinite(weight);
    if any(use)
        smoothValue(index) = sum(weight(use) .* value(use)) ./ sum(weight(use));
    end
end
end

function fig = makeFigure(profiles, directionWidthDeg, visibility)
fig = figure('Color', 'w', 'Position', [60 40 1420 1120], ...
    'Visible', visibility);
positions = [0.07 0.54 0.38 0.34; 0.55 0.54 0.38 0.34; ...
    0.07 0.11 0.38 0.34; 0.55 0.11 0.38 0.34];
colors = [0.78 0.20 0.12; 0.90 0.48 0.08; ...
    0.38 0.43 0.45; 0.55 0.59 0.60];
allEffects = vertcat(profiles.effectSD, profiles.smoothEffectSD);
maxAbs = max(abs(allEffects));
if ~(isfinite(maxAbs) && maxAbs > 0)
    maxAbs = 1;
end
for index = 1:4
    ax = polaraxes('Parent', fig, 'Position', positions(index, :));
    plotProfile(ax, profiles(index), directionWidthDeg, colors(index, :), ...
        maxAbs);
end
annotation(fig, 'textbox', [0.08 0.925 0.84 0.055], ...
    'String', ['Nilson IT attention-field rotation profiles, ' ...
    '300-500 ms'], 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 22, ...
    'FontWeight', 'bold', 'Color', [0.10 0.12 0.13]);
annotation(fig, 'textbox', [0.07 0.015 0.86 0.055], ...
    'String', ['Dots = color-balanced T-versus-D direction contrasts; ' ...
    'line = 20-degree circular Gaussian average; gold line = fitted ' ...
    'preferred direction; dotted lines = +/-30-degree d-prime window; ' ...
    'dashed circle = zero response difference.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 12, 'Color', [0.28 0.31 0.32]);
end

function plotProfile(ax, profile, directionWidthDeg, lineColor, maxAbs)
effect = profile.effectSD(:);
rZero = 1.12 * maxAbs;
rMin = max(0, rZero - 1.05 * maxAbs);
rMax = rZero + 1.05 * maxAbs;
thetaCircle = deg2rad((0:360)');

hold(ax, 'on');
polarplot(ax, thetaCircle, rZero * ones(size(thetaCircle)), '--', ...
    'Color', [0.55 0.58 0.59], 'LineWidth', 1.2);
pref = profile.preferenceDeg;
for boundary = [pref-directionWidthDeg/2, pref, ...
        pref+directionWidthDeg/2, pref+180-directionWidthDeg/2, ...
        pref+180, pref+180+directionWidthDeg/2]
    isCenter = abs(mod(boundary-pref+180, 180)-90) > 89;
    if isCenter
        rayColor = [0.91 0.68 0.08];
        rayStyle = '-';
        rayWidth = 2.6;
    else
        rayColor = [0.50 0.50 0.50];
        rayStyle = ':';
        rayWidth = 1.0;
    end
    polarplot(ax, deg2rad([boundary boundary]), [rMin rMax], rayStyle, ...
        'Color', rayColor, 'LineWidth', rayWidth);
end
polarplot(ax, deg2rad(profile.thetaDeg), rZero + effect, 'o', ...
    'MarkerSize', 4.5, 'MarkerFaceColor', [0.72 0.74 0.74], ...
    'MarkerEdgeColor', 'none', 'Color', [0.72 0.74 0.74]);
polarplot(ax, deg2rad(profile.smoothThetaDeg), ...
    rZero + profile.smoothEffectSD, '-', 'Color', lineColor, ...
    'LineWidth', 3.0);

ax.ThetaLim = [0 360];
ax.ThetaTick = [0 90 180 270];
ax.ThetaZeroLocation = 'right';
ax.ThetaDir = 'counterclockwise';
ax.RLim = [rMin rMax];
ax.RAxisLocation = 135;
ax.RTick = [rZero-maxAbs, rZero, rZero+maxAbs];
ax.RTickLabel = {sprintf('%.1f', -maxAbs), '0', sprintf('%.1f', maxAbs)};
ax.GridAlpha = 0.20;
ax.FontSize = 12;
ax.ThetaColor = [0.22 0.24 0.25];
ax.RColor = [0.22 0.24 0.25];
title(ax, sprintf(['%s | site %d\nrotation d'' = %.3f | ' ...
    'pref %.0f deg | %d quartets'], profile.label, profile.site, ...
    profile.dprime, profile.preferenceDeg, profile.nQuartets), ...
    'FontSize', 15, 'FontWeight', 'bold');
end

function saveFigure(fig, pngFile, pdfFile)
set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 12.5 10], ...
    'PaperSize', [12.5 10]);
print(fig, pngFile, '-dpng', '-r180');
print(fig, pdfFile, '-dpdf', '-painters');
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
