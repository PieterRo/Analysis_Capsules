function OUT = Plot_IT_Attended_Color_Preference_Timecourse_NoOverlap_NF(varargin)
%PLOT_IT_ATTENDED_COLOR_PREFERENCE_TIMECOURSE_NOOVERLAP_NF Matched IT PSTHs.
p = inputParser;
p.addParameter('SiteTable', '', @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SmoothMs', 15, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1);
p.parse(varargin{:});
opt = p.Results;

cfg = config();
sitePath = char(opt.SiteTable);
if isempty(sitePath)
    sitePath = fullfile(cfg.resultsDir, ...
        'IT_attended_color_dprime_NF_no_overlap', ...
        'IT_attended_color_condition_dprime_sites_NF.csv');
end
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    outputDir = fullfile(cfg.resultsDir, ...
        'IT_attended_color_preference_timecourse_NF_no_overlap');
end
assert(isfile(sitePath), 'Missing overlap-filtered IT site table: %s', ...
    sitePath);
siteTable = readtable(sitePath);
assert(all(ismember({'Monkey', 'SiteGlobal', 'PairedP', ...
    'PairedMeanDifference', 'NMatchedConfigurations'}, ...
    siteTable.Properties.VariableNames)), ...
    'Unexpected overlap-filtered IT site table.');

monkeys = {'Nilson', 'Figaro'};
for iMonkey = 1:2
    rows = siteTable(strcmp(siteTable.Monkey, monkeys{iMonkey}) & ...
        siteTable.PairedP < 0.05, :);
    assert(~isempty(rows) && all(rows.PairedMeanDifference ~= 0), ...
        '%s has no signed significant IT color sites.', monkeys{iMonkey});
    result = loadMonkey(cfg, monkeys{iMonkey}, rows, opt.SmoothMs);
    if iMonkey == 1
        nilson = result;
    else
        figaro = result;
    end
end
assert(isequal(nilson.timeMs, figaro.timeMs), ...
    'Monkey time bases differ.');

pooled = struct();
pooled.monkey = 'Pooled';
pooled.timeMs = nilson.timeMs;
pooled.preferred = [nilson.preferred; figaro.preferred];
pooled.other = [nilson.other; figaro.other];
pooled.nSites = size(pooled.preferred, 1);

OUT = struct();
OUT.Nilson = nilson;
OUT.Figaro = figaro;
OUT.Pooled = pooled;
OUT.siteTable = sitePath;
OUT.selection = ['IT sites with uncorrected paired p<0.05 in the ' ...
    '300-500 ms attended-color contrast after excluding RF-overlap ' ...
    'site-quartets. Sites without RF centers retain all quartets.'];
OUT.normalization = ['Each recording-day prestimulus mean is subtracted ' ...
    'before equal-configuration and equal-site averaging; each site is ' ...
    'divided by its day-centered prestimulus trial SD.'];
OUT.caveat = ['The paired color conditions also change overlap color; ' ...
    'this is not an isolated attention-to-color signal.'];
OUT.smoothMs = opt.SmoothMs;
OUT.differenceFitWindowMs = [0 450];
OUT.differenceDefinition = 'Preferred minus other attended color, paired within site.';
OUT.differenceFits.Nilson = fitDifference(nilson, OUT.differenceFitWindowMs);
OUT.differenceFits.Figaro = fitDifference(figaro, OUT.differenceFitWindowMs);
OUT.differenceFits.Pooled = fitDifference(pooled, OUT.differenceFitWindowMs);

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
save(fullfile(outputDir, ...
    'IT_attended_color_preference_timecourse_NF_no_overlap.mat'), ...
    'OUT', '-v7.3');
fig = makeFigure(OUT);
print(fig, fullfile(outputDir, ...
    'IT_attended_color_preference_timecourse_NF_no_overlap.svg'), ...
    '-dsvg');
print(fig, fullfile(outputDir, ...
    'IT_attended_color_preference_timecourse_NF_no_overlap.png'), ...
    '-dpng', '-r180');
close(fig);
pooledPanel = makePooledPanel(OUT.Pooled, OUT.differenceFits.Pooled);
print(pooledPanel, fullfile(outputDir, ...
    'IT_attended_color_preference_pooled_panel.svg'), '-dsvg');
print(pooledPanel, fullfile(outputDir, ...
    'IT_attended_color_preference_pooled_panel.png'), '-dpng', '-r220');
close(pooledPanel);
end

function result = loadMonkey(cfg, monkey, rows, smoothMs)
if strcmp(monkey, 'Nilson')
    suffix = 'N';
    nStim = 384;
    nDays = 2;
    dayColumn = 11;
    dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
    geometryDir = cfg.matDir;
else
    suffix = 'F';
    nStim = 216;
    nDays = 3;
    dayColumn = 10;
    dataDir = fullfile(cfg.dataRoot, 'Figaro');
    geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
end
geometry = load(fullfile(geometryDir, ...
    sprintf('Tall_IT_lines_%s.mat', suffix)), 'Tall_IT', 'RFrange');
sites = double(rows.SiteGlobal(:));
trialMat = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
responseMat = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
ALLMAT = double(trialMat.ALLMAT);
tb = double(trialMat.tb);
tb = tb(:)';
assert(all(diff(tb) == 1) && tb(1) == -200 && tb(end) == 499, ...
    'Unexpected IT time base.');
stimulusAll = ALLMAT(:, 1);
valid = ALLMAT(:, 9) == 1 & ...
    ismember(ALLMAT(:, dayColumn), 1:nDays) & ...
    isfinite(stimulusAll) & stimulusAll == floor(stimulusAll) & ...
    stimulusAll >= 1 & stimulusAll <= nStim;
trialIndex = find(valid);
stimulus = stimulusAll(trialIndex);
day = ALLMAT(trialIndex, dayColumn);
if strcmp(suffix, 'N')
    position = mod(stimulus - 1, 8) + 1;
    targetYellow = position >= 5;
    pairWithinBlock = [1 2 3 4 2 1 4 3];
    withinBlock = pairWithinBlock(position(:));
    configuration = 4 * floor((stimulus - 1) / 8) + ...
        withinBlock(:);
else
    G = load(fullfile(geometryDir, 'Tall_IT_lines_F.mat'), 'ALLTAB');
    stimulusTable = double(G.ALLTAB);
    assert(size(stimulusTable, 1) == nStim && ...
        all(stimulusTable(:, 8) == ...
        repmat([ones(4, 1); 2 * ones(4, 1)], nStim / 8, 1)), ...
        'Unexpected Figaro attended-color ordering.');
    targetYellow = stimulusTable(stimulus, 8) == 2;
    configuration = 4 * floor((stimulus - 1) / 8) + ...
        mod(stimulus - 1, 4) + 1;
end
configuration = configuration(:);
nConfiguration = nStim / 2;
nSites = numel(sites);
nTime = numel(tb);
nTrials = numel(trialIndex);
preSamples = tb >= -200 & tb < 0;
lateSamples = tb >= 300 & tb < 500;
assert(nnz(preSamples) == 200 && nnz(lateSamples) == 200, ...
    'Unexpected baseline or selection window.');
[drop, overlapAudit] = capsule_overlap_quartet_exclusion( ...
    geometry.Tall_IT, double(geometry.RFrange(:)), sites, stimulus);

siteDayValid = true(nSites, nDays);
exclusions = site_session_exclusions(suffix);
for k = 1:height(exclusions)
    site = find(sites == double(exclusions.siteGlobal(k)), 1);
    d = double(exclusions.day(k));
    if ~isempty(site) && d >= 1 && d <= nDays
        siteDayValid(site, d) = false;
    end
end

sumResponse = zeros(nSites, nTime, nConfiguration, nDays, 2, 'single');
nResponse = zeros(nSites, nTime, nConfiguration, nDays, 2, 'uint16');
preTrial = nan(nTrials, nSites);
trialRow = zeros(size(valid));
trialRow(trialIndex) = 1:nTrials;
siteRange = min(sites):max(sites);
siteRows = sites - min(sites) + 1;
for firstTrial = 1:50:numel(valid)
    range = firstTrial:min(firstTrial + 49, numel(valid));
    kept = find(valid(range));
    if isempty(kept)
        continue;
    end
    raw = double(responseMat.normMUA(siteRange, range, 1:nTime));
    raw = raw(siteRows, :, :);
    for k = 1:numel(kept)
        j = kept(k);
        row = trialRow(range(j));
        d = day(row);
        q = configuration(row);
        color = 1 + targetYellow(row);
        values = squeeze(raw(:, j, :));
        values(~siteDayValid(:, d), :) = NaN;
        preTrial(row, :) = mean(values(:, preSamples), 2, 'omitnan')';
        values(drop(row, :), :) = NaN;
        finite = isfinite(values);
        values(~finite) = 0;
        sumResponse(:, :, q, d, color) = ...
            sumResponse(:, :, q, d, color) + single(values);
        nResponse(:, :, q, d, color) = ...
            nResponse(:, :, q, d, color) + uint16(finite);
    end
end

baselineDay = nan(nSites, nDays);
preResidual = preTrial;
for d = 1:nDays
    baselineDay(:, d) = mean(preTrial(day == d, :), 1, 'omitnan')';
    preResidual(day == d, :) = preTrial(day == d, :) - baselineDay(:, d)';
end
spontaneousSD = std(preResidual, 0, 1, 'omitnan')';
assert(all(isfinite(spontaneousSD) & spontaneousSD > 0), ...
    '%s has sites with invalid spontaneous variability.', monkey);

yellowSum = zeros(nSites, nTime);
purpleSum = zeros(nSites, nTime);
nPaired = zeros(nSites, 1);
for q = 1:nConfiguration
    pairYellow = zeros(nSites, nTime);
    pairPurple = zeros(nSites, nTime);
    nPairedDays = zeros(nSites, 1);
    for d = 1:nDays
        nYellow = double(nResponse(:, :, q, d, 2));
        nPurple = double(nResponse(:, :, q, d, 1));
        complete = all(nYellow > 0 & nPurple > 0, 2);
        if ~any(complete)
            continue;
        end
        y = double(sumResponse(:, :, q, d, 2));
        p = double(sumResponse(:, :, q, d, 1));
        pairYellow(complete, :) = pairYellow(complete, :) + ...
            y(complete, :) ./ nYellow(complete, :) - baselineDay(complete, d);
        pairPurple(complete, :) = pairPurple(complete, :) + ...
            p(complete, :) ./ nPurple(complete, :) - baselineDay(complete, d);
        nPairedDays(complete) = nPairedDays(complete) + 1;
    end
    complete = nPairedDays > 0;
    yellowSum(complete, :) = yellowSum(complete, :) + ...
        pairYellow(complete, :) ./ nPairedDays(complete);
    purpleSum(complete, :) = purpleSum(complete, :) + ...
        pairPurple(complete, :) ./ nPairedDays(complete);
    nPaired(complete) = nPaired(complete) + 1;
end
assert(isequal(nPaired(:), double(rows.NMatchedConfigurations(:))), ...
    '%s time-course and late-window paired coverage differ.', monkey);
yellow = yellowSum ./ nPaired ./ spontaneousSD;
purple = purpleSum ./ nPaired ./ spontaneousSD;
lateDifference = mean(yellow(:, lateSamples) - purple(:, lateSamples), 2);
assert(all(sign(lateDifference) == ...
    sign(double(rows.PairedMeanDifference(:)))), ...
    '%s time-course preference direction differs from the site table.', ...
    monkey);
yellow = movmean(yellow, smoothMs, 2);
purple = movmean(purple, smoothMs, 2);
preferYellow = rows.PairedMeanDifference > 0;
preferred = yellow;
other = purple;
preferred(~preferYellow, :) = purple(~preferYellow, :);
other(~preferYellow, :) = yellow(~preferYellow, :);

result = struct('monkey', monkey, 'timeMs', tb(:), ...
    'siteGlobal', sites, 'nSites', nSites, ...
    'nYellowPreferring', nnz(preferYellow), ...
    'nPurplePreferring', nnz(~preferYellow), ...
    'preferred', preferred, 'other', other, ...
    'nPairedConfigurations', nPaired, ...
    'spontaneousSD', spontaneousSD, ...
    'overlapAudit', overlapAudit);
fprintf(['%s IT: %d significant sites (%d yellow, %d purple); ' ...
    '%d overlapping site-quartets excluded.\n'], monkey, nSites, ...
    nnz(preferYellow), nnz(~preferYellow), ...
    overlapAudit.nSiteQuartetsExcluded);
end

function fig = makeFigure(OUT)
groups = {OUT.Nilson, OUT.Figaro, OUT.Pooled};
fits = {OUT.differenceFits.Nilson, OUT.differenceFits.Figaro, ...
    OUT.differenceFits.Pooled};
time = double(OUT.Nilson.timeMs(:))';
preferredColor = [0.10 0.38 0.76];
otherColor = [0.82 0.17 0.15];
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [90 90 1200 700]);
responseAxes = gobjects(1, 3);
differenceAxes = gobjects(1, 3);
for i = 1:3
    ax = axes(fig, 'Position', [0.07 + (i - 1) * 0.31 0.56 0.26 0.36]);
    responseAxes(i) = ax;
    group = groups{i};
    hold(ax, 'on');
    plot(ax, time, mean(group.preferred, 1, 'omitnan'), ...
        'Color', preferredColor, 'LineWidth', 1.8);
    plot(ax, time, mean(group.other, 1, 'omitnan'), ...
        'Color', otherColor, 'LineWidth', 1.8);
    xline(ax, 0, ':', 'Color', [0.45 0.45 0.45]);
    yline(ax, 0, ':', 'Color', [0.70 0.70 0.70]);
    xlim(ax, [time(1) time(end)]);
    set(ax, 'FontName', 'Arial', 'FontSize', 9, ...
        'TickDir', 'out', 'Box', 'off');
    title(ax, sprintf('%s | N=%d', group.monkey, group.nSites), ...
        'FontWeight', 'normal');
    if i == 1
        ylabel(ax, 'Response (prestimulus SD)');
        legend(ax, {'Preferred attended color', 'Other attended color'}, ...
            'Location', 'northwest', 'Box', 'off', 'FontSize', 8);
    end

    dax = axes(fig, 'Position', [0.07 + (i - 1) * 0.31 0.14 0.26 0.32]);
    differenceAxes(i) = dax;
    hold(dax, 'on');
    pairedDifference = group.preferred - group.other;
    drawMeanSEM(dax, time, pairedDifference, [0.22 0.22 0.22]);
    fit = fits{i};
    plot(dax, time, fit.prediction, '--', ...
        'Color', preferredColor, 'LineWidth', 1.7);
    xline(dax, fit.t50, '--', 'Color', preferredColor, ...
        'LineWidth', 0.8, 'HandleVisibility', 'off');
    xline(dax, 0, ':', 'Color', [0.45 0.45 0.45], ...
        'HandleVisibility', 'off');
    yline(dax, 0, ':', 'Color', [0.70 0.70 0.70], ...
        'HandleVisibility', 'off');
    xlim(dax, [time(1) time(end)]);
    set(dax, 'FontName', 'Arial', 'FontSize', 9, ...
        'TickDir', 'out', 'Box', 'off');
    xlabel(dax, 'Time from stimulus onset (ms)');
    text(dax, 0.98, 0.08, sprintf('t_{50} = %.0f ms', fit.t50), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', ...
        'Color', preferredColor, 'FontSize', 9);
    if i == 1
        ylabel(dax, 'Preferred - other (prestimulus SD)');
        legend(dax, {'Difference \pm SEM', 'Sigmoid fit'}, ...
            'Location', 'northwest', 'Box', 'off', 'FontSize', 8);
    end
end
responseLimits = cell2mat(get(responseAxes, 'YLim'));
set(responseAxes, 'YLim', ...
    [min(responseLimits(:, 1)) max(responseLimits(:, 2))]);
differenceLimits = cell2mat(get(differenceAxes, 'YLim'));
set(differenceAxes, 'YLim', ...
    [min(differenceLimits(:, 1)) max(differenceLimits(:, 2))]);
annotation(fig, 'textbox', [0.14 0.01 0.73 0.06], ...
    'String', ['Significant late color preference (paired p<0.05); ' ...
    'RF-overlap quartets excluded where RF center is known. ' ...
    'Sigmoid fit: 0-450 ms, zero baseline.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontName', 'Arial', 'FontSize', 8);
end

function drawMeanSEM(ax, time, values, color)
mu = mean(values, 1, 'omitnan');
sem = std(values, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(values), 1));
fill(ax, [time fliplr(time)], ...
    [mu + sem fliplr(mu - sem)], color, ...
    'FaceAlpha', 0.16, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
plot(ax, time, mu, 'Color', color, 'LineWidth', 1.7);
end

function fig = makePooledPanel(group, fit)
time = double(group.timeMs(:))';
preferredColor = [0.10 0.38 0.76];
otherColor = [0.82 0.17 0.15];
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [90 90 350 330]);
top = axes(fig, 'Position', [0.19 0.58 0.77 0.32]);
hold(top, 'on');
plot(top, time, mean(group.preferred, 1, 'omitnan'), ...
    'Color', preferredColor, 'LineWidth', 2.2);
plot(top, time, mean(group.other, 1, 'omitnan'), ...
    'Color', otherColor, 'LineWidth', 2.2);
xline(top, 0, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
yline(top, 0, ':', 'Color', [0.7 0.7 0.7], 'HandleVisibility', 'off');
xlim(top, [-200 500]);
ylim(top, [-0.5 3.5]);
set(top, 'XTickLabel', {}, 'FontName', 'Arial', 'FontSize', 14, ...
    'TickDir', 'out', 'Box', 'off');
ylabel(top, 'Response (SD)', 'FontName', 'Arial', 'FontSize', 15);
title(top, sprintf('Attended color IT (N=%d)', group.nSites), ...
    'FontName', 'Arial', 'FontSize', 16, 'FontWeight', 'normal');
legend(top, {'Preferred', 'Other'}, 'Location', 'northwest', ...
    'Box', 'off', 'FontSize', 13);

bottom = axes(fig, 'Position', [0.19 0.17 0.77 0.31]);
hold(bottom, 'on');
drawMeanSEM(bottom, time, group.preferred - group.other, ...
    [0.22 0.22 0.22]);
plot(bottom, time, fit.prediction, '--', ...
    'Color', preferredColor, 'LineWidth', 2.2);
xline(bottom, fit.t50, '--', 'Color', preferredColor, ...
    'LineWidth', 0.8, 'HandleVisibility', 'off');
xline(bottom, 0, ':', 'Color', [0.5 0.5 0.5], ...
    'HandleVisibility', 'off');
yline(bottom, 0, ':', 'Color', [0.7 0.7 0.7], ...
    'HandleVisibility', 'off');
xlim(bottom, [-200 500]);
ylim(bottom, [-0.1 0.6]);
set(bottom, 'FontName', 'Arial', 'FontSize', 14, ...
    'TickDir', 'out', 'Box', 'off', 'XTick', [-200 0 200 400]);
xlabel(bottom, 'Time (ms)', 'FontName', 'Arial', 'FontSize', 15);
ylabel(bottom, 'Preferred - other (SD)', ...
    'FontName', 'Arial', 'FontSize', 15);
text(bottom, 0.96, 0.83, sprintf('t_{50} = %.0f ms', fit.t50), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'Color', preferredColor, 'FontName', 'Arial', 'FontSize', 14);
end

function fit = fitDifference(group, fitWindowMs)
assert(exist('lsqcurvefit', 'file') == 2, ...
    'Existing Optimization Toolbox is required for the latency fit.');
time = double(group.timeMs(:))';
difference = mean(group.preferred - group.other, 1, 'omitnan');
mask = time >= fitWindowMs(1) & time <= fitWindowMs(2);
t = time(mask);
y = difference(mask);
amplitude = max(y);
assert(all(isfinite(y)) && amplitude > 0, ...
    '%s has no finite positive difference curve.', group.monkey);
model = @(parameters, x) parameters(1) ./ ...
    (1 + exp(-(x - parameters(2)) ./ parameters(3)));
lower = [0 -100 5];
upper = [3 * amplitude 550 400];
solver = optimoptions('lsqcurvefit', 'Display', 'off', ...
    'MaxIterations', 300, 'MaxFunctionEvaluations', 1200);
starts = [amplitude 150 40; amplitude 250 80; ...
    amplitude 350 120];
bestLoss = Inf;
for k = 1:size(starts, 1)
    [parameters, loss, ~, exitflag] = lsqcurvefit(model, ...
        starts(k, :), t, y, lower, upper, solver);
    if exitflag > 0 && loss < bestLoss
        bestLoss = loss;
        bestParameters = parameters;
    end
end
assert(isfinite(bestLoss), 'Sigmoid fit failed for %s.', group.monkey);
fit = struct('parameters', bestParameters, 't50', bestParameters(2), ...
    'prediction', model(bestParameters, time), ...
    'fitWindowMs', fitWindowMs, 'sse', bestLoss, ...
    'rSquared', 1 - bestLoss / sum((y - mean(y)).^2), ...
    'atBounds', any(abs(bestParameters - lower) < 1e-3 | ...
    abs(bestParameters - upper) < 1e-3));
fprintf('%s difference sigmoid: t50 %.1f ms, R2 %.3f, at bounds %d.\n', ...
    group.monkey, fit.t50, fit.rSquared, fit.atBounds);
end
