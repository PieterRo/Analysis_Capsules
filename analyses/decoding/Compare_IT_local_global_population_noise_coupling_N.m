function OUT = Compare_IT_local_global_population_noise_coupling_N(varargin)
%COMPARE_IT_LOCAL_GLOBAL_POPULATION_NOISE_COUPLING_N Spatial-scale test.
% For each IT site with an RF center, compare noise coupling to the K
% nearest RF centers with coupling to repeated random K-site populations.

p = inputParser;
p.addParameter('NumNeighbors', 20, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('NumRandomSubsets', 500, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 10 && x == floor(x));
p.addParameter('NumBootstraps', 5000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 140930, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MakeFigure', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

cfg = config();
noiseFile = fullfile(cfg.repoRoot, 'results', ...
    'Trial_noise_coupling_V1_V4_ITfunctional_N.mat');
tuningFile = fullfile(cfg.repoRoot, 'results', ...
    'Population_coupling_attention_V1_V4_ITfunctional_N.mat');
assert(isfile(noiseFile) && isfile(tuningFile), ...
    'The functional-IT noise or tuning result is missing.');
noiseData = load(noiseFile, 'OUT');
tuningData = load(tuningFile, 'OUT');
N = noiseData.OUT;
T = tuningData.OUT;
assert(isequal(N.globalSites(:), T.globalSites(:)), ...
    'Noise and tuning site orders differ.');

itRowsAll = N.areaPosition{3}(:);
itSitesAll = double(N.globalSites(itRowsAll));
geometry = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), 'Tall_IT');
rfTable = geometry.Tall_IT(1).T;
localSites = itSitesAll - 768;
centerAll = [double(rfTable.x_px(localSites)), ...
    double(rfTable.y_px(localSites))];
hasCenter = all(isfinite(centerAll), 2) & centerAll(:, 1) >= 1 & ...
    centerAll(:, 1) <= 1024 & centerAll(:, 2) >= 1 & ...
    centerAll(:, 2) <= 768;
attentionAll = double(T.attentionDprime(itRowsAll));
sensoryAll = double(T.sensoryDprime(itRowsAll));
eligible = hasCenter & isfinite(attentionAll) & isfinite(sensoryAll);
assert(nnz(eligible) > opt.NumNeighbors + 2, ...
    'Too few IT sites have RF centers and complete tuning measures.');

itRows = itRowsAll(eligible);
itSites = itSitesAll(eligible);
center = centerAll(eligible, :);
attention = attentionAll(eligible);
sensory = sensoryAll(eligible);
nSites = numel(itSites);
nTrials = numel(N.trialIndex);

dx = center(:, 1) - center(:, 1)';
dy = center(:, 2) - center(:, 2)';
distancePx = hypot(dx, dy);
distancePx(1:nSites+1:end) = Inf;
[sortedDistancePx, nearestOrder] = sort(distancePx, 2, 'ascend');
nearestSite = nearestOrder(:, 1:opt.NumNeighbors);
nearestRadiusPx = sortedDistancePx(:, opt.NumNeighbors);
calibration = load(fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat'), 'pixperdeg');
pixelsPerDegree = double(calibration.pixperdeg);
nearestRadiusDeg = nearestRadiusPx / pixelsPerDegree;

localCoupling = nan(nSites, 2);
randomCoupling = nan(nSites, 2);
fullCoupling = nan(nSites, 2);
randomCouplingBySubset = nan(nSites, opt.NumRandomSubsets, 2);
previousState = rng;
cleanup = onCleanup(@() rng(previousState));
rng(opt.RandomSeed, 'twister');

fprintf(['IT local/global noise coupling: %d RF-center sites, %d trials; ' ...
    'K=%d, %d random subsets.\n'], nSites, nTrials, ...
    opt.NumNeighbors, opt.NumRandomSubsets);
for window = 1:2
    focal = double(N.stimulusResidual(itRows, :, window));
    scale = double(N.siteResidualSD(itRows, window));
    assert(all(isfinite(focal(:))) && all(scale > 0), ...
        'IT residual responses or scales are invalid.');
    z = focal ./ scale;

    nearestColumn = reshape(nearestSite', [], 1);
    localWeights = sparse(repelem((1:nSites)', opt.NumNeighbors), ...
        nearestColumn, 1, nSites, nSites);
    localSignal = localWeights * z;
    localCoupling(:, window) = rowCorrelation(focal, localSignal);

    originalAllIT = double(N.coupling(window, 3).r(itRows));
    fullCoupling(:, window) = originalAllIT;

    allSite = (1:nSites)';
    for subset = 1:opt.NumRandomSubsets
        rowIndex = repelem(allSite, opt.NumNeighbors);
        columnIndex = zeros(nSites * opt.NumNeighbors, 1);
        for focalSite = 1:nSites
            candidate = allSite(allSite ~= focalSite);
            selected = candidate(randperm(nSites - 1, opt.NumNeighbors));
            rows = (focalSite - 1) * opt.NumNeighbors + ...
                (1:opt.NumNeighbors);
            columnIndex(rows) = selected;
        end
        randomWeights = sparse(rowIndex, columnIndex, 1, nSites, nSites);
        randomSignal = randomWeights * z;
        randomCouplingBySubset(:, subset, window) = ...
            rowCorrelation(focal, randomSignal);
        if mod(subset, 100) == 0 || subset == opt.NumRandomSubsets
            fprintf('  window %d/2: random subsets %d/%d\n', ...
                window, subset, opt.NumRandomSubsets);
        end
    end
    randomCoupling(:, window) = tanh(mean(atanhSafe( ...
        randomCouplingBySubset(:, :, window)), 2));
end

measureNames = {'Nearest 20', 'Random 20', 'Full IT'};
couplingByMeasure = cat(3, localCoupling, randomCoupling, fullCoupling);
partialR = nan(2, 3);
partialP = nan(2, 3);
bootstrapR = nan(opt.NumBootstraps, 2, 3);
bootstrapDifference = nan(opt.NumBootstraps, 2);
for window = 1:2
    for measure = 1:3
        x = couplingByMeasure(:, window, measure);
        [partialR(window, measure), partialP(window, measure)] = ...
            partialcorr(x, attention, sensory, 'Type', 'Pearson');
    end
    for bootstrap = 1:opt.NumBootstraps
        rows = randi(nSites, nSites, 1);
        for measure = 1:3
            bootstrapR(bootstrap, window, measure) = partialRFast( ...
                couplingByMeasure(rows, window, measure), ...
                attention(rows), sensory(rows));
        end
        bootstrapDifference(bootstrap, window) = ...
            bootstrapR(bootstrap, window, 1) - ...
            bootstrapR(bootstrap, window, 2);
    end
end
bootstrapCI = squeeze(prctile(bootstrapR, [2.5 97.5], 1));
differenceCI = prctile(bootstrapDifference, [2.5 97.5], 1);
differenceP = nan(2, 1);
for window = 1:2
    difference = bootstrapDifference(:, window);
    differenceP(window) = min(1, 2 * min( ...
        (1 + nnz(difference <= 0)) / (opt.NumBootstraps + 1), ...
        (1 + nnz(difference >= 0)) / (opt.NumBootstraps + 1)));
end

windowName = ["Prestimulus -200 to 0 ms"; "Stimulus 300 to 500 ms"];
summaryTable = table();
for window = 1:2
    for measure = 1:3
        row = table(windowName(window), string(measureNames{measure}), ...
            partialR(window, measure), partialP(window, measure), ...
            bootstrapCI(1, window, measure), ...
            bootstrapCI(2, window, measure), nSites, ...
            'VariableNames', {'Window','Population','PartialR', ...
            'PartialP','BootstrapCILow','BootstrapCIHigh','NSites'});
        summaryTable = [summaryTable; row]; %#ok<AGROW>
    end
end
differenceTable = table(windowName, ...
    partialR(:, 1) - partialR(:, 2), differenceCI(1, :)', ...
    differenceCI(2, :)', differenceP, ...
    'VariableNames', {'Window','LocalMinusRandomPartialR', ...
    'BootstrapCILow','BootstrapCIHigh','BootstrapP'});

groupName = strings(4, 1);
groupWindow = strings(4, 1);
groupN = zeros(4, 1);
groupMeanAttention = nan(4, 1);
groupMeanSensory = nan(4, 1);
groupMeanFullCoupling = nan(4, 1);
groupPartialR = nan(4, 1);
groupPartialP = nan(4, 1);
diagnosticRow = 0;
for window = 1:2
    fullAll = double(N.coupling(window, 3).r(itRowsAll));
    for group = 1:2
        diagnosticRow = diagnosticRow + 1;
        selected = hasCenter;
        label = "RF center available";
        if group == 2
            selected = ~hasCenter;
            label = "RF center unavailable";
        end
        valid = selected & isfinite(fullAll) & ...
            isfinite(attentionAll) & isfinite(sensoryAll);
        groupName(diagnosticRow) = label;
        groupWindow(diagnosticRow) = windowName(window);
        groupN(diagnosticRow) = nnz(valid);
        groupMeanAttention(diagnosticRow) = mean(attentionAll(valid));
        groupMeanSensory(diagnosticRow) = mean(sensoryAll(valid));
        groupMeanFullCoupling(diagnosticRow) = mean(fullAll(valid));
        if groupN(diagnosticRow) >= 5
            [groupPartialR(diagnosticRow), groupPartialP(diagnosticRow)] = ...
                partialcorr(fullAll(valid), attentionAll(valid), ...
                sensoryAll(valid), 'Type', 'Pearson');
        end
    end
end
rfCenterGroupTable = table(groupWindow, groupName, groupN, ...
    groupMeanAttention, groupMeanSensory, groupMeanFullCoupling, ...
    groupPartialR, groupPartialP, 'VariableNames', ...
    {'Window','RFGroup','NSites','MeanAttentionDprime', ...
    'MeanSensoryDprime','MeanFullITCoupling','WithinGroupPartialR', ...
    'WithinGroupPartialP'});

OUT = struct();
OUT.monkey = 'Mr Nilson';
OUT.region = 'IT';
OUT.ITSelection = 'functional';
OUT.windowSampled = N.windowSampled;
OUT.trialIndex = N.trialIndex;
OUT.stimulus = N.stimulus;
OUT.siteIndexGlobal = itSites;
OUT.rfCenterPx = center;
OUT.numSites = nSites;
OUT.numNeighbors = opt.NumNeighbors;
OUT.numRandomSubsets = opt.NumRandomSubsets;
OUT.numBootstraps = opt.NumBootstraps;
OUT.randomSeed = opt.RandomSeed;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.nearestSiteIndexWithinAnalysis = nearestSite;
OUT.nearestRadiusDeg = nearestRadiusDeg;
OUT.medianNearestRadiusDeg = median(nearestRadiusDeg);
OUT.nearestRadiusIQRDeg = prctile(nearestRadiusDeg, [25 75]);
OUT.attentionDprime = attention;
OUT.sensoryDprime = sensory;
OUT.localCoupling = localCoupling;
OUT.randomCoupling = randomCoupling;
OUT.fullITCoupling = fullCoupling;
OUT.randomCouplingBySubset = randomCouplingBySubset;
OUT.partialR = partialR;
OUT.partialP = partialP;
OUT.bootstrapCI = bootstrapCI;
OUT.localMinusRandomBootstrap = bootstrapDifference;
OUT.localMinusRandomCI = differenceCI;
OUT.localMinusRandomP = differenceP;
OUT.summaryTable = summaryTable;
OUT.differenceTable = differenceTable;
OUT.rfCenterGroupTable = rfCenterGroupTable;
OUT.noiseFile = noiseFile;
OUT.tuningFile = tuningFile;
OUT.definition = ['Nearest population: K other functional IT sites with ' ...
    'the closest RF centers. Random population: Fisher-z mean coupling ' ...
    'over repeated K-site samples from the same RF-center site pool. ' ...
    'Full IT is the original leave-one-out 159-site population.'];
OUT.inference = ['Partial Pearson correlation across sites between ' ...
    'attention d-prime and coupling, controlling sensory d-prime. ' ...
    'Bootstrap intervals resample focal sites; p-values are exploratory.'];

stem = 'IT_local_vs_global_population_noise_coupling_ITfunctional_N';
OUT.resultFile = fullfile(cfg.repoRoot, 'results', [stem '.mat']);
OUT.summaryFile = fullfile(cfg.repoRoot, 'results', [stem '_summary.csv']);
OUT.differenceFile = fullfile(cfg.repoRoot, 'results', ...
    [stem '_local_vs_random.csv']);
OUT.rfCenterGroupFile = fullfile(cfg.repoRoot, 'results', ...
    [stem '_rf_center_groups.csv']);
OUT.figureFile = fullfile(cfg.repoRoot, 'results', [stem '.png']);
OUT.pdfFile = fullfile(cfg.repoRoot, 'results', [stem '.pdf']);

fig = [];
if opt.MakeFigure
    fig = makeFigure(OUT, couplingByMeasure, bootstrapCI, ...
        measureNames, windowName);
end
if opt.SaveOutputs
    save(OUT.resultFile, 'OUT', '-v7.3');
    writetable(summaryTable, OUT.summaryFile);
    writetable(differenceTable, OUT.differenceFile);
    writetable(rfCenterGroupTable, OUT.rfCenterGroupFile);
    if ~isempty(fig)
        print(fig, OUT.figureFile, '-dpng', '-r250');
        set(fig, 'PaperUnits', 'inches', 'PaperSize', [15.5 8.8], ...
            'PaperPosition', [0 0 15.5 8.8]);
        print(fig, OUT.pdfFile, '-dpdf', '-painters');
    end
end
if ~isempty(fig)
    OUT.figure = fig;
end

fprintf('  Median radius to neighbor %d: %.2f deg (IQR %.2f-%.2f).\n', ...
    opt.NumNeighbors, OUT.medianNearestRadiusDeg, ...
    OUT.nearestRadiusIQRDeg(1), OUT.nearestRadiusIQRDeg(2));
disp(summaryTable);
disp(differenceTable);
disp(rfCenterGroupTable);
end

function r = rowCorrelation(x, y)
x = x - mean(x, 2);
y = y - mean(y, 2);
denominator = sqrt(sum(x .^ 2, 2) .* sum(y .^ 2, 2));
r = sum(x .* y, 2) ./ denominator;
r(denominator <= 0) = NaN;
end

function z = atanhSafe(r)
limit = 1 - 1e-12;
z = atanh(min(limit, max(-limit, r)));
end

function r = partialRFast(x, y, z)
design = [ones(numel(z), 1), z(:)];
xResidual = x(:) - design * (design \ x(:));
yResidual = y(:) - design * (design \ y(:));
r = corr(xResidual, yResidual, 'Type', 'Pearson');
end

function fig = makeFigure(OUT, coupling, bootstrapCI, measureNames, windowName)
fig = figure('Color', 'w', 'Position', [60 60 1550 880], ...
    'Visible', 'off');
colors = [0.12 0.48 0.49; 0.45 0.49 0.52; 0.82 0.36 0.19];
for window = 1:2
    for measure = 1:2
        ax = subplot(2, 3, (window - 1) * 3 + measure);
        [xResidual, yResidual] = residualPair( ...
            coupling(:, window, measure), OUT.attentionDprime, ...
            OUT.sensoryDprime);
        scatter(ax, xResidual, yResidual, 34, colors(measure, :), ...
            'filled', 'MarkerFaceAlpha', 0.65);
        hold(ax, 'on');
        coefficient = polyfit(xResidual, yResidual, 1);
        xFit = linspace(min(xResidual), max(xResidual), 100);
        plot(ax, xFit, polyval(coefficient, xFit), '-', ...
            'Color', colors(measure, :), 'LineWidth', 2.2);
        xline(ax, 0, ':', 'Color', [0.65 0.67 0.68]);
        yline(ax, 0, ':', 'Color', [0.65 0.67 0.68]);
        xlabel(ax, 'Coupling residual after sensory d''');
        ylabel(ax, 'Attention d'' residual');
        title(ax, sprintf('%s | %s\nr = %.2f, p = %.3g', ...
            windowName(window), measureNames{measure}, ...
            OUT.partialR(window, measure), ...
            OUT.partialP(window, measure)));
        grid(ax, 'on');
        box(ax, 'off');
        set(ax, 'FontSize', 12);
    end

    ax = subplot(2, 3, window * 3);
    value = OUT.partialR(window, :);
    low = value - squeeze(bootstrapCI(1, window, :))';
    high = squeeze(bootstrapCI(2, window, :))' - value;
    bar(ax, 1:3, value, 0.70, 'FaceColor', 'flat', ...
        'CData', colors, 'EdgeColor', 'none');
    hold(ax, 'on');
    errorbar(ax, 1:3, value, low, high, 'k.', 'LineWidth', 1.4, ...
        'CapSize', 10);
    yline(ax, 0, ':', 'Color', [0.55 0.58 0.59]);
    set(ax, 'XTick', 1:3, 'XTickLabel', measureNames, ...
        'FontSize', 12);
    ylabel(ax, 'Partial correlation with attention d''');
    title(ax, sprintf(['%s comparison\nlocal - random = %.2f, ' ...
        'bootstrap p = %.3g'], windowName(window), ...
        OUT.partialR(window, 1) - OUT.partialR(window, 2), ...
        OUT.localMinusRandomP(window)));
    ylim(ax, [-0.65 0.30]);
    grid(ax, 'on');
    box(ax, 'off');
end
sgtitle(sprintf(['Nilson IT: attention tuning versus spatially local and ' ...
    'global population noise coupling | N=%d RF-center sites'], ...
    OUT.numSites), 'FontWeight', 'bold', 'FontSize', 18);
annotation(fig, 'textbox', [0.08 0.005 0.84 0.055], ...
    'String', sprintf(['Nearest %d uses RF-center distance; random %d ' ...
    'uses the same number of sites. Full IT is the original 159-site ' ...
    'population. Error bars: site-bootstrap 95%% CI.'], ...
    OUT.numNeighbors, OUT.numNeighbors), 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'FontSize', 11.5, ...
    'Color', [0.25 0.28 0.29]);
end

function [xResidual, yResidual] = residualPair(x, y, z)
design = [ones(numel(z), 1), z(:)];
xResidual = x(:) - design * (design \ x(:));
yResidual = y(:) - design * (design \ y(:));
end
