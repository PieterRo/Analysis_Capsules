function OUT = Plot_Capsule_RF_Color_Dprime_Early_NF(varargin)
%PLOT_CAPSULE_RF_COLOR_DPRIME_EARLY_NF RF-centered color tuning in both monkeys.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Window', 'early', @(x) any(strcmpi(string(x), ["early", "late"])));
p.addParameter('UseAbsPeakCorrection', false, ...
    @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
window = lower(char(opt.Window));
if strcmp(window, 'early')
    windowIndex = 2;
    windowMs = [40 240];
else
    windowIndex = 3;
    windowMs = [300 500];
end
stem = sprintf('Capsule_RF_color_dprime_%s', window);

cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    if opt.UseAbsPeakCorrection
        outputDir = fullfile(cfg.resultsDir, [stem '_IT_abspeak']);
    else
        outputDir = fullfile(cfg.resultsDir, stem);
    end
end
if opt.SaveOutputs && ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

monkeys = {'N', 'F'};
monkeyNames = {'Nilson', 'Figaro'};
areas = {'V1', 'V4', 'IT'};
allRows = table();
OUT = struct();
OUT.responseWindowMs = windowMs;
OUT.siteSelection = ['V1/V4: best color/window visual SNR > 0.7 ' ...
    '(Nilson) or > 0.5 (Figaro); IT: established functional inclusion. ' ...
    'All areas require a defined, in-bounds RF center.'];
OUT.contrast = ['Yellow minus purple at the same RF center in ' ...
    'complementary color-swapped stimulus pairs; overlap pairs excluded.'];
OUT.significance = 'Uncorrected paired color-swap p < 0.05; no d-prime cutoff.';
OUT.pooledDefinition = 'Concatenate eligible sites from both monkeys within each area.';
OUT.inclusionCaveat = ['The established IT functional population includes ' ...
    'sites selected for color tuning; its significant-site fraction is descriptive.'];
OUT.useAbsPeakCorrection = opt.UseAbsPeakCorrection;

for iMonkey = 1:2
    suffix = monkeys{iMonkey};
    if strcmp(suffix, 'N')
        responsePath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
        geometryDir = cfg.matDir;
        snrThreshold = 0.7;
        response = load_capsules_struct_exclusion_aware( ...
            responsePath, suffix, 'cfg', cfg);
    else
        responsePath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
        geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
        snrThreshold = 0.5;
        response = load_capsules_struct_exclusion_aware( ...
            responsePath, suffix, 'cfg', cfg, 'sessions', [1 2 3], ...
            'dayCol', 10, 'expectedMaxStim', 216);
    end
    assert(isequal(double(response.timeWindows(windowIndex, :)), windowMs), ...
        '%s response summary lacks the selected color window.', suffix);
    functionalIT = IT_functional_inclusion_N( ...
        'Monkey', suffix, 'VisualSNRThreshold', snrThreshold);

    for iArea = 1:3
        area = areas{iArea};
        geometry = load(fullfile(geometryDir, ...
            sprintf('Tall_%s_lines_%s.mat', area, suffix)));
        tall = geometry.(sprintf('Tall_%s', area));
        [~, order] = sort([tall.stimNum]);
        tall = tall(order);
        if isfield(geometry, 'RFrange')
            globalSites = double(geometry.RFrange(:));
        else
            assert(strcmp(area, 'V1'), ...
                'Only V1 geometry may omit RFrange.');
            globalSites = (1:height(tall(1).T))';
        end
        assert(numel(tall) == size(response.meanAct, 2) && ...
            height(tall(1).T) == numel(globalSites) && ...
            all(globalSites >= 1) && ...
            all(globalSites <= size(response.meanAct, 1)), ...
            '%s %s geometry and response dimensions differ.', suffix, area);

        localResponse = localizeResponse(response, globalSites);
        firstTable = tall(1).T;
        hasRF = logical(firstTable.inBounds) & ...
            isfinite(double(firstTable.x_px)) & ...
            isfinite(double(firstTable.y_px));
        if strcmp(area, 'IT')
            [found, index] = ismember(globalSites, ...
                double(functionalIT.siteIndexGlobal(:)));
            assert(all(found), 'IT site indices differ from functional inclusion.');
            included = logical(functionalIT.included(index));
        else
            snr = compute_snr_per_color_sites( ...
                localResponse, tall, (1:numel(globalSites))', ...
                'Verbose', false);
            bestSNR = max([snr.yellowEarly(:), snr.yellowLate(:), ...
                snr.purpleEarly(:), snr.purpleLate(:)], [], 2, 'omitnan');
            included = bestSNR > snrThreshold;
        end
        keep = find(included & hasRF & ...
            ~ismember(globalSites, analysis_excluded_sites(suffix)));
        assert(~isempty(keep), '%s %s has no eligible RF-defined sites.', ...
            suffix, area);
        if strcmp(area, 'IT') && opt.UseAbsPeakCorrection
            correctionPath = fullfile(cfg.resultsDir, ...
                'Capsule_abspeak_normalization', ...
                ['ObjAtt_lines_abspeak_factors_' monkeyNames{iMonkey} '.mat']);
            correction = load(correctionPath, 'C');
            if strcmp(suffix, 'N')
                corrected = load_capsules_struct_exclusion_aware( ...
                    responsePath, suffix, 'cfg', cfg, ...
                    'AbsPeakCorrection', correction.C);
            else
                corrected = load_capsules_struct_exclusion_aware( ...
                    responsePath, suffix, 'cfg', cfg, 'sessions', [1 2 3], ...
                    'dayCol', 10, 'expectedMaxStim', 216, ...
                    'AbsPeakCorrection', correction.C);
            end
            localResponse = localizeResponse(corrected, globalSites);
        end
        tuning = compute_color_tuning_balanced_sites( ...
            localResponse, tall, (1:numel(globalSites))', keep, ...
            'ExcludeOverlap', true, 'RequireComplementaryPair', true, ...
            'Verbose', false);
        colorTuning = tuning.(window);
        dprime = double(colorTuning.dprime(keep));
        pValue = double(colorTuning.pairedP(keep));
        nPairs = double(colorTuning.pairedNPairs(keep));
        valid = isfinite(dprime) & nPairs >= 2;
        siteTable = table(repmat(string(monkeyNames{iMonkey}), nnz(valid), 1), ...
            repmat(string(area), nnz(valid), 1), globalSites(keep(valid)), ...
            dprime(valid), pValue(valid), nPairs(valid), ...
            'VariableNames', {'Monkey', 'Area', 'SiteGlobal', ...
            'YellowMinusPurpleDprime', 'PairedP', 'NPairs'});
        allRows = [allRows; siteTable]; %#ok<AGROW>
        fprintf(['%s %s: %d included with RF; %d valid d-primes; ' ...
            '%d paired p<0.05; median %g pairs.\n'], ...
            monkeyNames{iMonkey}, area, numel(keep), nnz(valid), ...
            nnz(pValue(valid) < 0.05), median(nPairs(valid)));
    end
end

OUT.siteTable = allRows;
assert(~isempty(allRows), 'No RF color d-primes were available.');
axisLimit = max(abs(allRows.YellowMinusPurpleDprime));
axisLimit = max(0.5, ceil(axisLimit * 2) / 2);
edges = linspace(-axisLimit, axisLimit, 31);
OUT.histogramEdges = edges;
figSeparate = plotSeparate(allRows, monkeyNames, areas, edges, windowMs);
figPooled = plotPooled(allRows, areas, edges, windowMs);

if opt.SaveOutputs
    separateBase = fullfile(outputDir, [stem '_separate_NF']);
    pooledBase = fullfile(outputDir, [stem '_pooled_NF']);
    saveFigure(figSeparate, separateBase);
    saveFigure(figPooled, pooledBase);
    writetable(allRows, fullfile(outputDir, ...
        [stem '_sites_NF.csv']));
    save(fullfile(outputDir, [stem '_NF.mat']), 'OUT');
end
close(figSeparate);
close(figPooled);
end

function local = localizeResponse(response, globalSites)
local = response;
local.meanAct = response.meanAct(globalSites, :, :);
local.meanSqAct = response.meanSqAct(globalSites, :, :);
if ~isvector(response.nTrials)
    local.nTrials = response.nTrials(globalSites, :);
end
end

function fig = plotSeparate(T, monkeyNames, areas, edges, windowMs)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1320 660]);
sgtitle(sprintf('Capsule color at RF | %d-%d ms', windowMs));
for iMonkey = 1:2
    for iArea = 1:3
        subplot(2, 3, (iMonkey - 1) * 3 + iArea);
        use = T.Monkey == monkeyNames{iMonkey} & T.Area == areas{iArea};
        bars = plotHistogram(T(use, :), edges);
        title(sprintf('%s %s | N=%d, significant=%d', ...
            monkeyNames{iMonkey}, areas{iArea}, nnz(use), ...
            nnz(T.PairedP(use) < 0.05)));
        if iArea == 1
            ylabel('Recording sites');
        end
        if iMonkey == 2
            xlabel('Yellow - purple d''');
        end
        if iMonkey == 1 && iArea == 3
            legend(bars, {'Not significant', 'Purple, p<0.05', ...
                'Yellow, p<0.05'}, 'Location', 'northeast', 'Box', 'off');
        end
    end
end
end

function fig = plotPooled(T, areas, edges, windowMs)
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1320 355]);
sgtitle(sprintf('Capsule color at RF | Nilson + Figaro | %d-%d ms', windowMs));
for iArea = 1:3
    subplot(1, 3, iArea);
    use = T.Area == areas{iArea};
    bars = plotHistogram(T(use, :), edges);
    title(sprintf('%s | N=%d, significant=%d', ...
        areas{iArea}, nnz(use), nnz(T.PairedP(use) < 0.05)));
    xlabel('Yellow - purple d''');
    if iArea == 1
        ylabel('Recording sites');
    end
    if iArea == 3
        legend(bars, {'Not significant', 'Purple, p<0.05', ...
            'Yellow, p<0.05'}, 'Location', 'northeast', 'Box', 'off');
    end
end
end

function bars = plotHistogram(T, edges)
value = T.YellowMinusPurpleDprime;
sig = isfinite(T.PairedP) & T.PairedP < 0.05;
counts = [histcounts(value(~sig), edges); ...
    histcounts(value(sig & value < 0), edges); ...
    histcounts(value(sig & value > 0), edges)]';
centers = (edges(1:end-1) + edges(2:end)) / 2;
bars = bar(centers, counts, 1, 'stacked', 'EdgeColor', 'none');
bars(1).FaceColor = [0.82 0.83 0.84];
bars(2).FaceColor = [0.46 0.26 0.62];
bars(3).FaceColor = [0.78 0.55 0.02];
hold on;
xline(0, 'Color', [0.28 0.28 0.28], 'LineWidth', 0.8);
xlim([edges(1) edges(end)]);
set(gca, 'Box', 'off', 'FontName', 'Arial', 'FontSize', 10);
end

function saveFigure(fig, basePath)
set(fig, 'PaperPositionMode', 'auto');
print(fig, [basePath '.svg'], '-dsvg');
print(fig, [basePath '.png'], '-dpng', '-r180');
end
