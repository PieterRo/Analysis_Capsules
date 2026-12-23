function OUT = Analyze_Comp4_Attention_Index_Histograms(varargin)
%ANALYZE_COMP4_ATTENTION_INDEX_HISTOGRAMS Compare T and D at object-only RFs.

p = inputParser;
p.addParameter('SNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.addParameter('MinimumTrialsPerStimulus', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
p.addParameter('MinimumQuartetsPerSite', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
p.addParameter('Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
p.addParameter('IndexClip', 2, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('ITSiteSelection', 'visual', ...
    @(x) ischar(x) || (isstring(x) && isscalar(x)));
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.addParameter('Visible', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
itSiteSelection = string(opt.ITSiteSelection);
assert(ismember(itSiteSelection, ["visual" "rf"]), ...
    'ITSiteSelection must be visual or rf.');

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
figuresDir = fullfile(cfg.resultsRoot, 'Comp4', 'figures');
rfFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
responseFile = fullfile(metadataDir, ...
    'comp4_responses_3window_raw_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp4_visual_responsiveness_color_windows.mat');
assert(isfile(rfFile), 'Missing %s.', rfFile);
assert(isfile(responseFile), 'Missing %s.', responseFile);
assert(isfile(selectionFile), 'Missing %s.', selectionFile);

RFData = load(rfFile, 'OUT');
ResponseData = load(responseFile, 'OUT');
SelectionData = load(selectionFile, 'resultToSave');
RF = RFData.OUT;
R = ResponseData.OUT;
siteTable = SelectionData.resultToSave.siteTable;
assert(size(R.meanAct, 2) == numel(RF.Tall_Comp4), ...
    'Response and RF metadata have different stimulus counts.');
assert(size(R.meanAct, 3) >= 3 && ...
    isequal(double(R.timeWindows(3,:)), [300 500]), ...
    'Expected the third response window to be 300-500 ms.');

trialCounts = validateAndGetTrialCounts(R);
quartetTrialCounts = reshape(trialCounts, 4, []).';
eligibleQuartets = find(all( ...
    quartetTrialCounts >= opt.MinimumTrialsPerStimulus, 2));
excludedQuartets = find(~all( ...
    quartetTrialCounts >= opt.MinimumTrialsPerStimulus, 2));

areaNames = ["V1"; "V4"; "IT"];
areaResultCells = cell(numel(areaNames), 1);
for areaIndex = 1:numel(areaNames)
    areaName = areaNames(areaIndex);
    if areaName == "IT" && itSiteSelection == "rf"
        selected = string(siteTable.area) == areaName & ...
            siteTable.hasInBoundsRF & ...
            isfinite(siteTable.muSpont) & ...
            isfinite(siteTable.sdSpont) & siteTable.sdSpont > 0;
    else
        selected = string(siteTable.area) == areaName & ...
            isfinite(siteTable.bestColorSeparated) & ...
            siteTable.bestColorSeparated > opt.SNRThreshold;
    end
    selectedSites = double(siteTable.site(selected));
    areaResultCells{areaIndex} = analyzeArea( ...
        areaName, selectedSites, eligibleQuartets, RF.Tall_Comp4, ...
        R, siteTable, opt.MinimumQuartetsPerSite, opt.Alpha);
end
areaResults = vertcat(areaResultCells{:});

visibleState = 'on';
if ~opt.Visible
    visibleState = 'off';
end
h = figure('Color', 'w', 'Visible', visibleState, ...
    'Name', 'Comp4 attention-index histograms', ...
    'NumberTitle', 'off', 'Position', [80 140 1700 560]);
layout = tiledlayout(h, 1, 3, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
edges = linspace(-opt.IndexClip, opt.IndexClip, 31);
for areaIndex = 1:numel(areaNames)
    result = areaResults(areaIndex);
    valid = result.siteTable.validSite;
    significant = valid & result.siteTable.pValue < opt.Alpha;
    rawAll = result.siteTable.attentionIndex(valid);
    rawSignificant = result.siteTable.attentionIndex(significant);
    displayAll = max(min(rawAll, opt.IndexClip), -opt.IndexClip);
    displaySignificant = max(min( ...
        rawSignificant, opt.IndexClip), -opt.IndexClip);

    ax = nexttile(layout, areaIndex);
    histogram(ax, displayAll, 'BinEdges', edges, ...
        'FaceColor', [0.80 0.80 0.80], 'EdgeColor', 'none');
    hold(ax, 'on');
    histogram(ax, displaySignificant, 'BinEdges', edges, ...
        'FaceColor', [0.85 0.20 0.20], 'EdgeColor', 'none');
    xline(ax, 0, ':', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.1);
    xlim(ax, [-opt.IndexClip opt.IndexClip]);
    grid(ax, 'on');
    box(ax, 'off');
    xlabel(ax, 'Attention index');
    ylabel(ax, 'Number of sites');
    title(ax, sprintf('%s: all N=%d; p<%.2f uncorrected N=%d', ...
        areaNames(areaIndex), nnz(valid), opt.Alpha, nnz(significant)), ...
        'FontWeight', 'bold');
    legend(ax, 'All included sites', 'Significant sites', ...
        'Location', 'best');

    areaResults(areaIndex).nClippedAll = ...
        nnz(abs(rawAll) > opt.IndexClip);
    areaResults(areaIndex).nClippedSignificant = ...
        nnz(abs(rawSignificant) > opt.IndexClip);
end
if itSiteSelection == "rf"
    selectionLabel = sprintf('V1/V4 SNR > %.1f; IT in-bounds RF', ...
        opt.SNRThreshold);
else
    selectionLabel = sprintf('SNR > %.1f', opt.SNRThreshold);
end
title(layout, {['Comp4 attention index at monkey-only or ' ...
    'crocodile-only RFs, 300-500 ms'], ...
    sprintf(['%s; %d/%d quartets; at least %d quartets/site; ' ...
    'paired T-D test across quartets'], selectionLabel, ...
    numel(eligibleQuartets), size(quartetTrialCounts, 1), ...
    opt.MinimumQuartetsPerSite)}, 'FontWeight', 'bold');
xlabel(layout, ['Index = (T-D)/abs(mean(T,D)); T and D are ' ...
    'spontaneous-normalized and color-balanced. Values clipped at +/-2 ' ...
    'for display only.']);

summary = table(areaNames, ...
    arrayfun(@(x) numel(x.selectedSites), areaResults), ...
    arrayfun(@(x) nnz(x.siteTable.validSite), areaResults), ...
    arrayfun(@(x) nnz(x.siteTable.validSite & ...
        x.siteTable.pValue < opt.Alpha), areaResults), ...
    arrayfun(@(x) median(x.siteTable.nQuartets( ...
        x.siteTable.validSite)), areaResults), ...
    arrayfun(@(x) median(x.siteTable.attentionIndex( ...
        x.siteTable.validSite)), areaResults), ...
    'VariableNames', {'area', 'nSNRSelected', 'nValid', ...
    'nSignificant', 'medianQuartets', 'medianAttentionIndex'});
if itSiteSelection == "rf"
    summary.Properties.VariableNames{'nSNRSelected'} = 'nSelectedSites';
end

OUT = struct();
OUT.description = ['Comp4 attention index for SNR-selected sites with RF ' ...
    'centers on monkey only or crocodile only. Within each quartet, T and ' ...
    'D each average one purple and one yellow condition. Significance is ' ...
    'a paired test of quartet-level T-D differences.'];
if itSiteSelection == "rf"
    OUT.description = [OUT.description ' IT candidates additionally ' ...
        'include sites below the visual threshold with an in-bounds RF ' ...
        'estimate and valid spontaneous normalization.'];
end
OUT.area = areaResults;
OUT.summary = summary;
OUT.eligibleQuartets = eligibleQuartets;
OUT.excludedQuartets = excludedQuartets;
OUT.quartetTrialCounts = quartetTrialCounts;
OUT.options = opt;
OUT.itSiteSelection = itSiteSelection;
OUT.sourceRFFile = rfFile;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = selectionFile;
OUT.figure = h;

fprintf('Comp4 attention-index summary\n');
fprintf('  Eligible quartets: %d/%d; excluded:', ...
    numel(eligibleQuartets), size(quartetTrialCounts, 1));
fprintf(' %d', excludedQuartets);
fprintf('\n');
disp(summary);

if opt.SaveOutputs
    if exist(figuresDir, 'dir') ~= 7
        mkdir(figuresDir);
    end
    stem = 'comp4_attention_index_histograms_V1_V4_IT_300_500ms';
    if itSiteSelection == "rf"
        stem = [stem '_IT_inbounds_RF'];
    end
    pngFile = fullfile(figuresDir, [stem '.png']);
    pdfFile = fullfile(figuresDir, [stem '.pdf']);
    figFile = fullfile(figuresDir, [stem '.fig']);
    resultFile = fullfile(metadataDir, [stem '.mat']);
    print(h, pngFile, '-dpng', '-r220');
    print(h, pdfFile, '-dpdf', '-bestfit');
    savefig(h, figFile);
    resultToSave = rmfield(OUT, 'figure');
    save(resultFile, 'resultToSave', '-v7.3');
    OUT.pngFile = pngFile;
    OUT.pdfFile = pdfFile;
    OUT.figFile = figFile;
    OUT.resultFile = resultFile;
    fprintf('Saved %s\n', pngFile);
    fprintf('Saved %s\n', pdfFile);
end
end


function result = analyzeArea(areaName, sites, eligibleQuartets, Tall, ...
    R, selectionTable, minimumQuartets, alpha)
nSites = numel(sites);
nQuartets = numel(eligibleQuartets);
targetByQuartet = nan(nSites, nQuartets);
distractorByQuartet = nan(nSites, nQuartets);
rfObject = strings(nSites, nQuartets);

muSpont = selectionTable.muSpont(sites);
sdSpont = selectionTable.sdSpont(sites);
assert(all(isfinite(muSpont) & isfinite(sdSpont) & sdSpont > 0), ...
    'Selected %s sites lack valid spontaneous normalization.', areaName);

for quartetIndex = 1:nQuartets
    quartet = eligibleQuartets(quartetIndex);
    stimuli = 4 * (quartet - 1) + (1:4);
    T = Tall(stimuli(1)).T;
    onMonkey = logical(T.onMonkey(sites));
    onCrocodile = logical(T.onCrocodile(sites));
    objectOnly = xor(onMonkey, onCrocodile);
    rfObject(onMonkey & ~onCrocodile, quartetIndex) = "monkey";
    rfObject(onCrocodile & ~onMonkey, quartetIndex) = "crocodile";

    response = double(squeeze(R.meanAct(sites, stimuli, 3)));
    if nSites == 1
        response = reshape(response, 1, 4);
    end
    response = (response - muSpont) ./ sdSpont;
    attendedObject = string({Tall(stimuli).attendedObject});
    assert(nnz(attendedObject == "monkey") == 2 && ...
        nnz(attendedObject == "crocodile") == 2, ...
        'Quartet %d is not balanced across attended objects.', quartet);
    monkeyColor = string({Tall(stimuli).monkeyColor});
    crocodileColor = string({Tall(stimuli).crocodileColor});
    assertColorBalance(monkeyColor, attendedObject == "monkey", quartet, ...
        'monkey');
    assertColorBalance(crocodileColor, ...
        attendedObject == "crocodile", quartet, 'crocodile');

    monkeyRows = objectOnly & onMonkey;
    crocodileRows = objectOnly & onCrocodile;
    targetByQuartet(monkeyRows, quartetIndex) = mean( ...
        response(monkeyRows, attendedObject == "monkey"), 2);
    distractorByQuartet(monkeyRows, quartetIndex) = mean( ...
        response(monkeyRows, attendedObject == "crocodile"), 2);
    targetByQuartet(crocodileRows, quartetIndex) = mean( ...
        response(crocodileRows, attendedObject == "crocodile"), 2);
    distractorByQuartet(crocodileRows, quartetIndex) = mean( ...
        response(crocodileRows, attendedObject == "monkey"), 2);
end

nUsed = sum(isfinite(targetByQuartet) & ...
    isfinite(distractorByQuartet), 2);
muT = mean(targetByQuartet, 2, 'omitnan');
muD = mean(distractorByQuartet, 2, 'omitnan');
denominator = abs((muT + muD) / 2);
denominator(denominator < 1e-6) = 1e-6;
attentionIndex = (muT - muD) ./ denominator;
pValue = nan(nSites, 1);
tStatistic = nan(nSites, 1);
for siteIndex = 1:nSites
    valid = isfinite(targetByQuartet(siteIndex,:)) & ...
        isfinite(distractorByQuartet(siteIndex,:));
    if nnz(valid) >= minimumQuartets
        differences = targetByQuartet(siteIndex,valid) - ...
            distractorByQuartet(siteIndex,valid);
        [pValue(siteIndex), tStatistic(siteIndex)] = ...
            pairedDifferencePvalue(differences);
    end
end
validSite = nUsed >= minimumQuartets & isfinite(attentionIndex) & ...
    isfinite(pValue);

siteTable = table(sites(:), repmat(areaName, nSites, 1), nUsed, ...
    muT, muD, attentionIndex, pValue, tStatistic, validSite, ...
    'VariableNames', {'site', 'area', 'nQuartets', 'muT', 'muD', ...
    'attentionIndex', 'pValue', 'tStatistic', 'validSite'});

result = struct();
result.area = areaName;
result.selectedSites = sites;
result.siteTable = siteTable;
result.targetByQuartet = targetByQuartet;
result.distractorByQuartet = distractorByQuartet;
result.rfObjectByQuartet = rfObject;
result.eligibleQuartets = eligibleQuartets;
result.minimumQuartets = minimumQuartets;
result.alpha = alpha;
end


function assertColorBalance(objectColor, objectAttended, quartet, objectName)
targetColors = objectColor(objectAttended);
distractorColors = objectColor(~objectAttended);
expected = ["purple" "yellow"];
assert(isequal(sort(targetColors), sort(expected)) && ...
    isequal(sort(distractorColors), sort(expected)), ...
    'Quartet %d does not color-balance %s T and D.', quartet, objectName);
end


function [pValue, tStatistic] = pairedDifferencePvalue(differences)
differences = double(differences(:));
differences = differences(isfinite(differences));
n = numel(differences);
meanDifference = mean(differences);
sdDifference = std(differences, 0);
if sdDifference <= 1e-12
    if abs(meanDifference) <= 1e-12
        pValue = 1;
        tStatistic = 0;
    else
        pValue = 0;
        tStatistic = sign(meanDifference) * Inf;
    end
    return;
end
tStatistic = meanDifference / (sdDifference / sqrt(n));
degreesOfFreedom = n - 1;
if exist('tcdf', 'file') == 2 || exist('tcdf', 'builtin') == 5
    pValue = 2 * tcdf(-abs(tStatistic), degreesOfFreedom);
else
    pValue = erfc(abs(tStatistic) / sqrt(2));
end
end


function trialCounts = validateAndGetTrialCounts(R)
nObservations = double(R.nObservations);
trialCounts = reshape(nObservations(1,:,1), [], 1);
expected = repmat(reshape(trialCounts, 1, [], 1), ...
    size(nObservations, 1), 1, size(nObservations, 3));
assert(isequal(nObservations, expected), ...
    'Correct-trial counts differ across sites or response windows.');
end
