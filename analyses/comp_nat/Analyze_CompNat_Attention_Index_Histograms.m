function OUT = Analyze_CompNat_Attention_Index_Histograms(varargin)
% Compare attended and unattended responses at object-only RF centers.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();

p = inputParser;
addParameter(p, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
addParameter(p, 'SNRThreshold', 0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
addParameter(p, 'MinimumTrialsPerStimulus', 2, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'MinimumPairsPerSite', 5, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 2 && x == floor(x));
addParameter(p, 'Alpha', 0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
addParameter(p, 'IndexClip', 2, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
parse(p, varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
metadataDir = fullfile(outputRoot, 'metadata');
figuresDir = fullfile(outputRoot, 'figures');
responseFile = fullfile(metadataDir, 'comp_nat_responses_3window_raw_N.mat');
visibilityFile = fullfile(metadataDir, 'comp_nat_rf_visible_object_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp_nat_visual_responsiveness_object_windows_N.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
assert(isfile(responseFile) && isfile(visibilityFile) && ...
    isfile(selectionFile) && isfile(sessionFile), ...
    'A required CompNat input file is missing.');

A = load(responseFile, 'OUT');
B = load(visibilityFile, 'OUT');
C = load(selectionFile, 'OUT');
S = load(sessionFile, 'ALLMAT');
R = A.OUT;
RF = B.OUT;
selection = C.OUT.siteTable;
assert(isequal(double(R.timeWindows(3,:)), [300 500]) && ...
    isequal(double(selection.site), (1:1024).') && ...
    isequal(size(RF.onMonkey), [1024 80]), ...
    'CompNat response, RF, or site-table dimensions disagree.');
trialCounts = double(reshape(R.nObservations(1,:,1), [], 1));
expected = repmat(reshape(trialCounts, 1, [], 1), ...
    size(R.nObservations,1), 1, size(R.nObservations,3));
assert(numel(trialCounts) == 160 && ...
    isequal(double(R.nObservations), expected), ...
    'Correct-trial counts differ across sites or response windows.');
pairTrialCounts = reshape(trialCounts, 2, []).';
eligiblePairs = find(all(pairTrialCounts >= ...
    opt.MinimumTrialsPerStimulus, 2));
assert(~isempty(eligiblePairs), 'No pairs meet the trial rule.');

areaNames = ["V1"; "V4"; "IT"];
areaResultCells = cell(3,1);
for a = 1:3
    if areaNames(a) == "IT"
        score = selection.itPairMax;
        selectionName = 'pair-based maximum';
    else
        score = selection.maxFour;
        selectionName = 'four-window RF maximum';
    end
    selected = selection.area == areaNames(a) & RF.inBounds & ...
        isfinite(score) & score > opt.SNRThreshold;
    sites = double(selection.site(selected));
    assert(~isempty(sites) && ...
        all(isfinite(selection.muSpont(sites))) && ...
        all(isfinite(selection.sdSpont(sites)) & ...
        selection.sdSpont(sites) > 0), ...
        'Selected %s sites lack spontaneous normalization.', areaNames(a));
    areaResultCells{a} = analyzeArea(areaNames(a), sites, eligiblePairs, ...
        S.ALLMAT, RF, R, selection, ...
        opt.MinimumPairsPerSite);
    areaResultCells{a}.selectionName = selectionName;
end
areaResults = vertcat(areaResultCells{:});

summary = table(areaNames, ...
    arrayfun(@(x) numel(x.selectedSites), areaResults), ...
    arrayfun(@(x) nnz(x.siteTable.validSite), areaResults), ...
    arrayfun(@(x) nnz(x.siteTable.validSite & ...
        x.siteTable.pValue < opt.Alpha), areaResults), ...
    arrayfun(@(x) median(x.siteTable.nPairs( ...
        x.siteTable.validSite)), areaResults), ...
    arrayfun(@(x) median(x.siteTable.attentionIndex( ...
        x.siteTable.validSite)), areaResults), ...
    'VariableNames', {'area','nSelectedSites','nValid', ...
    'nSignificant','medianPairs','medianAttentionIndex'});

h = figure('Color', 'w', 'Visible', 'off', ...
    'Name', 'CompNat attention-index histograms', ...
    'NumberTitle', 'off', 'Position', [80 140 1700 560]);
layout = tiledlayout(h, 1, 3, 'Padding', 'compact', ...
    'TileSpacing', 'compact');
edges = linspace(-opt.IndexClip, opt.IndexClip, 31);
for a = 1:3
    result = areaResults(a);
    valid = result.siteTable.validSite;
    significant = valid & result.siteTable.pValue < opt.Alpha;
    rawAll = result.siteTable.attentionIndex(valid);
    rawSignificant = result.siteTable.attentionIndex(significant);
    displayAll = max(min(rawAll,opt.IndexClip),-opt.IndexClip);
    displaySignificant = max(min(rawSignificant,opt.IndexClip), ...
        -opt.IndexClip);
    ax = nexttile(layout,a);
    histogram(ax,displayAll,'BinEdges',edges, ...
        'FaceColor',[0.80 0.80 0.80],'EdgeColor','none');
    hold(ax,'on');
    histogram(ax,displaySignificant,'BinEdges',edges, ...
        'FaceColor',[0.85 0.20 0.20],'EdgeColor','none');
    xline(ax,0,':','Color',[0.25 0.25 0.25], ...
        'LineWidth',1.1);
    xlim(ax,[-opt.IndexClip opt.IndexClip]);
    grid(ax,'on');
    box(ax,'off');
    xlabel(ax,'Attention index');
    ylabel(ax,'Number of sites');
    title(ax,sprintf('%s: all N=%d; p<%.2f uncorrected N=%d', ...
        areaNames(a),nnz(valid),opt.Alpha,nnz(significant)), ...
        'FontWeight','bold');
    legend(ax,'All included sites','Significant sites', ...
        'Location','best');
    areaResults(a).nClippedAll = nnz(abs(rawAll)>opt.IndexClip);
    areaResults(a).nClippedSignificant = ...
        nnz(abs(rawSignificant)>opt.IndexClip);
end
title(layout, {['CompNat attention index at monkey-only or ' ...
    'crocodile-only RFs, 300-500 ms'], ...
    sprintf(['V1/V4 RF score > %.1f; IT pair score > %.1f; ' ...
    '%d/%d pairs; at least %d pairs/site'], ...
    opt.SNRThreshold,opt.SNRThreshold,numel(eligiblePairs), ...
    size(pairTrialCounts,1),opt.MinimumPairsPerSite)}, ...
    'FontWeight','bold');

OUT = struct();
OUT.description = ['Within each CompNat foreground-switch pair, the ' ...
    'same object-only RF center contributes one attended (T) and one ' ...
    'unattended (D) response. Attention index is (mean T - mean D) / ' ...
    'abs(mean(T,D)) after pooled spontaneous normalization. The ' ...
    'two-sided paired test uses pair-level T-D differences.'];
OUT.area = areaResults;
OUT.summary = summary;
OUT.eligiblePairs = eligiblePairs;
OUT.pairTrialCounts = pairTrialCounts;
OUT.options = opt;
OUT.rfProvenanceNote = RF.rfProvenanceNote;
OUT.sourceResponseFile = responseFile;
OUT.sourceVisibilityFile = visibilityFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceSessionFile = sessionFile;
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
stem = 'comp_nat_attention_index_histograms_V1_V4_IT_300_500ms';
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.pdfFile = fullfile(figuresDir,[stem '.pdf']);
OUT.figFile = fullfile(figuresDir,[stem '.fig']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r220');
print(h,OUT.pdfFile,'-dpdf','-bestfit');
savefig(h,OUT.figFile);
save(OUT.resultFile,'OUT','-v7.3');
fprintf('CompNat attention-index summary:\n');
disp(summary);
fprintf('Saved %s\n',OUT.pngFile);
close(h);
end


function result = analyzeArea(areaName,sites,pairs,conditions,RF,R, ...
        selection,minimumPairs)
nSites = numel(sites);
nPairs = numel(pairs);
targetByPair = nan(nSites,nPairs);
distractorByPair = nan(nSites,nPairs);
rfObject = strings(nSites,nPairs);
muSpont = double(selection.muSpont(sites));
sdSpont = double(selection.sdSpont(sites));
for k = 1:nPairs
    pair = pairs(k);
    stimuli = [2*pair-1,2*pair];
    odd = conditions(stimuli(1),:);
    even = conditions(stimuli(2),:);
    assert(odd(4) == 1 && even(4) == 2 && ...
        all(abs(odd([2 3 5 6 7 8]) - ...
        even([2 3 5 6 7 8])) < 1e-9), ...
        'Stimuli %d-%d do not switch foreground only.', stimuli);
    primaryClass = odd(5);
    croc = RF.onCrocodile(sites,pair);
    monkey = RF.onMonkey(sites,pair);
    objectOnly = xor(croc,monkey);
    primaryRows = objectOnly & ...
        ((primaryClass == 1 & croc) | ...
        (primaryClass == 2 & monkey));
    secondaryRows = objectOnly & ~primaryRows;
    rfObject(croc & ~monkey,k) = "crocodile";
    rfObject(monkey & ~croc,k) = "monkey";
    response = double(squeeze(R.meanAct(sites,stimuli,3)));
    if nSites == 1
        response = reshape(response,1,2);
    end
    response = (response-muSpont)./sdSpont;
    % Odd: secondary is foreground/attended; even: primary is foreground.
    targetByPair(primaryRows,k) = response(primaryRows,2);
    distractorByPair(primaryRows,k) = response(primaryRows,1);
    targetByPair(secondaryRows,k) = response(secondaryRows,1);
    distractorByPair(secondaryRows,k) = response(secondaryRows,2);
end
nUsed = sum(isfinite(targetByPair) & isfinite(distractorByPair),2);
muT = mean(targetByPair,2,'omitnan');
muD = mean(distractorByPair,2,'omitnan');
denominator = abs((muT+muD)/2);
denominator(denominator<1e-6) = 1e-6;
attentionIndex = (muT-muD)./denominator;
pValue = nan(nSites,1);
tStatistic = nan(nSites,1);
for siteIndex = 1:nSites
    valid = isfinite(targetByPair(siteIndex,:)) & ...
        isfinite(distractorByPair(siteIndex,:));
    if nnz(valid)>=minimumPairs
        differences = targetByPair(siteIndex,valid) - ...
            distractorByPair(siteIndex,valid);
        [pValue(siteIndex),tStatistic(siteIndex)] = ...
            pairedDifferencePvalue(differences);
    end
end
validSite = nUsed>=minimumPairs & isfinite(attentionIndex) & ...
    isfinite(pValue);
siteTable = table(sites(:),repmat(areaName,nSites,1),nUsed, ...
    muT,muD,attentionIndex,pValue,tStatistic,validSite, ...
    'VariableNames', {'site','area','nPairs','muT','muD', ...
    'attentionIndex','pValue','tStatistic','validSite'});
result = struct('area',areaName,'selectedSites',sites, ...
    'siteTable',siteTable,'targetByPair',targetByPair, ...
    'distractorByPair',distractorByPair, ...
    'rfObjectByPair',rfObject,'eligiblePairs',pairs, ...
    'minimumPairs',minimumPairs);
end


function [pValue,tStatistic] = pairedDifferencePvalue(differences)
differences = double(differences(:));
differences = differences(isfinite(differences));
n = numel(differences);
meanDifference = mean(differences);
sdDifference = std(differences,0);
if sdDifference<=1e-12
    if abs(meanDifference)<=1e-12
        pValue = 1;
        tStatistic = 0;
    else
        pValue = 0;
        tStatistic = sign(meanDifference)*Inf;
    end
    return;
end
tStatistic = meanDifference/(sdDifference/sqrt(n));
degreesOfFreedom = n-1;
if exist('tcdf','file') == 2 || exist('tcdf','builtin') == 5
    pValue = 2*tcdf(-abs(tStatistic),degreesOfFreedom);
else
    pValue = erfc(abs(tStatistic)/sqrt(2));
end
end
