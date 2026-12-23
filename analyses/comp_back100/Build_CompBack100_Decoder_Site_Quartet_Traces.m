function OUT = Build_CompBack100_Decoder_Site_Quartet_Traces(varargin)
% Recover fixed-decoder site contributions for the CompBack100 site bootstrap.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
parse(p,varargin{:});
opt = p.Results;
decoderFile = fullfile(char(opt.InputRoot),'metadata', ...
    'comp_back100_attention_decoder_growth_distance_global_bins_insample_min1.mat');
A = load(decoderFile,'OUT'); decoder = A.OUT;
A = load(decoder.sourceSelectionFile,'OUT'); selection = A.OUT.siteTable;
m = matfile(decoder.sourceTrialFile);
trialInfo = double(m.ALLMAT);
eligible = double(decoder.eligibleQuartets(:));
assert(numel(eligible)==80 && ...
    strcmpi(decoder.evaluationNote,'insample') && ...
    strcmpi(decoder.options.AggregationMode,'quartet') && ...
    isequal(double(decoder.timeMs(:).'),-195.5:10:494.5), ...
    'The inputs do not match the corrected CompBack100 decoder.');
quartetAll = ceil(trialInfo(:,1)/4);
trial = find(trialInfo(:,9)==1 & ismember(quartetAll,eligible));
quartet = quartetAll(trial);
positive = trialInfo(trial,4)==2;
nTrials = numel(trial);
nBins = numel(decoder.timeMs);
posRows = cell(numel(eligible),1);
negRows = cell(numel(eligible),1);
for k = 1:numel(eligible)
    posRows{k} = find(quartet==eligible(k) & positive);
    negRows{k} = find(quartet==eligible(k) & ~positive);
    assert(~isempty(posRows{k}) && ~isempty(negRows{k}));
end
result = cell(3,1);
for a = 1:3
    R = decoder.area{a};
    sites = double(R.sites(:));
    weights = double(R.fold{1}.weights(:));
    valid = R.groupByQuartet>0 & ...
        repmat(abs(weights)>1e-8,1,numel(eligible));
    [siteRow,quartetRow] = find(valid);
    trace = zeros(numel(siteRow),nBins,'single');
    for i = unique(siteRow).'
        site = sites(i);
        raw = double(squeeze(m.ALLMUA(site,:,:)));
        response = (raw(trial,:)-selection.muSpont(site))/ ...
            selection.sdSpont(site);
        binned = squeeze(mean(reshape(response,nTrials,10,nBins), ...
            2,'omitnan'));
        rows = find(siteRow==i);
        for j = rows(:).'
            k = quartetRow(j);
            contrast = mean(binned(posRows{k},:),1)- ...
                mean(binned(negRows{k},:),1);
            trace(j,:) = single(contrast*weights(i)* ...
                double(R.signByQuartet(i,k)));
        end
    end
    fullScore = zeros(numel(eligible),nBins);
    for k = 1:numel(eligible)
        fullScore(k,:) = sum(double(trace(quartetRow==k,:)),1);
    end
    saved = reshape(sum(double(R.quartetDifference), ...
        2,'omitnan'),numel(eligible),nBins);
    maxError = max(abs(fullScore(:)-saved(:)));
    assert(maxError<1e-4, ...
        '%s site contributions do not reconstruct decoder scores.',R.area);
    result{a} = struct('area',R.area, ...
        'site',sites(siteRow),'siteRow',siteRow, ...
        'quartet',eligible(quartetRow), ...
        'quartetRow',quartetRow, ...
        'trace',trace,'nObservations',numel(siteRow), ...
        'maxDecoderReconstructionError',maxError);
    fprintf('%s: %d site-quartets; decoder check %.3g\n', ...
        R.area,numel(siteRow),maxError);
end
OUT = struct('area',{result},'timeMs',decoder.timeMs, ...
    'eligibleQuartets',eligible, ...
    'sourceDecoderFile',decoderFile, ...
    'description',['Fixed in-sample decoder-weighted site-quartet ' ...
    'attention contrasts. Summing site contributions reconstructs ' ...
    'the saved unnormalized quartet decoder score.']);
outputDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(outputDir); mkdir(outputDir); end
OUT.resultFile = fullfile(outputDir, ...
    'comp_back100_decoder_site_quartet_traces.mat');
save(OUT.resultFile,'OUT','-v7.3');
end
