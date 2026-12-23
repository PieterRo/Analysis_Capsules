function OUT = Build_CompHalf_Decoder_Site_Quartet_Traces(varargin)
% Recover fixed-decoder site contributions for matched path-model testing.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'DenseRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'QuartetSubset','all');
parse(p,varargin{:});
opt = p.Results;
quartetSubset = lower(string(opt.QuartetSubset));
assert(ismember(quartetSubset,["all" "intact"]));
suffix = '';
if quartetSubset=="intact"; suffix = '_intact'; end
decoderFile = fullfile(char(opt.InputRoot),'metadata', ...
    ['comp_half_attention_decoder_growth_distance_global_bins_' ...
    'insample_min1' suffix '.mat']);
denseFile = fullfile(char(opt.DenseRoot),'metadata', ...
    'comp_half_dense_path_predictors_scale_invariant_N.mat');
A = load(decoderFile,'OUT'); decoder = A.OUT;
A = load(denseFile,'OUT'); dense = A.OUT;
A = load(decoder.sourceSelectionFile,'OUT'); selection = A.OUT.siteTable;
m = matfile(decoder.sourceTrialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
eligible = double(decoder.eligibleQuartets(:));
expectedQuartets = 145;
if quartetSubset=="intact"; expectedQuartets = 78; end
assert(numel(eligible)==expectedQuartets && ...
    isequal(timeMs,-200:499) && ...
    isequal(size(dense.growthCone),[1024 149]) && ...
    strcmpi(decoder.options.AggregationMode,'quartet') && ...
    strcmpi(decoder.evaluationNote,'insample'), ...
    'The inputs do not match the corrected decoder.');
quartetAll = ceil(trialInfo(:,1)/4);
trial = find(trialInfo(:,10)==1 & ...
    ismember(quartetAll,eligible));
quartet = quartetAll(trial);
positive = trialInfo(trial,4)==2;
nTrials = numel(trial);
nBins = numel(decoder.timeMs);
assert(nBins==70);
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
    valid = isfinite(dense.growthCone(sites,eligible));
    if quartetSubset=="all"
        valid = valid & repmat(abs(weights)>1e-8,1,numel(eligible));
    end
    [siteRow,quartetRow] = find(valid);
    nObs = numel(siteRow);
    trace = zeros(nObs,nBins,'single');
    for i = unique(siteRow).'
        if abs(weights(i))<=1e-8; continue; end
        site = sites(i);
        raw = double(squeeze(m.ALLMUA(site,:,:)));
        response = (raw(trial,:)-selection.muSpont(site))/ ...
            selection.sdSpont(site);
        binned = squeeze(mean(reshape( ...
            response,nTrials,10,nBins),2,'omitnan'));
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
    linear = sub2ind(size(dense.growthCone), ...
        sites(siteRow),eligible(quartetRow));
    result{a} = struct('area',R.area, ...
        'site',sites(siteRow),'siteRow',siteRow, ...
        'quartet',eligible(quartetRow), ...
        'quartetRow',quartetRow, ...
        'growthCone',dense.growthCone(linear), ...
        'pixelPathPx',dense.pixelPathPx(linear), ...
        'trace',trace,'nObservations',nObs, ...
        'maxDecoderReconstructionError',maxError);
    fprintf('%s: %d site-quartets; decoder check %.3g\n', ...
        R.area,nObs,maxError);
end
OUT = struct('area',{result},'timeMs',decoder.timeMs, ...
    'eligibleQuartets',eligible,'quartetSubset',char(quartetSubset), ...
    'sourceDecoderFile',decoderFile, ...
    'sourceDensePredictorFile',denseFile, ...
    'description',['Fixed in-sample decoder-weighted site-quartet ' ...
    'attention contrasts, matched to both dense path distances. ' ...
    'Summing site contributions reconstructs the saved unnormalized ' ...
    'quartet decoder score.']);
outputDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(outputDir); mkdir(outputDir); end
OUT.resultFile = fullfile(outputDir, ...
    ['comp_half_decoder_site_quartet_traces_dense_scale_invariant' ...
    suffix '.mat']);
save(OUT.resultFile,'OUT','-v7.3');
end
