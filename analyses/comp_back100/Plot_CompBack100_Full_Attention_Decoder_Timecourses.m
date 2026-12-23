function OUT = Plot_CompBack100_Full_Attention_Decoder_Timecourses(varargin)
% Plot unmasked fixed attention-decoder score differences by area.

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
S = load(decoderFile,'OUT');
decoder = S.OUT;
assert(strcmpi(decoder.dataset,'comp_back100') && ...
    strcmpi(decoder.evaluationNote,'insample') && ...
    strcmpi(decoder.options.AggregationMode,'quartet') && ...
    numel(decoder.eligibleQuartets)==80 && ...
    numel(decoder.timeMs)==70 && ...
    isequal(size(decoder.area),[3 1]), ...
    'Saved decoder does not match the CompBack100 full-data run.');
A = load(decoder.sourceSelectionFile,'OUT');
selection = A.OUT.siteTable;
m = matfile(decoder.sourceTrialFile);
trialInfo = double(m.ALLMAT);
timeMs = double(m.tb(1,:));
assert(isequal(timeMs,-200:499) && ...
    isequal(double(selection.site),(1:1024).') && ...
    isequal(double(decoder.timeMs(:).'),-195.5:10:494.5));

eligible = double(decoder.eligibleQuartets(:));
quartetAll = ceil(trialInfo(:,1)/4);
trials = find(trialInfo(:,9)==1 & ismember(quartetAll,eligible));
[known,quartetIndex] = ismember(quartetAll(trials),eligible);
assert(all(known));
isPositive = trialInfo(trials,4)==2;
nQuartets = numel(eligible);
nTrials = numel(trials);
nBins = numel(decoder.timeMs);
nPositive = accumarray(quartetIndex(isPositive),1,[nQuartets 1]);
nNegative = accumarray(quartetIndex(~isPositive),1,[nQuartets 1]);
assert(all(nPositive>0 & nNegative>0));
contrastWeight = zeros(nTrials,1);
contrastWeight(isPositive) = 1./nPositive(quartetIndex(isPositive));
contrastWeight(~isPositive) = -1./nNegative(quartetIndex(~isPositive));
contrastMatrix = sparse(quartetIndex,(1:nTrials).', ...
    contrastWeight,nQuartets,nTrials);

areaNames = ["V1";"V4";"IT"];
result = cell(3,1);
baseline = decoder.timeMs>=-150 & decoder.timeMs<0;
late = decoder.timeMs>=300 & decoder.timeMs<500;
for a = 1:3
    R = decoder.area{a};
    sites = double(R.sites(:));
    weights = double(R.fold{1}.weights(:));
    signs = double(R.signByQuartet);
    group = double(R.groupByQuartet);
    assert(R.area==areaNames(a) && numel(sites)==numel(weights) && ...
        isequal(size(signs),[numel(sites) nQuartets]) && ...
        isequal(size(group),size(signs)) && ...
        isequal(size(R.quartetDifference),[nQuartets 6 nBins]));
    score = zeros(nQuartets,nBins);
    groupedScore = zeros(nQuartets,nBins);
    for i = find(abs(weights)>1e-8).'
        site = sites(i);
        raw = double(squeeze(m.ALLMUA(site,:,:)));
        response = (raw(trials,:)-selection.muSpont(site))/ ...
            selection.sdSpont(site);
        binned = squeeze(mean(reshape(response,nTrials,10,nBins), ...
            2,'omitnan'));
        assert(isequal(size(binned),[nTrials nBins]) && ...
            all(isfinite(binned(:))));
        siteContrast = contrastMatrix*binned;
        contribution = bsxfun(@times,siteContrast, ...
            weights(i)*signs(i,:).');
        score = score+contribution;
        groupedScore = groupedScore+bsxfun(@times, ...
            contribution,group(i,:).'>0);
    end
    savedGrouped = reshape(sum(double(R.quartetDifference), ...
        2,'omitnan'),nQuartets,nBins);
    reconstructionError = max(abs(groupedScore(:)-savedGrouped(:)));
    assert(reconstructionError<1e-4, ...
        '%s grouped score does not reproduce the saved decoder.',R.area);
    meanScore = mean(score,1);
    semScore = std(score,0,1)/sqrt(nQuartets);
    baselineValue = mean(meanScore(baseline));
    centered = meanScore-baselineValue;
    lateLevel = mean(centered(late));
    assert(isfinite(lateLevel) && lateLevel>0, ...
        '%s has no positive late decoder contrast.',R.area);
    result{a} = struct('area',R.area,'sites',sites, ...
        'nNonzeroWeights',nnz(abs(weights)>1e-8), ...
        'quartetScore',score,'meanScore',meanScore, ...
        'semScore',semScore,'baselineValue',baselineValue, ...
        'lateLevel',lateLevel,'reconstructionError', ...
        reconstructionError);
    fprintf('%s: %d sites, %d nonzero weights, late %.4f, reconstruction %.3g\n', ...
        R.area,numel(sites),result{a}.nNonzeroWeights, ...
        lateLevel,reconstructionError);
end

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'comp_back100_full_attention_decoder_timecourses';
figureFile = fullfile(figureDir,[stem '.png']);
resultFile = fullfile(metadataDir,[stem '.mat']);
drawFigure(result,double(decoder.timeMs(:).'),figureFile);
OUT = struct('area',{result},'timeMs',decoder.timeMs, ...
    'eligibleQuartets',eligible,'sourceDecoderFile',decoderFile, ...
    'sourceTrialFile',decoder.sourceTrialFile, ...
    'figureFile',figureFile,'resultFile',resultFile, ...
    'description',['Correct-trial, unmasked full-data linear decoder ' ...
    'score differences, foreground attended minus unattended, ' ...
    'computed per quartet with saved weights and quartet-specific ' ...
    'RF-object signs. V1/V4 off-object sites are zeroed as in ' ...
    'training; all selected IT sites contribute. Intercept and ' ...
    'quartet-centering terms cancel in the difference. Curves are ' ...
    'equal-quartet means. Left plot subtracts the -150 to 0 ms ' ...
    'mean; right plot additionally divides by the 300 to 500 ms ' ...
    'mean. Five-bin boxcar is for display only.']);
save(resultFile,'OUT','-v7.3');
end

function drawFigure(result,t,figureFile)
colors = [0.10 0.42 0.74; 0.84 0.30 0.20; 0.10 0.54 0.34];
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1500 610]);
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
for panel = 1:2
    ax = nexttile(layout,panel);
    hold(ax,'on');
    for a = 1:3
        R = result{a};
        values = R.meanScore-R.baselineValue;
        if panel==2; values = values/R.lateLevel; end
        plot(ax,t,movmean(values,5), ...
            'Color',colors(a,:),'LineWidth',2.5, ...
            'DisplayName',sprintf('%s (N=%d)',R.area,numel(R.sites)));
    end
    xline(ax,0,':','HandleVisibility','off');
    yline(ax,0,':','HandleVisibility','off');
    grid(ax,'on'); box(ax,'off');
    xlim(ax,[-200 500]);
    xlabel(ax,'Time from stimulus onset (ms)');
    if panel==1
        ylabel(ax,'Decoder score difference (a.u.)');
        title(ax,'Full decoder: baseline-subtracted score', ...
            'FontWeight','bold');
    else
        ylabel(ax,'Fraction of late decoder difference');
        title(ax,'Same curves: 300-500 ms mean = 1', ...
            'FontWeight','bold');
    end
    legend(ax,'Location','northwest');
end
title(layout,['CompBack100 | full attention decoders | ' ...
    '80 quartets | 50-ms display boxcar'], ...
    'FontWeight','bold');
print(h,figureFile,'-dpng','-r180');
close(h);
end
