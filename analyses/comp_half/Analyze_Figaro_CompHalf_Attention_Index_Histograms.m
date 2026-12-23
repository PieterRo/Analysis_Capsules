function OUT = Analyze_Figaro_CompHalf_Attention_Index_Histograms(varargin)
% Late attention indices at inferred single-animal Figaro CompHalf RFs.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'SNRThreshold',0.5);
addParameter(p,'MinimumTrialsPerStimulus',2);
addParameter(p,'MinimumQuartetsPerSite',5);
addParameter(p,'Alpha',0.05);
addParameter(p,'IndexClip',2);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
responseFile = fullfile(metadataDir, ...
    'figaro_comp_half_responses_3window_raw.mat');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_half', ...
    'ObjAtt_Shapes_comp_half_monkeyF_20240501_B1.mat');
assert(isfile(responseFile) && isfile(selectionFile) && ...
    isfile(sessionFile),'Required Figaro CompHalf inputs are missing.');
A = load(responseFile,'CACHE'); R = A.CACHE;
A = load(selectionFile,'OUT'); selectionResult = A.OUT;
selection = selectionResult.siteTable;
assert(isequal(selection.area,figaro_comp_half_area_map()), ...
    'Rebuild Figaro CompHalf visual responsiveness with the native channel map.');
S = load(sessionFile,'ALLMAT');
RF = selectionResult.visibleClass;
assert(isequal(double(R.timeWindows(3,:)),[300 500]) && ...
    isequal(size(R.meanAct),[1024 228 3]) && ...
    isequal(size(RF),[1024 228]) && ...
    isequal(double(selection.site),(1:1024).') && ...
    isequal(size(S.ALLMAT),[228 9]) && ...
    selectionResult.threshold==opt.SNRThreshold && ...
    ~selectionResult.bitmapValidated, ...
    'Response, selection, or stimulus definitions changed.');
quartetCounts = reshape(double(R.nTrials),4,[]).';
eligible = find(all(quartetCounts>= ...
    opt.MinimumTrialsPerStimulus,2));
assert(~isempty(eligible),'No quartets meet the trial rule.');
areas = ["V1";"V4";"IT"];
areaResults = cell(3,1);
for a = 1:3
    if a==3
        score = selection.itQuartetMax;
    else
        score = selection.maxEight;
    end
    sites = double(selection.site(selection.area==areas(a) & ...
        selection.hasInBoundsRF & isfinite(score) & ...
        score>opt.SNRThreshold & ...
        ~ismember(selection.site,analysis_excluded_sites('F'))));
    assert(~isempty(sites) && ...
        all(isfinite(selection.muSpont(sites))) && ...
        all(selection.sdSpont(sites)>0), ...
        'Selected sites lack spontaneous normalization.');
    n = numel(sites);
    target = nan(n,numel(eligible));
    distractor = nan(n,numel(eligible));
    rfObject = zeros(n,numel(eligible),'uint8');
    mu = double(selection.muSpont(sites));
    sd = double(selection.sdSpont(sites));
    for k = 1:numel(eligible)
        q = eligible(k);
        stimuli = 4*(q-1)+(1:4);
        rows = double(S.ALLMAT(stimuli,:));
        assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
            all(all(rows(:,[2 3 5 6 7 9])== ...
            rows(1,[2 3 5 6 7 9]))), ...
            'Quartet %d is not a matched foreground/background crossing.',q);
        type = 1+rows(1,9);
        primary = uint8(2*type-2+rows(1,5));
        visible = RF(sites,stimuli);
        singleObject = all(visible==visible(:,1),2) & ...
            visible(:,1)>=uint8(2*type-1) & ...
            visible(:,1)<=uint8(2*type);
        rfObject(singleObject,k) = visible(singleObject,1);
        onPrimary = singleObject & rfObject(:,k)==primary;
        onSecondary = singleObject & rfObject(:,k)~=primary;
        response = double(R.meanAct(sites,stimuli,3));
        response = reshape(response,n,4);
        response = (response-mu)./sd;
        firstForeground = mean(response(:,1:2),2);
        secondForeground = mean(response(:,3:4),2);
        target(onPrimary,k) = secondForeground(onPrimary);
        distractor(onPrimary,k) = firstForeground(onPrimary);
        target(onSecondary,k) = firstForeground(onSecondary);
        distractor(onSecondary,k) = secondForeground(onSecondary);
    end
    nQuartets = sum(isfinite(target) & isfinite(distractor),2);
    meanT = mean(target,2,'omitnan');
    meanD = mean(distractor,2,'omitnan');
    denominator = abs((meanT+meanD)/2);
    denominator(denominator<1e-6) = 1e-6;
    attentionIndex = (meanT-meanD)./denominator;
    pValue = nan(n,1);
    for i = 1:n
        valid = isfinite(target(i,:)) & isfinite(distractor(i,:));
        if nnz(valid)>=opt.MinimumQuartetsPerSite
            pValue(i) = pairedPvalue( ...
                target(i,valid)-distractor(i,valid));
        end
    end
    validSite = nQuartets>=opt.MinimumQuartetsPerSite & ...
        isfinite(attentionIndex) & isfinite(pValue);
    siteTable = table(sites(:),repmat(areas(a),n,1), ...
        nQuartets,meanT,meanD,attentionIndex,pValue,validSite, ...
        'VariableNames',{'site','area','nQuartets','meanT', ...
        'meanD','attentionIndex','pValue','validSite'});
    areaResults{a} = struct('area',areas(a), ...
        'selectedSites',sites,'siteTable',siteTable, ...
        'targetByQuartet',target, ...
        'distractorByQuartet',distractor, ...
        'rfObjectByQuartet',rfObject);
end

summaryRows = cell(3,1);
for a = 1:3
    t = areaResults{a}.siteTable;
    valid = t.validSite;
    significant = valid & t.pValue<opt.Alpha;
    summaryRows{a} = table(areas(a),numel(t.site),nnz(valid), ...
        nnz(significant),nnz(significant & t.attentionIndex>0), ...
        median(t.nQuartets(valid)),median(t.attentionIndex(valid)), ...
        'VariableNames',{'area','nSelected','nValid', ...
        'nSignificant','nSignificantPositive', ...
        'medianQuartets','medianIndex'});
end
summary = vertcat(summaryRows{:});
if ~isfolder(figureDir); mkdir(figureDir); end
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1800 610]);
layout = tiledlayout(h,1,3,'Padding','compact', ...
    'TileSpacing','compact');
edges = linspace(-opt.IndexClip,opt.IndexClip,31);
for a = 1:3
    t = areaResults{a}.siteTable;
    valid = t.validSite;
    significant = valid & t.pValue<opt.Alpha;
    allIndices = min(max(t.attentionIndex(valid), ...
        -opt.IndexClip),opt.IndexClip);
    significantIndices = min(max(t.attentionIndex(significant), ...
        -opt.IndexClip),opt.IndexClip);
    ax = nexttile(layout,a);
    histogram(ax,allIndices,'BinEdges',edges, ...
        'FaceColor',[0.80 0.80 0.80],'EdgeColor','none');
    hold(ax,'on');
    histogram(ax,significantIndices,'BinEdges',edges, ...
        'FaceColor',[0.85 0.20 0.20],'EdgeColor','none');
    xline(ax,0,':','HandleVisibility','off');
    xlim(ax,[-opt.IndexClip opt.IndexClip]);
    grid(ax,'on'); box(ax,'off');
    xlabel(ax,'Attention index'); ylabel(ax,'Number of sites');
    title(ax,sprintf('%s: N=%d; p<%.2f N=%d', ...
        areas(a),nnz(valid),opt.Alpha,nnz(significant)));
    legend(ax,'All included sites','Significant sites', ...
        'Location','best');
    areaResults{a}.nClipped = nnz( ...
        abs(t.attentionIndex(valid))>opt.IndexClip);
end
title(layout,{['Figaro CompHalf attention index at single-animal RFs, ' ...
    '300-500 ms'], ...
    sprintf(['Backgrounds averaged within quartet; V1/V4 RF ' ...
    'score > %.1f, IT quartet score > %.1f; %d/57 eligible quartets'], ...
    opt.SNRThreshold,opt.SNRThreshold,numel(eligible)), ...
    'Inferred Nilson outlines; Figaro bitmaps not yet verified'}, ...
    'FontWeight','bold');
OUT = struct();
OUT.area = areaResults;
OUT.summary = summary;
OUT.eligibleQuartets = eligible;
OUT.quartetTrialCounts = quartetCounts;
OUT.options = opt;
OUT.bitmapValidated = false;
OUT.rfProvenanceNote = selectionResult.rfProvenanceNote;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = selectionFile;
OUT.description = ['Attention index = (mean T - mean D) / ' ...
    'abs(mean(T,D)), using responses normalized relative to pooled ' ...
    'spontaneous mean and SD. Only inferred single-animal RFs ' ...
    'contribute. Backgrounds are averaged within each quartet before ' ...
    'the two-sided paired t-test over quartet T-D differences. ' ...
    'All four animals contribute to the site-level test; histogram ' ...
    'significance is uncorrected.'];
stem = 'figaro_comp_half_attention_index_histograms_V1_V4_IT_300_500ms';
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.pdfFile = fullfile(figureDir,[stem '.pdf']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r220');
print(h,OUT.pdfFile,'-dpdf','-bestfit');
save(OUT.resultFile,'OUT','-v7.3');
close(h);
disp(summary);
end

function p = pairedPvalue(differences)
differences = double(differences(:));
meanDifference = mean(differences);
sdDifference = std(differences,0);
if sdDifference<=1e-12
    p = double(abs(meanDifference)<=1e-12);
    return;
end
t = meanDifference/(sdDifference/sqrt(numel(differences)));
if exist('tcdf','file')==2 || exist('tcdf','builtin')==5
    p = 2*tcdf(-abs(t),numel(differences)-1);
else
    p = erfc(abs(t)/sqrt(2));
end
end
