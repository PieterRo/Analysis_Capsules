function OUT = Analyze_CompNat_IT_Attended_Object_Preference(varargin)
% Test IT monkey-attended versus crocodile-attended paired conditions.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompNat'));
addParameter(p,'SNRThreshold',0.7, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
addParameter(p,'MinimumTrialsPerStimulus',2, ...
    @(x) isnumeric(x) && isscalar(x) && x>=2 && x==floor(x));
addParameter(p,'PermutationSamples',20000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=100);
addParameter(p,'BootstrapSamples',5000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=100);
addParameter(p,'SplitRepeats',1000, ...
    @(x) isnumeric(x) && isscalar(x) && x>=1);
addParameter(p,'Alpha',0.05, ...
    @(x) isnumeric(x) && isscalar(x) && x>0 && x<1);
addParameter(p,'RandomSeed',240926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figuresDir = fullfile(char(opt.OutputRoot),'figures');
responseFile = fullfile(metadataDir, ...
    'comp_nat_responses_3window_raw_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp_nat_visual_responsiveness_object_windows_N.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
assert(isfile(responseFile) && isfile(selectionFile) && ...
    isfile(sessionFile),'A required CompNat input is missing.');
R = load(responseFile,'OUT');
S = load(selectionFile,'OUT');
M = load(sessionFile,'ALLMAT');
response = R.OUT;
siteTable = S.OUT.siteTable;
conditions = M.ALLMAT;
assert(isequal(double(response.timeWindows), ...
    [-200 0;40 240;300 500]) && ...
    isequal(size(response.meanAct),[1024 160 3]) && ...
    isequal(double(siteTable.site(:)),(1:1024).') && ...
    isequal(size(conditions),[160 8]), ...
    'CompNat response, selection, or condition dimensions changed.');
selected = siteTable.area=="IT" & ...
    isfinite(siteTable.itPairMax) & ...
    siteTable.itPairMax>opt.SNRThreshold & ...
    isfinite(siteTable.sdSpont) & siteTable.sdSpont>0;
sites = double(siteTable.site(selected));
assert(~isempty(sites),'No visually responsive IT sites.');
trialCounts = double(response.nTrials(:));
assert(numel(trialCounts)==160, ...
    'Expected 160 correct-trial counts.');
eligible = find(all(reshape(trialCounts,2,80)>= ...
    opt.MinimumTrialsPerStimulus,1));
assert(numel(eligible)>=20, ...
    'Too few complete foreground-switch pairs.');
nSites = numel(sites);
nPairs = numel(eligible);
responseMonkey = nan(nSites,nPairs);
responseCrocodile = nan(nSites,nPairs);
for k = 1:nPairs
    pair = eligible(k);
    odd = 2*pair-1;
    even = odd+1;
    oddRow = conditions(odd,:);
    evenRow = conditions(even,:);
    assert(oddRow(4)==1 && evenRow(4)==2 && ...
        all(abs(oddRow([2 3 5 6 7 8])- ...
        evenRow([2 3 5 6 7 8]))<1e-9), ...
        'Pair %d is not a foreground-only swap.',pair);
    if oddRow(5)==1
        monkeyStimulus = odd;
        crocodileStimulus = even;
    else
        monkeyStimulus = even;
        crocodileStimulus = odd;
    end
    responseMonkey(:,k) = double( ...
        response.meanAct(sites,monkeyStimulus,3));
    responseCrocodile(:,k) = double( ...
        response.meanAct(sites,crocodileStimulus,3));
end
assert(all(isfinite(responseMonkey(:))) && ...
    all(isfinite(responseCrocodile(:))), ...
    'An eligible pair has missing IT responses.');
differenceSD = (responseMonkey-responseCrocodile)./ ...
    double(siteTable.sdSpont(sites));
meanDifference = mean(differenceSD,2);

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
signs = 2*(rand(nPairs,opt.PermutationSamples)>=0.5)-1;
observed = abs(meanDifference);
nullMeans = abs(differenceSD*signs/nPairs);
pValue = (1+sum(nullMeans>=observed,2))/ ...
    (opt.PermutationSamples+1);
[ordered,index] = sort(pValue);
adjusted = ordered.*nSites./(1:nSites)';
adjusted = flipud(cummin(flipud(adjusted)));
qValue = nan(nSites,1);
qValue(index) = min(adjusted,1);
bootstrap = nan(nSites,opt.BootstrapSamples);
for b = 1:opt.BootstrapSamples
    sample = randi(nPairs,nPairs,1);
    bootstrap(:,b) = mean(differenceSD(:,sample),2);
end
confidence = prctile(bootstrap,[2.5 97.5],2);
agreement = nan(nSites,opt.SplitRepeats);
for r = 1:opt.SplitRepeats
    order = randperm(nPairs);
    first = order(1:floor(nPairs/2));
    second = order(floor(nPairs/2)+1:end);
    agreement(:,r) = sign(mean(differenceSD(:,first),2))== ...
        sign(mean(differenceSD(:,second),2));
end
splitAgreement = mean(agreement,2);
preference = repmat("not significant",nSites,1);
preference(qValue<opt.Alpha & meanDifference>0) = "monkey";
preference(qValue<opt.Alpha & meanDifference<0) = "crocodile";
siteResults = table(sites(:), ...
    logical(siteTable.hasInBoundsRF(sites)), ...
    meanDifference,confidence(:,1),confidence(:,2), ...
    pValue,qValue,preference,splitAgreement, ...
    'VariableNames',{'site','hasInBoundsRF', ...
    'monkeyMinusCrocodileSD','confidenceLowSD', ...
    'confidenceHighSD','pPermutation','qFDR', ...
    'preference','splitAgreement'});

limit = max(0.1,ceil(10*max(abs(meanDifference)))/10);
edges = linspace(-limit,limit,25);
centers = (edges(1:end-1)+edges(2:end))/2;
groups = ["not significant" "monkey" "crocodile"];
counts = zeros(numel(centers),numel(groups));
for group = 1:numel(groups)
    counts(:,group) = histcounts( ...
        meanDifference(preference==groups(group)),edges)';
end
assert(sum(counts(:))==nSites, ...
    'Histogram did not include every IT site.');
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1320 800], ...
    'Name','CompNat IT attended-object condition preference');
ax = axes(h);
bars = bar(ax,centers,counts,'stacked','BarWidth',0.92);
colors = [0.68 0.70 0.72;0.82 0.21 0.17;0.15 0.43 0.74];
for group = 1:3
    bars(group).FaceColor = colors(group,:);
    bars(group).EdgeColor = 'none';
end
hold(ax,'on');
xline(ax,0,':','Color',[0.25 0.25 0.25]);
xlim(ax,[-limit limit]);
grid(ax,'on');
box(ax,'off');
xlabel(ax,'Monkey-attended - crocodile-attended response (spontaneous SD)');
ylabel(ax,'Number of IT sites');
title(ax,{sprintf(['CompNat IT attended-object condition preference ' ...
    '| 300-500 ms']), ...
    sprintf(['%d visually responsive sites; %d complete pairs; ' ...
    'FDR q<%.2f: monkey %d, crocodile %d'], ...
    nSites,nPairs,opt.Alpha, ...
    nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"))}, ...
    'FontWeight','bold');
legend(ax,bars,{'Not significant','Monkey','Crocodile'}, ...
    'Location','northwest');

OUT = struct();
OUT.description = ['IT paired CompNat foreground-switch condition ' ...
    'preference at 300-500 ms. Monkey-attended minus crocodile-' ...
    'attended mean response is normalized by spontaneous SD.'];
OUT.selection = ['All IT sites with pair-based visual SNR > threshold, ' ...
    'including sites without an in-bounds RF; no attention-effect ' ...
    'preselection.'];
OUT.caveat = ['The attended animal is always in front. This contrast ' ...
    'does not isolate attention from foreground order or occlusion.'];
OUT.inference = ['Two-sided paired sign-flip permutation across ' ...
    'complete stimulus pairs, then Benjamini-Hochberg FDR across ' ...
    'selected IT sites.'];
OUT.options = opt;
OUT.eligiblePairs = eligible(:);
OUT.responseMonkey = responseMonkey;
OUT.responseCrocodile = responseCrocodile;
OUT.differenceSD = differenceSD;
OUT.siteResults = siteResults;
OUT.histogramEdges = edges;
OUT.histogramCounts = counts;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceSessionFile = sessionFile;
stem = 'comp_nat_IT_attended_object_preference_300_500ms';
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.siteTableFile = fullfile(metadataDir,[stem '_sites.csv']);
print(h,OUT.pngFile,'-dpng','-r200');
writetable(siteResults,OUT.siteTableFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
fprintf('IT sites %d, eligible pairs %d, monkey %d, crocodile %d (FDR q<%.2f)\n', ...
    nSites,nPairs,nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"),opt.Alpha);
fprintf('Saved %s\n',OUT.pngFile);
end
