function OUT = Analyze_CompBack100_IT_Attended_Object_Preference(varargin)
% Test IT monkey-attended versus crocodile-attended CompBack100 quartets.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'SNRThreshold',0.7);
addParameter(p,'MinimumTrialsPerStimulus',2);
addParameter(p,'PermutationSamples',20000);
addParameter(p,'BootstrapSamples',5000);
addParameter(p,'SplitRepeats',1000);
addParameter(p,'Alpha',0.05);
addParameter(p,'RandomSeed',240926);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figuresDir = fullfile(char(opt.OutputRoot),'figures');
responseFile = fullfile(metadataDir,'comp_back100_responses_3window_raw_N.mat');
selectionFile = fullfile(metadataDir, ...
    'comp_back100_visual_responsiveness_object_windows_N.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
assert(isfile(responseFile) && isfile(selectionFile) && ...
    isfile(sessionFile),'A required CompBack100 input is missing.');
R = load(responseFile,'OUT'); R = R.OUT;
S = load(selectionFile,'OUT'); siteTable = S.OUT.siteTable;
M = load(sessionFile,'ALLMAT'); conditions = double(M.ALLMAT);
assert(isequal(double(R.timeWindows),[-200 0;40 240;300 500]) && ...
    isequal(size(R.meanAct),[1024 320 3]) && ...
    isequal(double(siteTable.site(:)),(1:1024).') && ...
    isequal(size(conditions),[320 8]),'Input definitions changed.');

selected = siteTable.area=="IT" & ...
    isfinite(siteTable.itQuartetMax) & ...
    siteTable.itQuartetMax>opt.SNRThreshold & ...
    isfinite(siteTable.sdSpont) & siteTable.sdSpont>0;
sites = double(siteTable.site(selected));
assert(~isempty(sites),'No visually responsive IT sites.');
counts = double(reshape(R.nObservations(1,:,3),[],1));
assert(numel(counts)==320,'Expected 320 correct-trial counts.');
eligible = find(all(reshape(counts,4,80).'>= ...
    opt.MinimumTrialsPerStimulus,2));
assert(numel(eligible)>=20,'Too few complete quartets.');
nSites = numel(sites);
nQuartets = numel(eligible);
responseMonkey = nan(nSites,nQuartets);
responseCrocodile = nan(nSites,nQuartets);
monkeyStimuli = zeros(nQuartets,2);
crocodileStimuli = zeros(nQuartets,2);
for k = 1:nQuartets
    stimuli = 4*(eligible(k)-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))), ...
        'Quartet %d is not a matched foreground/background crossing.', ...
        eligible(k));
    % Foreground code 1 shows the other animal; code 2 shows row 5's animal.
    if rows(1,5)==1
        monkeyStimuli(k,:) = stimuli(1:2);
        crocodileStimuli(k,:) = stimuli(3:4);
    else
        monkeyStimuli(k,:) = stimuli(3:4);
        crocodileStimuli(k,:) = stimuli(1:2);
    end
    responseMonkey(:,k) = mean(double( ...
        R.meanAct(sites,monkeyStimuli(k,:),3)),2);
    responseCrocodile(:,k) = mean(double( ...
        R.meanAct(sites,crocodileStimuli(k,:),3)),2);
end
assert(all(isfinite(responseMonkey(:))) && ...
    all(isfinite(responseCrocodile(:))), ...
    'An eligible quartet has missing IT responses.');
differenceSD = (responseMonkey-responseCrocodile)./ ...
    double(siteTable.sdSpont(sites));
meanDifference = mean(differenceSD,2);

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
signs = 2*(rand(nQuartets,opt.PermutationSamples)>=0.5)-1;
nullMeans = abs(differenceSD*signs/nQuartets);
pValue = (1+sum(nullMeans>=abs(meanDifference),2))/ ...
    (opt.PermutationSamples+1);
[ordered,index] = sort(pValue);
adjusted = flipud(cummin(flipud(ordered.*nSites./(1:nSites)')));
qValue = nan(nSites,1);
qValue(index) = min(adjusted,1);
bootstrap = nan(nSites,opt.BootstrapSamples);
for b = 1:opt.BootstrapSamples
    sample = randi(nQuartets,nQuartets,1);
    bootstrap(:,b) = mean(differenceSD(:,sample),2);
end
confidence = prctile(bootstrap,[2.5 97.5],2);
agreement = false(nSites,opt.SplitRepeats);
for r = 1:opt.SplitRepeats
    order = randperm(nQuartets);
    first = order(1:floor(nQuartets/2));
    second = order(floor(nQuartets/2)+1:end);
    agreement(:,r) = sign(mean(differenceSD(:,first),2))== ...
        sign(mean(differenceSD(:,second),2));
end
splitAgreement = mean(agreement,2);
preference = repmat("not significant",nSites,1);
preference(qValue<opt.Alpha & meanDifference>0) = "monkey";
preference(qValue<opt.Alpha & meanDifference<0) = "crocodile";
siteResults = table(sites(:), ...
    logical(siteTable.hasInBoundsRF(sites)),meanDifference, ...
    confidence(:,1),confidence(:,2),pValue,qValue,preference, ...
    splitAgreement,'VariableNames',{'site','hasInBoundsRF', ...
    'monkeyMinusCrocodileSD','confidenceLowSD','confidenceHighSD', ...
    'pPermutation','qFDR','preference','splitAgreement'});

limit = max(0.1,ceil(10*max(abs(meanDifference)))/10);
edges = linspace(-limit,limit,25);
centers = (edges(1:end-1)+edges(2:end))/2;
groups = ["not significant" "monkey" "crocodile"];
histogramCounts = zeros(numel(centers),3);
for g = 1:3
    histogramCounts(:,g) = histcounts( ...
        meanDifference(preference==groups(g)),edges)';
end
assert(sum(histogramCounts(:))==nSites, ...
    'Histogram did not include every IT site.');
h = figure('Color','w','Visible','off', ...
    'Position',[80 80 1320 800]);
ax = axes(h);
bars = bar(ax,centers,histogramCounts,'stacked','BarWidth',0.92);
colors = [0.68 0.70 0.72;0.82 0.21 0.17;0.15 0.43 0.74];
for g = 1:3
    bars(g).FaceColor = colors(g,:);
    bars(g).EdgeColor = 'none';
end
hold(ax,'on');
xline(ax,0,':','Color',[0.25 0.25 0.25]);
xlim(ax,[-limit limit]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Monkey-attended - crocodile-attended response (spontaneous SD)');
ylabel(ax,'Number of IT sites');
title(ax,{'CompBack100 IT attended-object condition preference | 300-500 ms', ...
    sprintf('%d visually responsive sites; %d complete quartets; FDR q<%.2f: monkey %d, crocodile %d', ...
    nSites,nQuartets,opt.Alpha,nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"))},'FontWeight','bold');
legend(ax,bars,{'Not significant','Monkey','Crocodile'}, ...
    'Location','northwest');

OUT = struct();
OUT.description = ['IT foreground-object preference at 300-500 ms; ' ...
    'jungle and city means are averaged within each complete quartet, ' ...
    'quartets equally weighted, and the difference divided by ' ...
    'the site spontaneous SD.'];
OUT.selection = ['All IT sites with quartet-based visual SNR > threshold, ' ...
    'including sites without an in-bounds RF.'];
OUT.caveat = ['The attended animal is always foreground; this contrast ' ...
    'does not isolate attention from foreground order or occlusion.'];
OUT.inference = ['Two-sided sign-flip permutation across quartets; ' ...
    'Benjamini-Hochberg FDR across selected IT sites.'];
OUT.options = opt;
OUT.eligibleQuartets = eligible(:);
OUT.monkeyStimuli = monkeyStimuli;
OUT.crocodileStimuli = crocodileStimuli;
OUT.responseMonkey = responseMonkey;
OUT.responseCrocodile = responseCrocodile;
OUT.differenceSD = differenceSD;
OUT.siteResults = siteResults;
OUT.histogramEdges = edges;
OUT.histogramCounts = histogramCounts;
OUT.sourceResponseFile = responseFile;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceSessionFile = sessionFile;
if ~isfolder(figuresDir); mkdir(figuresDir); end
stem = 'comp_back100_IT_attended_object_preference_300_500ms';
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.siteTableFile = fullfile(metadataDir,[stem '_sites.csv']);
print(h,OUT.pngFile,'-dpng','-r200');
writetable(siteResults,OUT.siteTableFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
fprintf('IT sites %d, eligible quartets %d, monkey %d, crocodile %d (FDR q<%.2f)\n', ...
    nSites,nQuartets,nnz(preference=="monkey"), ...
    nnz(preference=="crocodile"),opt.Alpha);
end
