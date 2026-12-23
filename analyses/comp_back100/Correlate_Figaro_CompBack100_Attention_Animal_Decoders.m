function OUT = Correlate_Figaro_CompBack100_Attention_Animal_Decoders(varargin)
% Held-out full-object attention and IT-animal decoder noise correlations.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
root = fullfile(cfg.resultsRoot,'FigaroCompBack100');
addParameter(p,'SelectionRoot',root);
addParameter(p,'InputRoot',root);
addParameter(p,'OutputRoot',root);
addParameter(p,'BootstrapSamples',3000);
addParameter(p,'RandomSeed',241002);
addParameter(p,'Alpha',0.25);
addParameter(p,'NumLambda',12);
parse(p,varargin{:});
opt = p.Results;
selectionFile = fullfile(char(opt.SelectionRoot),'metadata', ...
    'figaro_comp_back100_visual_responsiveness_threshold0p5.mat');
cacheFile = fullfile(char(opt.InputRoot),'metadata', ...
    'figaro_comp_back100_selected_site_trial_response_300_500ms.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
assert(all(cellfun(@isfile,{selectionFile,cacheFile,trialFile})), ...
    'Run the Figaro site-pair analysis first.');
S = load(selectionFile,'OUT'); S = S.OUT;
C = load(cacheFile,'siteResponse','sites','sourceTrialFile');
[~,sourceName,sourceExt] = fileparts(C.sourceTrialFile);
[~,trialName,trialExt] = fileparts(trialFile);
assert(S.threshold==0.5 && ...
    strcmp([sourceName sourceExt],[trialName trialExt]));
sites = double(C.sites(:));
assert(numel(sites)==388 && ...
    isequal(sites,find(S.siteTable.included)) && ...
    isequal(size(C.siteResponse),[2880 numel(sites)]), ...
    'Selected trial-response cache does not match Figaro selection.');
response = double(C.siteResponse);
m = matfile(trialFile);
info = double(m.ALLMAT);
assert(isequal(size(info),[2880 10]) && ...
    all(info(:,9)==1) && all(ismember(info(:,10),[6 7])));
stimulus = info(:,1);
quartet = ceil(stimulus/4);
block = info(:,10)-5;
attentionLabel = 2*(info(:,4)==2)-1;
frontClass = info(:,5);
swapped = info(:,4)==1;
frontClass(swapped) = 3-frontClass(swapped);
animalLabel = 2*(frontClass==2)-1;
assert(all(ismember(attentionLabel,[-1 1])) && ...
    all(ismember(animalLabel,[-1 1])));
for k = 1:numel(sites)
    site = sites(k);
    response(:,k) = response(:,k)/S.siteTable.sdSpont(site);
end
assert(all(isfinite(response(:))));

objectOnly = zeros(1024,30,'uint8');
primary = zeros(30,1);
for q = 1:30
    ids = 4*(q-1)+(1:4);
    objectOnly(all(S.visibleClass(:,ids)==1,2),q) = 1;
    objectOnly(all(S.visibleClass(:,ids)==2,2),q) = 2;
    primary(q) = info(find(stimulus==ids(1),1),5);
    assert(ismember(primary(q),[1 2]));
end

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
foldIndex = zeros(numel(stimulus),1);
for s = 1:120
    for b = 1:2
        rows = find(stimulus==s & block==b);
        assert(numel(rows)>=2);
        rows = rows(randperm(numel(rows)));
        assignment = repmat([1;2],ceil(numel(rows)/2),1);
        foldIndex(rows) = assignment(1:numel(rows));
    end
end
assert(all(ismember(foldIndex,[1 2])));

areaNames = ["V1" "V4" "IT"];
areaSites = {sites(sites<=512),sites(sites>512 & sites<=768), ...
    sites(sites>768)};
score = nan(numel(stimulus),3);
accuracy = nan(3,2);
model = cell(3,2);
for a = 1:3
    localSites = areaSites{a};
    [present,columns] = ismember(localSites,sites);
    assert(all(present));
    local = response(:,columns);
    signs = ones(numel(localSites),30);
    if a<3
        membership = double(objectOnly(localSites,:));
        signs = zeros(size(membership));
        signs(membership==primary.') = 1;
        signs(membership>0 & membership~=primary.') = -1;
    end
    label = attentionLabel;
    if a==3; label = animalLabel; end
    for fold = 1:2
        train = foldIndex~=fold;
        test = ~train;
        meanByQuartetBlock = nan(60,numel(localSites));
        group = 2*(quartet-1)+block;
        for g = 1:60
            rows = train & group==g;
            assert(nnz(rows)>=2,'A training quartet/block is too sparse.');
            meanByQuartetBlock(g,:) = mean(local(rows,:),1);
        end
        features = (local-meanByQuartetBlock(group,:)).* ...
            signs(:,quartet).';
        variable = std(features(train,:),0,1)>1e-8;
        assert(nnz(variable)>=2,'%s has too few variable sites.', ...
            areaNames(a));
        [weights,stats] = lassoglm(features(train,variable), ...
            label(train)==1,'binomial','Alpha',opt.Alpha, ...
            'NumLambda',opt.NumLambda,'CV',3);
        chosen = stats.Index1SE;
        score(test,a) = features(test,variable)*weights(:,chosen)+ ...
            stats.Intercept(chosen);
        accuracy(a,fold) = mean((score(test,a)>0)==(label(test)==1));
        model{a,fold} = struct('sites',localSites, ...
            'variable',variable,'weights',weights(:,chosen), ...
            'intercept',stats.Intercept(chosen), ...
            'lambda',stats.Lambda(chosen), ...
            'nNonzero',nnz(abs(weights(:,chosen))>1e-8), ...
            'nTrain',nnz(train),'nTest',nnz(test));
        fprintf('%s fold %d: held-out %.1f%%, %d weights\n', ...
            areaNames(a),fold,100*accuracy(a,fold), ...
            model{a,fold}.nNonzero);
    end
end
assert(all(isfinite(score(:))) && all(sum(score.^2,1)>0));

aligned = [score(:,1:2).*attentionLabel score(:,3)];
% Remove fold/block offsets before exact-stimulus/block residualization.
for fold = 1:2
    for b = 1:2
        rows = foldIndex==fold & block==b;
        aligned(rows,:) = aligned(rows,:)-mean(aligned(rows,:),1);
    end
end
residual = aligned;
for s = 1:120
    for b = 1:2
        rows = stimulus==s & block==b;
        residual(rows,:) = residual(rows,:)-mean(residual(rows,:),1);
    end
end
assert(all(isfinite(residual(:))) && all(sum(residual.^2,1)>0));

rows = cell(4,1);
for a = 1:2
    for animal = [2 1]
        row = 2*(a-1)+(3-animal);
        selected = frontClass==animal;
        observed = corr(residual(selected,a),residual(selected,3));
        boot = nan(opt.BootstrapSamples,1);
        for k = 1:opt.BootstrapSamples
            drawn = randi(30,30,1);
            indices = cell(30,1);
            for j = 1:30
                indices{j} = find(selected & quartet==drawn(j));
            end
            index = vertcat(indices{:});
            boot(k) = corr(residual(index,a),residual(index,3));
        end
        ci = prctile(boot,[2.5 97.5]);
        animalName = "crocodile";
        if animal==2; animalName = "monkey"; end
        rows{row} = table(areaNames(a),animalName,nnz(selected),30, ...
            observed,ci(1),ci(2), ...
            'VariableNames',{'lowerArea','attendedAnimal','nTrials', ...
            'nQuartets','pearsonR','ciLow','ciHigh'});
    end
end
summary = vertcat(rows{:});
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
stem = 'figaro_comp_back100_V1_V4_attention_IT_animal_decoder_noise';
OUT = struct('summary',summary,'accuracy',accuracy, ...
    'models',{model},'foldIndex',foldIndex,'residual',residual, ...
    'options',opt,'sourceSelectionFile',selectionFile, ...
    'sourceTrialResponseFile',cacheFile, ...
    'description',['Two-fold held-out elastic-net logistic decoders. ' ...
    'V1/V4 full-object quartet RF masks and attention-aligned scores; ' ...
    'IT monkey-positive animal score. Exact-stimulus/block centered ' ...
    'trial residuals and quartet-bootstrap 95% intervals.']);
OUT.summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
OUT.figureFile = fullfile(figureDir,[stem '_bars.png']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT','-v7.3');
drawBars(summary,OUT.figureFile);
disp(summary);
end

function drawBars(S,figureFile)
h = figure('Color','w','Visible','off','Position',[60 60 920 570]);
ax = axes(h);
values = reshape(S.pearsonR,2,2).';
low = reshape(S.ciLow,2,2).';
high = reshape(S.ciHigh,2,2).';
bars = bar(ax,1:2,values,'grouped','BarWidth',0.67);
bars(1).FaceColor = [0.75 0.27 0.19];
bars(2).FaceColor = [0.21 0.45 0.69];
hold(ax,'on');
for k = 1:2
    errorbar(ax,bars(k).XEndPoints,values(:,k), ...
        values(:,k)-low(:,k),high(:,k)-values(:,k), ...
        'k.','LineWidth',1.5,'CapSize',10,'HandleVisibility','off');
end
yline(ax,0,'-','HandleVisibility','off');
xticks(ax,1:2); xticklabels(ax,{'V1-IT','V4-IT'});
ylabel(ax,'Decoder residual correlation (Pearson r)');
title(ax,{'Figaro CompBack100 | attention and IT animal decoders', ...
    '300-500 ms | 95% quartet-bootstrap intervals'});
legend(ax,bars,{'Monkey attended','Crocodile attended'}, ...
    'Location','best');
grid(ax,'on'); box(ax,'off');
print(h,figureFile,'-dpng','-r200');
close(h);
end
