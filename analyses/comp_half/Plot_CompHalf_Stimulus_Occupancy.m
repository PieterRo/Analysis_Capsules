function OUT = Plot_CompHalf_Stimulus_Occupancy(varargin)
% Plot intact and chimera pair positions in all four canonical frames.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
parse(p,varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
figuresDir = fullfile(outputRoot,'figures');
metadataDir = fullfile(outputRoot,'metadata');
extras = fullfile(cfg.extrasRoot,'monkeyN');
intactFile = fullfile(extras,'_logs','temp_figs.mat');
chimeraFile = fullfile(extras,'_logs','temp_figs_half.mat');
sessionFile = fullfile(extras,'_logs', ...
    'ObjAtt_Shapes_comp_half_monkeyN_20230317_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_half', ...
    'ObjAtt_Shapes_comp_half_MUA_trials.mat');
stimulusDir = fullfile(extras,'comp_half');
assert(isfile(intactFile) && isfile(chimeraFile) && ...
    isfile(sessionFile) && isfile(trialFile) && ...
    isfolder(stimulusDir),'A required CompHalf input is missing.');
G = load(intactFile,'temp_figures');
H = load(chimeraFile,'temp_figures');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[596 9]) && ...
    size(trialInfo,2)==12 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=596) && ...
    all(max(abs(trialInfo(:,1:9)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'The 596-stimulus neural export does not match the session log.');

aligned = cell(2,2,149);
cueIndex = nan(149,2);
reconstructionIoU = nan(149,1);
secondaryReflected = false(149,1);
quartetType = zeros(149,1);
for quartet = 1:149
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7 9])== ...
        rows(1,[2 3 5 6 7 9]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Quartet %d is not the expected foreground/background crossing.', ...
        quartet);
    type = 1+rows(1,9);
    assert(ismember(type,[1 2]), ...
        'Unknown intact/chimera flag in quartet %d.',quartet);
    quartetType(quartet) = type;
    pair = objects{type};
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    for j = 2:4
        other = S.ALLCOORDS.(sprintf('stim_%d',stimuli(j)));
        assert(norm(double(coordinates.s-other.s))<1e-5, ...
            'Quartet %d does not share a cue position.',quartet);
        if j==2
            assert(norm(double(coordinates.t_fig-other.t_fig))<1e-5 && ...
                norm(double(coordinates.t_back-other.t_back))<1e-5, ...
                'Quartet %d changes geometry with background.',quartet);
        else
            assert(norm(double(coordinates.t_fig-other.t_back))<1e-5 && ...
                norm(double(coordinates.t_back-other.t_fig))<1e-5, ...
                'Quartet %d does not swap foreground targets.',quartet);
        end
    end
    [transforms,info] = recover_comp4_object_transforms( ...
        pair,rows(1,:),coordinates);
    cueIndex(quartet,:) = info.cueIndex;
    secondaryReflected(quartet) = info.secondaryReflected;
    displayPolygons = cell(1,2);
    predictedMask = false(768,1024);
    for object = 1:2
        displayPolygons{object} = apply_comp4_similarity( ...
            [double(pair{object}.X(:)), ...
            double(pair{object}.Y(:))],transforms{object});
        xy = displayPolygons{object};
        predictedMask = predictedMask | poly2mask( ...
            512+xy(:,1),384-xy(:,2),768,1024);
    end
    firstImage = imread(fullfile(stimulusDir, ...
        sprintf('%03d.bmp',stimuli(1))));
    secondImage = imread(fullfile(stimulusDir, ...
        sprintf('%03d.bmp',stimuli(2))));
    assert(isequal(size(firstImage),[768 1024 3]) && ...
        isequal(size(secondImage),size(firstImage)), ...
        'Unexpected bitmap dimensions in quartet %d.',quartet);
    observedMask = all(firstImage==secondImage,3);
    reconstructionIoU(quartet) = nnz(predictedMask & observedMask)/ ...
        nnz(predictedMask | observedMask);
    assert(reconstructionIoU(quartet)>0.95, ...
        'Quartet %d silhouette reconstruction is poor (IoU %.3f).', ...
        quartet,reconstructionIoU(quartet));
    for reference = 1:2
        other = 3-reference;
        transform = transforms{reference};
        aligned{type,reference,quartet} = ...
            ((displayPolygons{other}-transform.targetOrigin)/ ...
            transform.scale)/transform.rotation+transform.sourceOrigin;
    end
end
assert(nnz(quartetType==1)==80 && nnz(quartetType==2)==69, ...
    'The intact/chimera quartet counts changed.');

panelType = [1 1 2 2];
panelReference = [2 1 2 1];
referenceNames = {'Monkey','Crocodile','Moncodile','Cronkey'};
otherNames = {'crocodile','monkey','cronkey','moncodile'};
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1700 1400], ...
    'Name','CompHalf four-animal stimulus occupancy');
layout = tiledlayout(h,2,2,'Padding','compact', ...
    'TileSpacing','compact');
cueColors = [0.08 0.45 0.76;0.87 0.34 0.14];
for panel = 1:4
    type = panelType(panel);
    reference = panelReference(panel);
    object = objects{type}{reference};
    ax = nexttile(layout,panel);
    hold(ax,'on');
    allX = double(object.X(:));
    allY = double(object.Y(:));
    quartets = find(quartetType==type);
    for quartet = quartets(:).'
        xy = aligned{type,reference,quartet};
        fill(ax,xy(:,1),xy(:,2),[0.15 0.56 0.60], ...
            'FaceAlpha',0.035,'EdgeColor','none');
        allX = [allX;xy(:,1)]; %#ok<AGROW>
        allY = [allY;xy(:,2)]; %#ok<AGROW>
    end
    fill(ax,object.X,object.Y,[0.45 0.47 0.47], ...
        'EdgeColor',[0.18 0.20 0.20],'LineWidth',1.5);
    for cue = 1:2
        scatter(ax,object.cues(cue,1),object.cues(cue,2), ...
            60,cueColors(cue,:),'filled', ...
            'MarkerEdgeColor','w','LineWidth',1);
        text(ax,object.cues(cue,1),object.cues(cue,2), ...
            sprintf('  %d',cue),'Color',[0.12 0.14 0.14], ...
            'FontWeight','bold','VerticalAlignment','middle');
    end
    margin = 30;
    xlim(ax,[min(allX)-margin,max(allX)+margin]);
    ylim(ax,[min(allY)-margin,max(allY)+margin]);
    axis(ax,'equal');
    axis(ax,'off');
    title(ax,sprintf('%s | %s positions | %d quartets', ...
        referenceNames{panel},otherNames{panel},numel(quartets)), ...
        'FontWeight','bold');
end
title(layout,'CompHalf | paired-animal occupancy in canonical frames', ...
    'FontWeight','bold');
if ~isfolder(figuresDir); mkdir(figuresDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'comp_half_four_animal_stimulus_occupancy';
OUT = struct();
OUT.description = ['Stimulus geometry only: partner positions in ' ...
    'canonical monkey, crocodile, moncodile, and cronkey frames, ' ...
    'one arrangement per quartet.'];
OUT.names = referenceNames;
OUT.alignedOtherAnimal = aligned;
OUT.quartetType = quartetType;
OUT.cueIndex = cueIndex;
OUT.secondaryReflected = secondaryReflected;
OUT.reconstructionIoU = reconstructionIoU;
OUT.sourceGeometryFiles = {intactFile,chimeraFile};
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.figFile = fullfile(figuresDir,[stem '.fig']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r180');
savefig(h,OUT.figFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
fprintf('CompHalf occupancy: %d intact, %d chimera quartets; minimum mask IoU %.4f\n', ...
    nnz(quartetType==1),nnz(quartetType==2),min(reconstructionIoU));
fprintf('Saved %s\n',OUT.pngFile);
end
