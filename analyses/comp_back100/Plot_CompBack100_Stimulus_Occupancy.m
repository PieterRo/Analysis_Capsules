function OUT = Plot_CompBack100_Stimulus_Occupancy(varargin)
% Plot the paired animal positions in both canonical animal frames.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
parse(p,varargin{:});
opt = p.Results;
outputRoot = char(opt.OutputRoot);
figuresDir = fullfile(outputRoot,'figures');
metadataDir = fullfile(outputRoot,'metadata');
extras = fullfile(cfg.extrasRoot,'monkeyN');
geometryFile = fullfile(extras,'_logs','temp_figs.mat');
sessionFile = fullfile(extras,'_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
stimulusDir = fullfile(extras,'comp_back100');
assert(isfile(geometryFile) && isfile(sessionFile) && ...
    isfile(trialFile) && isfolder(stimulusDir), ...
    'A required Comp_back100 stimulus or trial file is missing.');
G = load(geometryFile,'temp_figures');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[320 8]) && ...
    size(trialInfo,2)>=9 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=320) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'The neural trials do not match the 320 stimulus definitions.');

aligned = cell(2,80);
cueIndex = nan(80,2);
reconstructionIoU = nan(80,1);
reflection = false(80,1);
for quartet = 1:80
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Quartet %d changes more than foreground and background.',quartet);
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
        objects,rows(1,:),coordinates);
    cueIndex(quartet,:) = info.cueIndex;
    reflection(quartet) = info.secondaryReflected;
    displayPolygons = cell(1,2);
    predictedMask = false(768,1024);
    for object = 1:2
        displayPolygons{object} = apply_comp4_similarity( ...
            [double(objects{object}.X(:)), ...
            double(objects{object}.Y(:))],transforms{object});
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
        aligned{reference,quartet} = ((displayPolygons{other}- ...
            transform.targetOrigin)/transform.scale)/ ...
            transform.rotation+transform.sourceOrigin;
    end
end

assert(all(sum(cueIndex==1,1)==56) && ...
    all(sum(cueIndex==2,1)==24), ...
    'Unexpected cue distribution across the 80 quartets.');
names = {'Crocodile','Monkey'};
h = figure('Color','w','Visible','off', ...
    'Position',[60 60 1800 760], ...
    'Name','CompBack100 animal occupancy');
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
for panel = 1:2
    reference = 3-panel;
    ax = nexttile(layout,panel);
    hold(ax,'on');
    allX = double(objects{reference}.X(:));
    allY = double(objects{reference}.Y(:));
    for quartet = 1:80
        xy = aligned{reference,quartet};
        fill(ax,xy(:,1),xy(:,2),[0.15 0.56 0.60], ...
            'FaceAlpha',0.035,'EdgeColor','none');
        allX = [allX;xy(:,1)]; %#ok<AGROW>
        allY = [allY;xy(:,2)]; %#ok<AGROW>
    end
    fill(ax,objects{reference}.X,objects{reference}.Y, ...
        [0.45 0.47 0.47],'EdgeColor',[0.18 0.20 0.20], ...
        'LineWidth',1.5);
    cueColors = [0.08 0.45 0.76;0.87 0.34 0.14];
    for cue = 1:2
        scatter(ax,objects{reference}.cues(cue,1), ...
            objects{reference}.cues(cue,2),60,cueColors(cue,:), ...
            'filled','MarkerEdgeColor','w','LineWidth',1);
        text(ax,objects{reference}.cues(cue,1), ...
            objects{reference}.cues(cue,2), ...
            sprintf('  %d',cue),'Color',[0.12 0.14 0.14], ...
            'FontWeight','bold','VerticalAlignment','middle');
    end
    margin = 30;
    xlim(ax,[min(allX)-margin,max(allX)+margin]);
    ylim(ax,[min(allY)-margin,max(allY)+margin]);
    axis(ax,'equal');
    axis(ax,'off');
    title(ax,sprintf('%s frame | %s positions', ...
        names{reference},names{panel}), 'FontWeight','bold');
end
title(layout,'CompBack100 | 80 unique animal arrangements', ...
    'FontWeight','bold');
if ~isfolder(figuresDir)
    mkdir(figuresDir);
end
if ~isfolder(metadataDir)
    mkdir(metadataDir);
end
stem = 'comp_back100_monkey_crocodile_stimulus_occupancy';
OUT = struct();
OUT.description = ['Stimulus geometry only: paired animal positions ' ...
    'aligned to canonical monkey and crocodile, one per quartet.'];
OUT.alignedOtherAnimal = aligned;
OUT.cueIndex = cueIndex;
OUT.secondaryReflected = reflection;
OUT.reconstructionIoU = reconstructionIoU;
OUT.nQuartets = 80;
OUT.sourceGeometryFile = geometryFile;
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.pngFile = fullfile(figuresDir,[stem '.png']);
OUT.figFile = fullfile(figuresDir,[stem '.fig']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r200');
savefig(h,OUT.figFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
fprintf('CompBack100 stimulus occupancy: 80 quartets, minimum mask IoU %.4f\n', ...
    min(reconstructionIoU));
fprintf('Saved %s\n',OUT.pngFile);
end
