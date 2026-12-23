function OUT = Plot_Figaro_CompBack100_Provisional_Occupancy(varargin)
% Infer Figaro partner positions from recorded geometry; bitmap check pending.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompBack100'));
parse(p,varargin{:});
opt = p.Results;

templateFile = fullfile(cfg.extrasRoot,'monkeyN','_logs','temp_figs.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_monkeyF_20240429_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_back100', ...
    'ObjAtt_comp_back100_MUA_trials.mat');
assert(isfile(templateFile) && isfile(sessionFile) && isfile(trialFile), ...
    'Figaro log, neural trials, or canonical outlines are missing.');
G = load(templateFile,'temp_figures');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[120 8]) && ...
    size(trialInfo,2)==10 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=120) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Figaro neural trials differ from the 120 logged stimulus definitions.');
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};

nQuartets = 30;
aligned = cell(2,nQuartets);
cueIndex = nan(nQuartets,2);
secondaryReflected = false(nQuartets,1);
for quartet = 1:nQuartets
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Figaro quartet %d does not contain the expected conditions.',quartet);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    for j = 2:4
        other = S.ALLCOORDS.(sprintf('stim_%d',stimuli(j)));
        assert(norm(double(coordinates.s-other.s))<1e-5, ...
            'Figaro quartet %d changes cue position.',quartet);
        if j==2
            sameGeometry = norm(double( ...
                coordinates.t_fig-other.t_fig))<1e-5 && ...
                norm(double(coordinates.t_back-other.t_back))<1e-5;
        else
            sameGeometry = norm(double( ...
                coordinates.t_fig-other.t_back))<1e-5 && ...
                norm(double(coordinates.t_back-other.t_fig))<1e-5;
        end
        assert(sameGeometry, ...
            'Figaro quartet %d does not preserve its paired geometry.',quartet);
    end
    [transforms,info] = recover_comp4_object_transforms( ...
        objects,rows(1,:),coordinates);
    cueIndex(quartet,:) = info.cueIndex;
    secondaryReflected(quartet) = info.secondaryReflected;
    displayPolygons = cell(1,2);
    for object = 1:2
        displayPolygons{object} = apply_comp4_similarity( ...
            [double(objects{object}.X(:)),double(objects{object}.Y(:))], ...
            transforms{object});
        xy = displayPolygons{object};
        assert(all(abs(xy(:,1))<=512+1e-5) && ...
            all(abs(xy(:,2))<=384+1e-5), ...
            'Inferred animal %d leaves the display in quartet %d.', ...
            object,quartet);
    end
    for reference = 1:2
        other = 3-reference;
        transform = transforms{reference};
        aligned{reference,quartet} = ...
            ((displayPolygons{other}-transform.targetOrigin)/ ...
            transform.scale)/transform.rotation+transform.sourceOrigin;
    end
end

assert(isequal(sum(cueIndex==1,1),[21 21]) && ...
    isequal(sum(cueIndex==2,1),[9 9]), ...
    'Unexpected Figaro cue counts.');
names = {'Crocodile','Monkey'};
cueColors = [0.08 0.45 0.76;0.87 0.34 0.14];
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1700 730], ...
    'Name','Figaro CompBack100 provisional occupancy');
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
for panel = 1:2
    reference = 3-panel;
    ax = nexttile(layout,panel);
    hold(ax,'on');
    object = objects{reference};
    allX = double(object.X(:));
    allY = double(object.Y(:));
    for quartet = 1:nQuartets
        xy = aligned{reference,quartet};
        fill(ax,xy(:,1),xy(:,2),[0.15 0.56 0.60], ...
            'FaceAlpha',0.055,'EdgeColor','none');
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
    title(ax,sprintf('%s frame | %s positions | %d quartets', ...
        names{reference},names{panel},nQuartets),'FontWeight','bold');
end
title(layout,sprintf(['Figaro CompBack100 | inferred paired-animal occupancy\n' ...
    'Recorded coordinates; Nilson canonical outlines; bitmap check pending']), ...
    'FontWeight','bold');

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'figaro_comp_back100_provisional_occupancy';
OUT = struct();
OUT.description = ['Figaro logged coordinates transformed with Nilson ' ...
    'canonical outlines. Figaro bitmaps are unavailable locally; ' ...
    'silhouettes and secondary reflection choices remain provisional.'];
OUT.alignedOtherAnimal = aligned;
OUT.cueIndex = cueIndex;
OUT.secondaryReflected = secondaryReflected;
OUT.nQuartets = nQuartets;
OUT.bitmapValidated = false;
OUT.sourceTemplateFile = templateFile;
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.figFile = fullfile(figureDir,[stem '.fig']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r180');
savefig(h,OUT.figFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
fprintf('Figaro CompBack100 provisional occupancy: %d quartets, %d inferred secondary reflections.\n', ...
    nQuartets,nnz(secondaryReflected));
end
