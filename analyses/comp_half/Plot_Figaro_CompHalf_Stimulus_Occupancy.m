function OUT = Plot_Figaro_CompHalf_Stimulus_Occupancy(varargin)
% Plot inferred Figaro partner positions using Nilson canonical outlines.
% Figaro bitmaps are unavailable locally, so silhouettes are unverified.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
parse(p,varargin{:});
opt = p.Results;

templateDir = fullfile(cfg.extrasRoot,'monkeyN','_logs');
intactFile = fullfile(templateDir,'temp_figs.mat');
chimeraFile = fullfile(templateDir,'temp_figs_half.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_half', ...
    'ObjAtt_Shapes_comp_half_monkeyF_20240501_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Figaro','comp_half', ...
    'ObjAtt_comp_half_MUA_trials.mat');
assert(isfile(intactFile) && isfile(chimeraFile) && ...
    isfile(sessionFile) && isfile(trialFile), ...
    'A Figaro session or canonical template file is missing.');
G = load(intactFile,'temp_figures');
H = load(chimeraFile,'temp_figures');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[228 9]) && ...
    size(trialInfo,2)==11 && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=228) && ...
    all(max(abs(trialInfo(:,1:9)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'The 228-stimulus Figaro neural export differs from the session log.');
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};

nQuartets = 57;
aligned = cell(2,2,nQuartets);
cueIndex = nan(nQuartets,2);
quartetType = zeros(nQuartets,1);
secondaryReflected = false(nQuartets,1);
for quartet = 1:nQuartets
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7 9])==rows(1,[2 3 5 6 7 9]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Figaro quartet %d does not have the expected four conditions.', ...
        quartet);
    type = 1+rows(1,9);
    assert(ismember(type,[1 2]), ...
        'Unknown intact/chimera flag in Figaro quartet %d.',quartet);
    quartetType(quartet) = type;
    pair = objects{type};
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    assert(double(coordinates.half)==rows(1,9), ...
        'Figaro quartet %d has inconsistent chimera metadata.',quartet);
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
            'Figaro quartet %d does not preserve its paired geometry.', ...
            quartet);
    end
    [transforms,info] = recover_comp4_object_transforms( ...
        pair,rows(1,:),coordinates);
    cueIndex(quartet,:) = info.cueIndex;
    secondaryReflected(quartet) = info.secondaryReflected;
    displayPolygons = cell(1,2);
    for object = 1:2
        displayPolygons{object} = apply_comp4_similarity( ...
            [double(pair{object}.X(:)),double(pair{object}.Y(:))], ...
            transforms{object});
    end
    for reference = 1:2
        other = 3-reference;
        transform = transforms{reference};
        aligned{type,reference,quartet} = ...
            ((displayPolygons{other}-transform.targetOrigin)/ ...
            transform.scale)/transform.rotation+transform.sourceOrigin;
    end
end
assert(nnz(quartetType==1)==30 && nnz(quartetType==2)==27, ...
    'Figaro intact/chimera quartet counts changed.');

panelType = [1 1 2 2];
panelReference = [2 1 2 1];
referenceNames = {'Monkey','Crocodile','Moncodile','Cronkey'};
otherNames = {'crocodile','monkey','cronkey','moncodile'};
cueColors = [0.08 0.45 0.76;0.87 0.34 0.14];
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1700 1400], ...
    'Name','Figaro CompHalf inferred occupancy');
layout = tiledlayout(h,2,2,'Padding','compact', ...
    'TileSpacing','compact');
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
            'FaceAlpha',0.06,'EdgeColor','none');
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
title(layout,sprintf(['Figaro CompHalf | inferred paired-animal occupancy\n' ...
    'Nilson outlines; Figaro bitmap and reflection checks pending']), ...
    'FontWeight','bold');

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
stem = 'figaro_comp_half_four_animal_inferred_occupancy';
OUT = struct();
OUT.description = ['Figaro recorded cue/target coordinates transformed ' ...
    'with Nilson canonical animal outlines. Figaro bitmaps were not ' ...
    'available locally; silhouette placement and secondary reflection ' ...
    'choices are provisional, not validated against observed pixels.'];
OUT.names = referenceNames;
OUT.alignedOtherAnimal = aligned;
OUT.quartetType = quartetType;
OUT.cueIndex = cueIndex;
OUT.secondaryReflected = secondaryReflected;
OUT.sourceGeometryFiles = {intactFile,chimeraFile};
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.bitmapValidated = false;
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.figFile = fullfile(figureDir,[stem '.fig']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
print(h,OUT.pngFile,'-dpng','-r180');
savefig(h,OUT.figFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
fprintf('Figaro occupancy: %d intact, %d chimera quartets; %d inferred secondary reflections.\n', ...
    nnz(quartetType==1),nnz(quartetType==2),nnz(secondaryReflected));
end
