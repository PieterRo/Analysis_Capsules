function OUT = Build_CompBack100_RF_Visibility(varargin)
% Label the visible animal at each Nilson RF center for all 320 images.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
parse(p,varargin{:});
metadataDir = fullfile(char(p.Results.OutputRoot),'metadata');
extras = fullfile(cfg.extrasRoot,'monkeyN');
geometryFile = fullfile(extras,'_logs','temp_figs.mat');
sessionFile = fullfile(extras,'_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
trialFile = fullfile(cfg.dataRoot,'Mr Nilson','comp_back100', ...
    'ObjAtt_Shapes_comp_back100_MUA_trials.mat');
rfFile = fullfile(cfg.matDir,'THINGS_RF1s_N.mat');
stimulusDir = fullfile(extras,'comp_back100');
assert(isfile(geometryFile) && isfile(sessionFile) && ...
    isfile(trialFile) && isfile(rfFile) && ...
    isfolder(stimulusDir), ...
    'A required Comp_back100 RF visibility input is missing.');
G = load(geometryFile,'temp_figures');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
R = load(rfFile,'all_centrex','all_centrey');
m = matfile(trialFile);
trialInfo = double(m.ALLMAT);
conditions = double(S.ALLMAT);
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
assert(isequal(size(conditions),[320 8]) && ...
    all(trialInfo(:,1)>=1 & trialInfo(:,1)<=320) && ...
    all(max(abs(trialInfo(:,1:8)- ...
    conditions(trialInfo(:,1),:)),[],2)<1e-9), ...
    'Trial conditions disagree with the stimulus definitions.');
xRF = double(R.all_centrex(:));
yRF = double(R.all_centrey(:));
nSites = numel(xRF);
assert(nSites==1024 && numel(yRF)==nSites, ...
    'Expected 1,024 Nilson RF centers.');
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF>=-512 & xRF<=512 & yRF>=-384 & yRF<=384;
visibleClass = zeros(nSites,320,'uint8');
onCrocodile = false(nSites,80);
onMonkey = false(nSites,80);
secondaryReflection = false(80,1);
reconstructionIoU = nan(80,1);
cueIndex = nan(80,2);
for quartet = 1:80
    stimuli = 4*(quartet-1)+(1:4);
    rows = conditions(stimuli,:);
    assert(all(rows(:,1)==stimuli.') && ...
        all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))) && ...
        isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]), ...
        'Quartet %d has invalid foreground/background crossing.',quartet);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
    for j = 2:4
        paired = S.ALLCOORDS.(sprintf('stim_%d',stimuli(j)));
        assert(norm(double(coordinates.s-paired.s))<1e-5, ...
            'Quartet %d has differing cue positions.',quartet);
        if j==2
            assert(norm(double(coordinates.t_fig-paired.t_fig))<1e-5 && ...
                norm(double(coordinates.t_back-paired.t_back))<1e-5, ...
                'Quartet %d changes geometry with background.',quartet);
        else
            assert(norm(double(coordinates.t_fig-paired.t_back))<1e-5 && ...
                norm(double(coordinates.t_back-paired.t_fig))<1e-5, ...
                'Quartet %d does not swap target positions.',quartet);
        end
    end
    [transforms,info] = recover_comp4_object_transforms( ...
        objects,rows(1,:),coordinates);
    secondaryReflection(quartet) = info.secondaryReflected;
    cueIndex(quartet,:) = info.cueIndex;
    predictedMask = false(768,1024);
    on = cell(1,2);
    for object = 1:2
        displayPolygon = apply_comp4_similarity( ...
            [double(objects{object}.X(:)), ...
            double(objects{object}.Y(:))],transforms{object});
        predictedMask = predictedMask | poly2mask( ...
            512+displayPolygon(:,1),384-displayPolygon(:,2), ...
            768,1024);
        on{object} = inBounds & inpolygon(xRF,yRF, ...
            displayPolygon(:,1),displayPolygon(:,2));
    end
    onCrocodile(:,quartet) = on{1};
    onMonkey(:,quartet) = on{2};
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
        'Quartet %d animal reconstruction is poor (IoU %.3f).', ...
        quartet,reconstructionIoU(quartet));
    overlap = on{1} & on{2};
    for j = 1:4
        frontClass = rows(j,5);
        if rows(j,4)==1
            frontClass = 3-frontClass;
        end
        visible = zeros(nSites,1,'uint8');
        visible(on{1} & ~on{2}) = 1;
        visible(on{2} & ~on{1}) = 2;
        visible(overlap) = uint8(frontClass);
        visible(~inBounds) = 3;
        visibleClass(:,stimuli(j)) = visible;
    end
end
assert(all(sum(cueIndex==1,1)==56) && ...
    all(sum(cueIndex==2,1)==24), ...
    'Cue counts differ from the validated Comp_back100 table.');
OUT = struct();
OUT.description = ['Visible object at each Nilson RF center in the 320 ' ...
    'Comp_back100 images: 0 background, 1 crocodile, 2 monkey, ' ...
    '3 invalid RF. Overlap belongs to the foreground animal.'];
OUT.visibleClass = visibleClass;
OUT.onCrocodile = onCrocodile;
OUT.onMonkey = onMonkey;
OUT.inBounds = inBounds;
OUT.xRF = xRF;
OUT.yRF = yRF;
OUT.cueIndex = cueIndex;
OUT.secondaryReflection = secondaryReflection;
OUT.reconstructionIoU = reconstructionIoU;
OUT.sourceRFFile = rfFile;
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.sourceGeometryFile = geometryFile;
OUT.sourceStimulusDir = stimulusDir;
OUT.rfProvenanceNote = ['Shared Nilson RF map used for CompNat; ' ...
    'independent verification for May 11-12 remains needed.'];
if ~isfolder(metadataDir)
    mkdir(metadataDir);
end
outputFile = fullfile(metadataDir, ...
    'comp_back100_rf_visible_object_N.mat');
save(outputFile,'OUT','-v7.3');
OUT.outputFile = outputFile;
fprintf('CompBack100 RF visibility: %d/%d in-bounds RF centers.\n', ...
    nnz(inBounds),nSites);
fprintf('Stimulus reconstruction IoU: min %.4f, median %.4f.\n', ...
    min(reconstructionIoU),median(reconstructionIoU));
fprintf('Saved %s\n',outputFile);
end
