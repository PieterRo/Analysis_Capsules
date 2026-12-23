function OUT = Build_Figaro_CompHalf_Growth_Cone_Predictors(varargin)
% Cue-to-RF costs for Figaro CompHalf using provisional animal outlines.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'FigaroCompHalf'));
addParameter(p,'MinimumInscribedDiameterDeg',1);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
selectionFile = fullfile(metadataDir, ...
    'figaro_comp_half_visual_responsiveness_threshold0p5.mat');
calibrationFile = fullfile(cfg.dataRoot,'Figaro','metadata','RFs.mat');
sessionFile = fullfile(cfg.dataRoot,'Figaro','logs','comp_half', ...
    'ObjAtt_Shapes_comp_half_monkeyF_20240501_B1.mat');
templateDir = fullfile(cfg.extrasRoot,'monkeyN','_logs');
geometryFiles = {fullfile(templateDir,'temp_figs.mat'), ...
    fullfile(templateDir,'temp_figs_half.mat')};
inputFiles = [{selectionFile,calibrationFile,sessionFile}, ...
    geometryFiles];
assert(all(cellfun(@isfile,inputFiles)), ...
    'A required Figaro predictor input is missing.');
A = load(selectionFile,'OUT'); RF = A.OUT;
assert(isequal(RF.siteTable.area,figaro_comp_half_area_map()), ...
    'Rebuild Figaro CompHalf visual responsiveness with the native channel map.');
A = load(calibrationFile,'pixperdeg');
pixelsPerDegree = double(A.pixperdeg);
S = load(sessionFile,'ALLMAT','ALLCOORDS');
G = load(geometryFiles{1},'temp_figures');
H = load(geometryFiles{2},'temp_figures');
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};
assert(isfinite(pixelsPerDegree) && pixelsPerDegree>0 && ...
    isequal(size(RF.visibleClass),[1024 228]) && ...
    isequal(size(S.ALLMAT),[228 9]) && ...
    isequal(size(RF.quartetType),[57 1]) && ...
    ~RF.bitmapValidated, ...
    'RF, calibration, or stimulus dimensions are invalid.');

F = load(RF.sourceRFFile,'all_centrex','all_centrey');
xRF = double(F.all_centrex(:));
yRF = double(F.all_centrey(:));
assert(numel(xRF)==1024 && numel(yRF)==1024);
displayXY = [xRF yRF];
growthCone = nan(1024,57);
pixelPathDeg = nan(1024,57);
euclideanDeg = nan(1024,57);
objectCode = zeros(1024,57,'uint8');
activeCue = zeros(1024,57,'uint8');
scaleByObject = nan(57,4);
cueByObject = nan(57,4);
pairPredictor = cell(2,1);
for type = 1:2
    pair = objects{type};
    quartets = find(RF.quartetType==type);
    nPairQuartets = numel(quartets);
    geometry = struct('monkey',pair{2}, ...
        'crocodile',pair{1});
    empty = struct('T',table(),'monkeyTransform',[], ...
        'crocodileTransform',[],'monkeyCueIndex',[], ...
        'crocodileCueIndex',[]);
    geometryByQuartet = repmat(empty,4*nPairQuartets,1);
    for localQ = 1:nPairQuartets
        q = quartets(localQ);
        stimuli = 4*(q-1)+(1:4);
        rows = double(S.ALLMAT(stimuli,:));
        assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
            all(all(rows(:,[2 3 5 6 7 9])== ...
            rows(1,[2 3 5 6 7 9]))) && ...
            1+rows(1,9)==type, ...
            'Quartet %d does not match the expected crossing.',q);
        coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
        [transforms,info] = recover_comp4_object_transforms( ...
            pair,rows(1,:),coordinates);
        canonical = cell(2,1);
        for c = 1:2
            transform = transforms{c};
            canonical{c} = ((displayXY-transform.targetOrigin)/ ...
                transform.scale)/transform.rotation+ ...
                transform.sourceOrigin;
        end
        firstClass = 2*type-1;
        secondClass = 2*type;
        visible = RF.visibleClass(:,stimuli);
        onFirst = any(visible==firstClass,2);
        onSecond = any(visible==secondClass,2);
        assert(all(onFirst | onSecond | all(visible==0,2) | ...
            all(visible==5,2)), ...
            'Unexpected visible-object classes in quartet %d.',q);
        T = table(onSecond,onFirst,canonical{2}(:,1), ...
            canonical{2}(:,2),canonical{1}(:,1), ...
            canonical{1}(:,2), ...
            'VariableNames',{'onMonkey','onCrocodile', ...
            'monkeyCanonicalX','monkeyCanonicalY', ...
            'crocodileCanonicalX','crocodileCanonicalY'});
        cueIndex = ones(1,2);
        cueIndex(rows(1,5)) = rows(1,7);
        assert(isequal(cueIndex,info.cueIndex), ...
            'Cue indices disagree in quartet %d.',q);
        geometryByQuartet(4*(localQ-1)+1) = struct('T',T, ...
            'monkeyTransform',transforms{2}, ...
            'crocodileTransform',transforms{1}, ...
            'monkeyCueIndex',cueIndex(2), ...
            'crocodileCueIndex',cueIndex(1));
    end
    P = compute_comp4_growth_cone_predictors( ...
        geometryByQuartet,geometry,pixelsPerDegree, ...
        'MinimumInscribedDiameterDeg', ...
        opt.MinimumInscribedDiameterDeg,'Verbose',true);
    pairPredictor{type} = P;
    growthCone(:,quartets) = P.growthCone;
    pixelPathDeg(:,quartets) = P.pixelPathDeg;
    euclideanDeg(:,quartets) = P.euclideanDeg;
    activeCue(:,quartets) = P.activeCue;
    code = P.objectCode;
    globalCode = zeros(size(code),'uint8');
    globalCode(code==1) = uint8(2*type);
    globalCode(code==2) = uint8(2*type-1);
    objectCode(:,quartets) = globalCode;
    scaleByObject(quartets,2*type-1) = P.scaleByObject(:,2);
    scaleByObject(quartets,2*type) = P.scaleByObject(:,1);
    cueByObject(quartets,2*type-1) = P.cueByObject(:,2);
    cueByObject(quartets,2*type) = P.cueByObject(:,1);
end

singleObject = false(1024,57);
for q = 1:57
    stimuli = 4*(q-1)+(1:4);
    visible = RF.visibleClass(:,stimuli);
    type = RF.quartetType(q);
    singleObject(:,q) = RF.inBounds & ...
        all(visible==visible(:,1),2) & ...
        visible(:,1)>=2*type-1 & ...
        visible(:,1)<=2*type;
end
assert(isequal(isfinite(growthCone),singleObject) && ...
    all(objectCode(singleObject)>=1 & ...
    objectCode(singleObject)<=4) && ...
    all(activeCue(singleObject)>=1 & ...
    activeCue(singleObject)<=2), ...
    'Growth predictor does not match single-object RF eligibility.');
OUT = struct();
OUT.description = ['Provisional cue-to-RF growth-cone cost from ' ...
    'Figaro calibration and inferred Nilson animal polygons.'];
OUT.growthCone = growthCone;
OUT.pixelPathDeg = pixelPathDeg;
OUT.euclideanDeg = euclideanDeg;
OUT.objectCode = objectCode;
OUT.objectCodeLabels = ["none";"crocodile";"monkey"; ...
    "cronkey";"moncodile"];
OUT.activeCue = activeCue;
OUT.scaleByObject = scaleByObject;
OUT.cueByObject = cueByObject;
OUT.pairPredictor = pairPredictor;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.nSites = 1024;
OUT.nQuartets = 57;
OUT.minimumInscribedDiameterDeg = ...
    opt.MinimumInscribedDiameterDeg;
OUT.bitmapValidated = false;
OUT.rfProvenanceNote = RF.rfProvenanceNote;
OUT.sourceSelectionFile = selectionFile;
OUT.sourceCalibrationFile = calibrationFile;
OUT.sourceSessionFile = sessionFile;
OUT.sourceGeometryFiles = geometryFiles;
OUT.resultFile = fullfile(metadataDir, ...
    'figaro_comp_half_growth_cone_predictors_provisional.mat');
save(OUT.resultFile,'OUT','-v7.3');
fprintf('Finite single-object site-quartets: %d\n', ...
    nnz(singleObject));
end
