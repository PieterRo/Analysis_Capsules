function OUT = Build_GridHalf_Growth_Cone_Predictors(monkey,server,maskDir,outDir)
% Read the verified figure/ground masks and keep the original RF centers fixed.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root,fullfile(root,'core','comp4'));
cfg = config();
assert(ismember(monkey,{'N','F'}));
name = ['monkey' monkey];
logRoot = fullfile(server,name,'_logs');
stem = ['ObjAtt_Shapes_back_grid_half_NEW1_' name '_20250211_B1.mat'];
S = load(fullfile(logRoot,stem),'ALLMAT','ALLCOORDS');
M = load(fullfile(maskDir,[name '_grid_masks.mat']),'monkeyMask', ...
    'crocodileMask','stimulusID','isChimera','targetIsMonkey');
Q = readtable(fullfile(maskDir,[name '_mask_qc.csv']));
rf = load(fullfile(cfg.matDir,['THINGS_RF1s_' monkey '.mat']), ...
    'all_centrex','all_centrey');
display = [double(rf.all_centrex(:)),double(rf.all_centrey(:))];
pixel = round(display.*[1 -1]+[512 384]);
valid = all(isfinite(pixel),2) & all(pixel>=[1 1],2) & ...
    all(pixel<=[1024 768],2);
lin = sub2ind([768 1024],pixel(valid,2),pixel(valid,1));
assert(isequal(S.ALLMAT(:,1),M.stimulusID,Q.stimulus_id) && ...
    isequal(logical(S.ALLMAT(:,9)),M.isChimera) && ...
    isequal(S.ALLMAT(:,4)==2,M.targetIsMonkey) && ...
    all(Q.rgb_mismatch_pixels==0) && isequal(size(display),[1024 2]));
pair = reshape(double(M.stimulusID),2,[]).';
nPairs = size(pair,1);
assert(all(S.ALLMAT(pair(:,1),4)==1 & S.ALLMAT(pair(:,2),4)==2) && ...
    isequal(S.ALLMAT(pair(:,1),[2:3 5:9]),S.ALLMAT(pair(:,2),[2:3 5:9])));
isChimera = M.isChimera(pair(:,1));
if strcmp(monkey,'N')
    ppd = 28.9;
    A = load(fullfile(cfg.extrasRoot,'monkeyN','RFs','BarMap_Nilson.mat'),'pixperdeg');
else
    ppd = 26.9;
    A = load(fullfile(cfg.dataRoot,'Figaro','metadata','RFs.mat'),'pixperdeg');
end
legacyPpd = double(A.pixperdeg);
growth = nan(1024,nPairs);
legacyGrowth = growth;
object = zeros(1024,nPairs,'uint8');
visible = object;
scale = nan(nPairs,2);
templates = {'temp_figs.mat','temp_figs_half.mat'};
complexity = [4 1];
empty = struct('T',table(),'monkeyTransform',[], ...
    'crocodileTransform',[],'monkeyCueIndex',1,'crocodileCueIndex',1);
for k = 1:2
    A = load(fullfile(logRoot,templates{k}),'temp_figures');
    a = A.temp_figures.(sprintf('class2_complexity%d',complexity(k)));
    b = A.temp_figures.(sprintf('class1_complexity%d',complexity(k)));
    geometry = struct('monkey',a,'crocodile',b);
    selected = find(isChimera==logical(k-1));
    G = repmat(empty,2*numel(selected),1);
    for j = 1:numel(selected)
        p = selected(j);
        id = pair(p,1);
        maskM = M.monkeyMask(:,:,id);
        maskC = M.crocodileMask(:,:,id);
        assert(isequal(maskM,M.monkeyMask(:,:,id+1)) && ...
            isequal(maskC,M.crocodileMask(:,:,id+1)));
        m = false(1024,1);
        c = false(1024,1);
        m(valid) = maskM(lin);
        c(valid) = maskC(lin);
        visible(:,p) = uint8(m)+2*uint8(c);
        lm = S.ALLCOORDS.(sprintf('stim_%d',id));
        lf = S.ALLCOORDS.(sprintf('stim_%d',id+1));
        assert(max(abs(double([lm.s-lf.s lm.t_back-lf.t_fig ...
            lm.t_fig-lf.t_back])))<1e-8);
        src = double(a.cues);
        shift = double(lm.s)-0.7*src(1,:);
        assert(norm(0.7*src(2,:)+shift-double(lm.t_back))<1e-8);
        cm = (display-shift)/0.7;
        [~,~,tr] = procrustes(double([lm.s;lm.t_fig]),double(b.cues), ...
            'reflection',logical(Q.crocodile_reflected(id)));
        cc = (display-tr.c(1,:))*tr.T.'/tr.b;
        G(2*j-1).T = table(m,c,cm(:,1),cm(:,2),cc(:,1),cc(:,2), ...
            'VariableNames',{'onMonkey','onCrocodile','monkeyCanonicalX', ...
            'monkeyCanonicalY','crocodileCanonicalX','crocodileCanonicalY'});
        G(2*j-1).monkeyTransform = struct('scale',0.7);
        G(2*j-1).crocodileTransform = struct('scale',tr.b);
    end
    P = compute_comp4_growth_cone_predictors(G,geometry,ppd, ...
        'StimuliPerLayout',2,'Verbose',false);
    legacy = compute_comp4_growth_cone_predictors(G,geometry,legacyPpd, ...
        'StimuliPerLayout',2,'Verbose',false);
    assert(isequal(P.objectCode,legacy.objectCode));
    growth(:,selected) = P.growthCone;
    legacyGrowth(:,selected) = legacy.growthCone;
    object(:,selected) = P.objectCode;
    scale(selected,:) = P.scaleByObject;
end
singleObject = ismember(visible,uint8([1 2]));
assert(isequal(isfinite(growth),singleObject) && ...
    isequal(isfinite(legacyGrowth),singleObject) && ...
    isequal(object(singleObject),visible(singleObject)));
OUT = struct('monkey',monkey,'pair',pair,'stimulusDesign',S.ALLMAT, ...
    'isChimera',isChimera,'displayRF',display,'inFrame',valid, ...
    'growthCone',growth,'compHalfCalibrationGrowthCone',legacyGrowth, ...
    'objectCode',object,'visibleCode',visible,'scale',scale, ...
    'pixelsPerDegree',ppd,'compHalfPixelsPerDegree',legacyPpd, ...
    'sourceMaskDir',maskDir,'sourceLog',fullfile(logRoot,stem));
save(fullfile(outDir,['GridHalf_growth_predictors_' monkey '.mat']),'OUT','-v7.3');
fprintf('%s: %d layouts, %d single-object site-layouts, %d overlap exclusions.\n', ...
    monkey,nPairs,nnz(singleObject),nnz(visible==3));
end
