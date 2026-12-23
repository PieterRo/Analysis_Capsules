function OUT = Build_CompHalf_IT_Cue_Target_RF_Masks(varargin)
% Assign IT RF centres to the cue or target portion of each posed animal.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'SplitFraction',0.5);
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
parse(p,varargin{:});
opt = p.Results;
assert(isnumeric(opt.SplitFraction) && isscalar(opt.SplitFraction) && ...
    opt.SplitFraction>0 && opt.SplitFraction<1);

extras = fullfile(cfg.extrasRoot,'monkeyN','_logs');
G = load(fullfile(extras,'temp_figs.mat'),'temp_figures');
H = load(fullfile(extras,'temp_figs_half.mat'),'temp_figures');
S = load(fullfile(extras, ...
    'ObjAtt_Shapes_comp_half_monkeyN_20230317_B1.mat'), ...
    'ALLMAT','ALLCOORDS');
V = load(fullfile(cfg.resultsRoot,'CompHalf','metadata', ...
    'comp_half_rf_visible_object_N.mat'),'VIS');
RF = V.VIS;
objects = {{G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4}, ...
    {H.temp_figures.class1_complexity1, ...
    H.temp_figures.class2_complexity1}};
conditions = double(S.ALLMAT);
assert(isequal(size(conditions),[596 9]));
sites = (769:1024).';
valid = RF.inBounds(sites);
assert(nnz(valid)==141);
xy = [double(RF.xRF(sites)),double(RF.yRF(sites))];
cueMask = false(numel(sites),149,2);
targetMask = false(numel(sites),149,2);
onAnimal = false(numel(sites),149,2);
cueIndex = zeros(149,2);
for q = 1:149
    stimulus = 4*(q-1)+1;
    row = conditions(stimulus,:);
    type = 1+row(9);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d',stimulus));
    [transforms,info] = recover_comp4_object_transforms( ...
        objects{type},row,coordinates);
    cueIndex(q,:) = info.cueIndex;
    for animal = 1:2
        template = objects{type}{animal};
        transform = transforms{animal};
        sourceXY = ((xy-transform.targetOrigin)/transform.scale)/ ...
            transform.rotation+transform.sourceOrigin;
        inside = valid & inpolygon(sourceXY(:,1),sourceXY(:,2), ...
            double(template.X(:)),double(template.Y(:)));
        cue = double(template.cues(info.cueIndex(animal),:));
        other = double(template.cues(3-info.cueIndex(animal),:));
        axisVector = other-cue;
        fraction = sum((sourceXY-cue).*axisVector,2)/ ...
            sum(axisVector.^2);
        onAnimal(:,q,animal) = inside;
        cueMask(:,q,animal) = inside & fraction<=opt.SplitFraction;
        targetMask(:,q,animal) = inside & fraction>opt.SplitFraction;
    end
end
assert(isequal(onAnimal,cueMask|targetMask) && ...
    ~any(cueMask(:)&targetMask(:)));
cueCount = reshape(sum(cueMask,1),149,2);
targetCount = reshape(sum(targetMask,1),149,2);
fprintf('IT RF sites: %d valid; median cue-side %.1f, target-side %.1f per animal/quartet.\n', ...
    nnz(valid),median(cueCount(:)),median(targetCount(:)));
fprintf('Zero support: cue %d/%d, target %d/%d animal/quartet combinations.\n', ...
    nnz(cueCount==0),numel(cueCount), ...
    nnz(targetCount==0),numel(targetCount));
OUT = struct('sites',sites,'valid',valid,'cueMask',cueMask, ...
    'targetMask',targetMask,'onAnimal',onAnimal, ...
    'cueCount',cueCount,'targetCount',targetCount, ...
    'cueIndex',cueIndex,'splitFraction',opt.SplitFraction, ...
    'note',['The split is a provisional perpendicular bisector of the ' ...
    'two canonical object cues, not a verified anatomical chimera cut. ' ...
    'Masks use potential object silhouettes, not foreground visibility.'], ...
    'sourceRFFile',RF.sourceRFFile, ...
    'sourceSessionFile',fullfile(extras, ...
    'ObjAtt_Shapes_comp_half_monkeyN_20230317_B1.mat'));
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(metadataDir); mkdir(metadataDir); end
name = sprintf('nilson_comp_half_IT_cue_target_RF_masks_split_%02d.mat', ...
    round(100*opt.SplitFraction));
save(fullfile(metadataDir,name),'OUT','-v7.3');
end
