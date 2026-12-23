function reconstruct_grid_masks(server, dropbox, out)
% Recover masks for the actual saved grid images without using RF data.
old = fullfile(server,'_stims','_old','Animals');
city = imread(fullfile(old,'city.png'));
assert(isequal(size(city),[768 1024 3]));
pixOffset = [512 384];
fileNames = {'monkey_2_IN_orig.png','crocodile_IN_orig.png'; ...
             'monkey_2_IN_half3.png','crocodile_IN_half2.png'};
for iMonkey = 1:2
    labels = {'monkeyN','monkeyF'};
    localDirs = {'Mr Nilson','Figaro'};
    monkey = labels{iMonkey};
    logRoot = fullfile(server,monkey,'_logs');
    master = load(fullfile(logRoot, ...
        ['ObjAtt_Shapes_back_grid_half_NEW1_',monkey,'_20250211_B1.mat']), ...
        'ALLMAT','ALLCOORDS');
    meta = load(fullfile(dropbox,'data',localDirs{iMonkey},'back_grid_half_NEW1', ...
        'ObjAtt_back_grid_half_NEW1_trial_metadata.mat'),'ALLMAT');
    halfFiles = {'temp_figs.mat','temp_figs_half.mat'};
    templates = cell(2,2);
    textures = cell(2,2);
    for k = 1:2
        S = load(fullfile(logRoot,halfFiles{k}),'temp_figures');
        complexity = [4 1];
        for animal = 1:2
            templates{k,animal} = S.temp_figures.(sprintf('class%d_complexity%d', ...
                3-animal,complexity(k)));
            textures{k,animal} = imread(fullfile(old,fileNames{k,animal}));
        end
    end
    bmpDir = fullfile(server,'_stims',monkey,'back_grid_half_NEW');
    n = size(master.ALLMAT,1);
    assert(isequal(master.ALLMAT(:,1),(1:n)') && all(master.ALLMAT(:,5)==2));
    P = [768 1024 n];
    monkeyMask = false(P);
    crocodileMask = false(P);
    metadata = nan(n,20);
    cueXY = nan(n,2);
    monkeyEndXY = cueXY;
    crocodileEndXY = cueXY;
    for j = 1:n
        r = double(master.ALLMAT(j,:));
        id = r(1);
        k = r(9)+1;
        fg = r(4);
        assert(ismember(fg,1:2) && ismember(k,1:2));
        recorded = imread(fullfile(bmpDir,sprintf('%03d.bmp',id)));
        assert(isequal(size(recorded),size(city)));
        c = master.ALLCOORDS.(sprintf('stim_%d',id));
        s = double(c.s);
        if fg==2
            ends = double([c.t_fig;c.t_back]);
        else
            ends = double([c.t_back;c.t_fig]);
        end
        q = double(templates{k,1}.cues);
        shift = s-0.7*q(1,:);
        err = norm(0.7*q(2,:)+shift-ends(1,:));
        assert(err < 1e-8,'Stim %d does not match the primary generator pose: %.8g',id,err);
        q = double(templates{k,2}.cues);
        contours = cell(1,2);
        contours{1} = 0.7*outline(templates{k,1})+shift;
        pixS = imCoords(s,pixOffset);
        animalRGB = cell(1,2);
        [maskA,animalRGB{1}] = renderAnimal(templates{k,1},contours{1},textures{k,1},pixOffset);
        observedObject = any(city~=recorded,3);
        candidates = [0 1];
        nWrong = nan(1,numel(candidates));
        outlineWrong = nWrong;
        bMasks = cell(1,2);
        for f = 1:numel(candidates)
            [~,~,tr] = procrustes([s;ends(2,:)],q,'reflection',logical(candidates(f)));
            contours{2} = tr.b*outline(templates{k,2})*tr.T+tr.c(1,:);
            [maskB,animalRGB{2}] = renderAnimal(templates{k,2},contours{2},textures{k,2},pixOffset);
            bMasks{f} = maskB;
            recon = compose(city,maskA,maskB,animalRGB,fg);
            nWrong(f) = nnz(any(recon~=recorded,3));
            outlineWrong(f) = nnz(xor(maskA|maskB,observedObject));
        end
        [nPixelRGBMismatch,idx] = min(nWrong);
        assert(nWrong(1)~=nWrong(2),'Stim %d: bitmap does not resolve reflection.',id);
        maskB = bMasks{idx};
        unionMask = maskA | maskB;
        assert(any(maskA(:)) && any(maskB(:)));
        monkeyMask(:,:,j) = maskA;
        crocodileMask(:,:,j) = maskB;
        cueXY(j,:) = pixS;
        monkeyEndXY(j,:) = imCoords(ends(1,:),pixOffset);
        crocodileEndXY(j,:) = imCoords(ends(2,:),pixOffset);
        metadata(j,:) = [id,r(2),r(8),r(9),fg,nnz(meta.ALLMAT(:,1)==id), ...
            candidates(idx),nnz(maskA),nnz(maskB),nnz(maskA&maskB),nnz(unionMask), ...
            nnz(observedObject),nnz(observedObject&~unionMask),nnz(unionMask&~observedObject), ...
            nPixelRGBMismatch,nnz(maskA&observedObject),nnz(maskB&observedObject), ...
            max(nWrong),outlineWrong(idx),err];
        if j==1 || mod(j,25)==0 || j==n
            fprintf('%s %d/%d: RGB mismatch median %.1f, latest %d\n',monkey,j,n, ...
                median(metadata(1:j,15)),nPixelRGBMismatch);
        end
    end
    variables = {'stimulus_id','array','grid_position','chimera','foreground_code', ...
        'n_correct_trials','crocodile_reflected','monkey_pixels','crocodile_pixels', ...
        'overlap_pixels','union_pixels','bitmap_changed_pixels', ...
        'changed_pixels_outside_union','mask_pixels_equal_to_background', ...
        'rgb_mismatch_pixels','monkey_on_changed_pixels','crocodile_on_changed_pixels', ...
        'opposite_reflection_mismatch','union_xor_with_background_change','anchor_error_px'};
    QC = array2table(metadata,'VariableNames',variables);
    stimulusID = QC.stimulus_id;
    isChimera = logical(QC.chimera);
    targetIsMonkey = QC.foreground_code==2;
    usedInCorrectTrials = QC.n_correct_trials>0;
    nCorrectTrials = QC.n_correct_trials;
    maskFormat = 'Logical [row,column,stimulus], including the parts hidden by overlap. Cue and endpoint coordinates are MATLAB x,y.';
    save(fullfile(out,[monkey,'_grid_masks.mat']),'monkeyMask','crocodileMask', ...
        'stimulusID','isChimera','targetIsMonkey','usedInCorrectTrials','cueXY', ...
        'monkeyEndXY','crocodileEndXY','nCorrectTrials','maskFormat','-v7.3');
    writetable(QC,fullfile(out,[monkey,'_mask_qc.csv']));
end
end

function xy = outline(t)
xy = double([t.X(:),t.Y(:)]);
end

function xy = imCoords(xy,offset)
xy = [xy(:,1)+offset(1),offset(2)-xy(:,2)];
end

function [mask,rgb] = renderAnimal(t,xy,texture,offset)
xy = imCoords(xy,offset);
tform = fitgeotrans(outline(t),xy,'affine');
mask = poly2mask(xy(:,1),xy(:,2),768,1024);
rgb = imwarp(texture,tform,'OutputView',imref2d([768 1024]));
end

function r = compose(city,a,b,rgb,fg)
if fg==2
    b(a) = false;
else
    a(b) = false;
end
r = city;
for k = 1:3
    layer = r(:,:,k);
    first = rgb{1}(:,:,k);
    second = rgb{2}(:,:,k);
    layer(a) = first(a);
    layer(b) = second(b);
    r(:,:,k) = layer;
end
end
