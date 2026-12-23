function OUT = Compare_IT_Target_Distractor_Spatial_Tuning_N()
% Compare Nilson IT position tuning for the visible target and distractor.
% This is a separate exploratory analysis; GaussianOccupancy_Tuning_IT is
% neither changed nor refitted. Each candidate spatial field is shared by
% target and distractor, while their gains are fitted independently.

P = struct();
P.nFolds = 5;
P.minStimuli = 80;
P.gaussianGridStride = 2; % Geometry-only thinning of the existing library.
P.minCenterSigmaPx = 101; % Broad fields for overall capsule-center position.
P.rampAnglesDeg = 0:10:170; % Opposite angles are redundant with signed gains.
P.varianceFloorFraction = 1e-3;
P.minGaussianSupportFraction = 0.05; % Guard against templates touched by very few stimuli.
P.progressEvery = 20;

cfg = config();
dataPath = fullfile(cfg.matDir, 'GaussianOccupancy_Tuning_IT_N.mat');
libraryPath = fullfile(cfg.matDir, 'GaussianOccupancy_Library_IT_N.mat');
geometryPath = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
summaryPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
assert(exist(dataPath, 'file') == 2 && exist(libraryPath, 'file') == 2 && ...
    exist(geometryPath, 'file') == 2 && exist(summaryPath, 'file') == 2, ...
    'The Nilson IT Gaussian cache, geometry, and response summary are required.');

S = load(dataPath, 'OUT');
C = load(libraryPath, 'Library', 'overlapYellow', 'overlapPurple');
G = load(geometryPath, 'ALLCOORDS', 'RTAB384');
responseSummary = load_capsules_struct_exclusion_aware(summaryPath, 'N', 'cfg', cfg);
old = S.OUT;
nStim = size(responseSummary.meanAct, 2);
nSites = numel(old.RFrange);
assert(nStim == 384 && size(C.overlapYellow, 1) == nStim && ...
    size(C.overlapPurple, 1) == nStim && size(G.RTAB384, 1) == nStim, ...
    'Gaussian responses, overlaps, and geometry must describe the same 384 stimuli.');
assert(isequal(double(C.Library.sigmaPx(:)), double(old.Library.sigmaPx(:))), ...
    'The Gaussian library does not match the fitted response cache.');

idx = thin_gaussian_library(C.Library, P.gaussianGridStride);
fprintf('Nilson IT: %d sites, %d stimuli, %d/%d Gaussian candidates\n', ...
    nSites, nStim, numel(idx), numel(C.Library.sigmaPx));

% Fig arm is the attended capsule. The back arm is only visible outside
% the fig arm; the existing color-overlap cache uses that same paint order.
[areaT, areaD, centerT, centerD] = visible_capsule_geometry(G.ALLCOORDS, ...
    G.RTAB384, nStim, C.Library.imageSize);
[centerGeomT, centerGeomD] = geometric_capsule_centers(G.ALLCOORDS, nStim);
targetYellow = G.RTAB384(:, 8) == 2;
assert(all(ismember(G.RTAB384(:, 8), [1 2])), 'Unexpected color assignment.');
assert(all(areaT > 0 & areaD > 0), 'One or more visible capsules are empty.');

yellow = double(C.overlapYellow(:, idx));
purple = double(C.overlapPurple(:, idx));
gaussianT = purple;
gaussianD = yellow;
gaussianT(targetYellow, :) = yellow(targetYellow, :);
gaussianD(targetYellow, :) = purple(targetYellow, :);
gaussianT = 1e6 * bsxfun(@rdivide, gaussianT, areaT);
gaussianD = 1e6 * bsxfun(@rdivide, gaussianD, areaD);
clear yellow purple C

centerIdx = idx(double(old.Library.sigmaPx(idx)) >= P.minCenterSigmaPx);
centerGaussianT = gaussian_at_centers(centerGeomT, old.Library, centerIdx);
centerGaussianD = gaussian_at_centers(centerGeomD, old.Library, centerIdx);
theta = P.rampAnglesDeg(:).' * pi / 180;
axesXY = [cos(theta); sin(theta)];
rampT = (centerGeomT * axesXY) / 100;
rampD = (centerGeomD * axesXY) / 100;
bases = {struct('name', 'Gaussian mask occupancy', 'T', gaussianT, 'D', gaussianD, 'gaussian', true), ...
    struct('name', 'Broad Gaussian capsule center', 'T', centerGaussianT, 'D', centerGaussianD, 'gaussian', true), ...
    struct('name', 'Linear center gradient', 'T', rampT, 'D', rampD, 'gaussian', false)};
clear gaussianT gaussianD centerGaussianT centerGaussianD rampT rampD
nBasis = numel(bases);

Z = [ones(nStim, 1), double(targetYellow)];
fold = mod(ceil((1:nStim).' / 8) - 1, P.nFolds) + 1;
assert(all(fold(1:8:end) == fold(8:8:end)), ...
    'All eight stimuli of a quartet group must stay in one fold.');

windows = {'Early', 'Late'};
OUT = struct();
OUT.settings = P;
OUT.siteIds = old.RFrange(:);
OUT.gaussianLibraryIdx = idx(:);
OUT.centerGaussianLibraryIdx = centerIdx(:);
OUT.gaussianCenterX = C_library_field(old.Library, 'centerX', idx);
OUT.gaussianCenterY = C_library_field(old.Library, 'centerY', idx);
OUT.gaussianSigmaPx = C_library_field(old.Library, 'sigmaPx', idx);
OUT.rampAnglesDeg = P.rampAnglesDeg(:);
OUT.areaTarget = areaT;
OUT.areaDistractor = areaD;
OUT.centerTarget = centerT;
OUT.centerDistractor = centerD;
OUT.geometricCenterTarget = centerGeomT;
OUT.geometricCenterDistractor = centerGeomD;
OUT.fold = fold;
OUT.modelNames = cellfun(@(b) b.name, bases, 'UniformOutput', false);
OUT.scoreNames = {'targetOnly', 'distractorOnly', 'joint'};

for iWindow = 1:2
    responseBin = iWindow + 1;
    yAll = double(responseSummary.meanAct(old.RFrange, :, responseBin));
    squaredAll = double(responseSummary.meanSqAct(old.RFrange, :, responseBin));
    if isvector(responseSummary.nTrials)
        trialsAll = repmat(double(responseSummary.nTrials(:)).', nSites, 1);
    else
        trialsAll = double(responseSummary.nTrials(old.RFrange, :));
    end
    varianceAll = max(0, squaredAll - yAll.^2) ./ max(trialsAll - 1, 1);
    varianceAll(trialsAll <= 1) = NaN;
    result = repmat(struct('status', 'not_fit', 'nStimuli', 0, ...
        'cvR2', nan(nBasis, 3), 'fullR2', nan(nBasis, 3), ...
        'bestCandidate', nan(nBasis, 3), 'jointGains', nan(nBasis, 2)), nSites, 1);

    for iSite = 1:nSites
        y = yAll(iSite, :).';
        v = varianceAll(iSite, :).';
        valid = isfinite(y) & isfinite(v) & v > 0;
        result(iSite).nStimuli = nnz(valid);
        if nnz(valid) < P.minStimuli
            result(iSite).status = 'too_few_stimuli';
            continue;
        end
        vFloor = max(median(v(valid)) * P.varianceFloorFraction, 1e-6);
        weight = 1 ./ max(v, vFloor);
        result(iSite).status = 'ok';

        for iBasis = 1:numel(bases)
            B = bases{iBasis};
            prediction = nan(nStim, 3);
            baselinePrediction = nan(nStim, 1);
            for iFold = 1:P.nFolds
                train = valid & fold ~= iFold;
                test = valid & fold == iFold;
                if nnz(train) < P.minStimuli / 2 || ~any(test)
                    continue;
                end
                chosen = select_candidates(y(train), weight(train), Z(train, :), ...
                    B.T(train, :), B.D(train, :), B.gaussian, P);
                baselinePrediction(test) = weighted_predict(y(train), weight(train), ...
                    Z(train, :), Z(test, :));
                for iModel = 1:3
                    j = chosen(iModel);
                    [Xtrain, Xtest] = design_for_model(Z, B.T, B.D, train, test, j, iModel);
                    prediction(test, iModel) = weighted_predict(y(train), weight(train), ...
                        Xtrain, Xtest);
                end
            end
            scored = valid & isfinite(baselinePrediction) & all(isfinite(prediction), 2);
            if any(scored)
                ss0 = sum(weight(scored) .* (y(scored) - baselinePrediction(scored)).^2);
                if ss0 > 0
                    for iModel = 1:3
                        ss = sum(weight(scored) .* (y(scored) - prediction(scored, iModel)).^2);
                        result(iSite).cvR2(iBasis, iModel) = 1 - ss / ss0;
                    end
                end
            end

            chosenFull = select_candidates(y(valid), weight(valid), Z(valid, :), ...
                B.T(valid, :), B.D(valid, :), B.gaussian, P);
            baseFull = weighted_predict(y(valid), weight(valid), Z(valid, :), Z(valid, :));
            ss0Full = sum(weight(valid) .* (y(valid) - baseFull).^2);
            for iModel = 1:3
                j = chosenFull(iModel);
                [Xtrain, ~] = design_for_model(Z, B.T, B.D, valid, valid, j, iModel);
                [fullPrediction, coeff] = weighted_predict(y(valid), weight(valid), Xtrain, Xtrain);
                if ss0Full > 0
                    result(iSite).fullR2(iBasis, iModel) = 1 - ...
                        sum(weight(valid) .* (y(valid) - fullPrediction).^2) / ss0Full;
                end
                result(iSite).bestCandidate(iBasis, iModel) = j;
                if iModel == 3
                    result(iSite).jointGains(iBasis, :) = coeff(end-1:end).';
                end
            end
        end

        if mod(iSite, P.progressEvery) == 0 || iSite == nSites
            fprintf('%s: %d/%d sites\n', windows{iWindow}, iSite, nSites);
        end
    end
    OUT.(windows{iWindow}) = result;
end

outDir = fullfile(cfg.repoRoot, 'results', 'it_spatial_tuning_nilson');
if exist(outDir, 'dir') ~= 7
    mkdir(outDir);
end
outPath = fullfile(outDir, 'target_distractor_gaussian_ramp_N.mat');
save(outPath, 'OUT', '-v7.3');
make_summary_figure(OUT, fullfile(outDir, 'target_distractor_gaussian_ramp_N.png'));
fprintf('Saved %s\n', outPath);
print_summary(OUT);
end

function [centerT, centerD] = geometric_capsule_centers(ALLCOORDS, nStim)
centerT = nan(nStim, 2);
centerD = nan(nStim, 2);
for iStim = 1:nStim
    stim = ALLCOORDS.(sprintf('stim_%d', iStim));
    cue = double(stim.s(:)).';
    centerT(iStim, :) = 0.5 * (cue + double(stim.t_fig(:)).');
    centerD(iStim, :) = 0.5 * (cue + double(stim.t_back(:)).');
end
end

function values = gaussian_at_centers(centers, Library, idx)
cx = double(Library.centerX(idx)).';
cy = double(Library.centerY(idx)).';
sigma = double(Library.sigmaPx(idx)).';
dx = bsxfun(@minus, centers(:, 1), cx);
dy = bsxfun(@minus, centers(:, 2), cy);
values = exp(-bsxfun(@rdivide, dx.^2 + dy.^2, 2 * sigma.^2));
end

function values = C_library_field(Library, name, idx)
fieldValues = Library.(name);
values = double(fieldValues(idx));
values = values(:);
end

function idx = thin_gaussian_library(Library, stride)
idx = [];
for iSigma = 1:numel(Library.sigmaListPx)
    atSigma = find(Library.sigmaIdx == iSigma);
    cols = unique(double(Library.col(atSigma)));
    rows = unique(double(Library.row(atSigma)));
    keepCols = cols(1:stride:end);
    keepRows = rows(1:stride:end);
    keep = ismember(double(Library.col(atSigma)), keepCols) & ...
        ismember(double(Library.row(atSigma)), keepRows);
    idx = [idx; atSigma(keep)]; %#ok<AGROW>
end
end

function [areaT, areaD, centerT, centerD] = visible_capsule_geometry(ALLCOORDS, RTAB384, nStim, imageSize)
areaT = zeros(nStim, 1);
areaD = zeros(nStim, 1);
centerT = nan(nStim, 2);
centerD = nan(nStim, 2);
W = imageSize(1);
H = imageSize(2);
for iStim = 1:nStim
    [~, masks] = render_stim_with_masks2(ALLCOORDS, RTAB384, iStim, ...
        'ImageSize', imageSize, 'DrawDots', false);
    target = masks.figArm;
    distractor = masks.backArm & ~masks.figArm;
    if RTAB384(iStim, 8) == 2
        assert(isequal(masks.yellowArm, target) && isequal(masks.purple, distractor), ...
            'The cached color masks do not match target/distractor on stimulus %d.', iStim);
    else
        assert(isequal(masks.purple, target) && isequal(masks.yellowArm, distractor), ...
            'The cached color masks do not match target/distractor on stimulus %d.', iStim);
    end
    [rowT, colT] = find(target);
    [rowD, colD] = find(distractor);
    areaT(iStim) = numel(rowT);
    areaD(iStim) = numel(rowD);
    centerT(iStim, :) = [mean(double(colT)) - W/2, H/2 - mean(double(rowT))];
    centerD(iStim, :) = [mean(double(colD)) - W/2, H/2 - mean(double(rowD))];
end
end

function chosen = select_candidates(y, w, Z, T, D, isGaussian, P)
% Remove common intercept/color effects before comparing spatial candidates.
if isGaussian
    minSupport = ceil(P.minGaussianSupportFraction * numel(y));
    supportT = sum(bsxfun(@gt, T, 0.1 * max(T, [], 1)), 1) >= minSupport;
    supportD = sum(bsxfun(@gt, D, 0.1 * max(D, [], 1)), 1) >= minSupport;
else
    supportT = true(1, size(T, 2));
    supportD = true(1, size(D, 2));
end
A = Z' * bsxfun(@times, Z, w);
zr = A \ (Z' * (w .* y));
T = T - Z * (A \ (Z' * bsxfun(@times, T, w)));
D = D - Z * (A \ (Z' * bsxfun(@times, D, w)));
yr = y - Z * zr;
tt = sum(bsxfun(@times, T.^2, w), 1);
dd = sum(bsxfun(@times, D.^2, w), 1);
td = sum(bsxfun(@times, T .* D, w), 1);
ty = (w .* yr)' * T;
dy = (w .* yr)' * D;

improveT = -inf(size(tt));
improveD = -inf(size(dd));
okT = supportT & tt > max(tt) * 1e-12;
okD = supportD & dd > max(dd) * 1e-12;
improveT(okT) = ty(okT).^2 ./ tt(okT);
improveD(okD) = dy(okD).^2 ./ dd(okD);
determinant = tt .* dd - td.^2;
okBoth = okT & okD & determinant > 1e-4 * tt .* dd;
improveBoth = -inf(size(tt));
improveBoth(okBoth) = (dd(okBoth) .* ty(okBoth).^2 + ...
    tt(okBoth) .* dy(okBoth).^2 - 2 * td(okBoth) .* ty(okBoth) .* dy(okBoth)) ...
    ./ determinant(okBoth);
assert(any(isfinite(improveT)) && any(isfinite(improveD)) && ...
    any(isfinite(improveBoth)), 'No estimable spatial candidates.');
[~, chosen(1)] = max(improveT);
[~, chosen(2)] = max(improveD);
[~, chosen(3)] = max(improveBoth);
end

function [Xtrain, Xtest] = design_for_model(Z, T, D, train, test, j, iModel)
Xtrain = Z(train, :);
Xtest = Z(test, :);
if iModel == 1 || iModel == 3
    Xtrain = [Xtrain T(train, j)];
    Xtest = [Xtest T(test, j)];
end
if iModel == 2 || iModel == 3
    Xtrain = [Xtrain D(train, j)];
    Xtest = [Xtest D(test, j)];
end
end

function [prediction, coeff] = weighted_predict(y, w, Xtrain, Xtest)
rootW = sqrt(w);
coeff = bsxfun(@times, Xtrain, rootW) \ (rootW .* y);
prediction = Xtest * coeff;
end

function make_summary_figure(OUT, path)
f = figure('Color', 'w', 'Position', [100 100 1800 760], 'Visible', 'off');
limits = [-0.1 0.5];
nBasis = numel(OUT.modelNames);
for iWindow = 1:2
    name = {'Early', 'Late'};
    R = OUT.(name{iWindow});
    cv = reshape([R.cvR2], nBasis, 3, []);
    for iBasis = 1:nBasis
        subplot(2, 4, (iWindow - 1)*4 + iBasis);
        onlyT = squeeze(cv(iBasis, 1, :));
        onlyD = squeeze(cv(iBasis, 2, :));
        scatter(onlyD, onlyT, 15, [0.25 0.45 0.7], 'filled');
        hold on;
        plot(limits, limits, 'k--');
        xlim(limits);
        ylim(limits);
        axis square;
        xlabel('Distractor-only held-out R^2');
        ylabel('Target-only held-out R^2');
        good = isfinite(onlyT) & isfinite(onlyD);
        outside = good & (onlyT < limits(1) | onlyT > limits(2) | ...
            onlyD < limits(1) | onlyD > limits(2));
        title(sprintf('%s | %s | N=%d (%d outside view)', name{iWindow}, ...
            OUT.modelNames{iBasis}, nnz(good), nnz(outside)));
        grid on;
    end
    subplot(2, 4, (iWindow - 1)*4 + 4);
    gaussianJoint = squeeze(cv(2, 3, :));
    rampJoint = squeeze(cv(3, 3, :));
    scatter(rampJoint, gaussianJoint, 15, [0.2 0.55 0.4], 'filled');
    hold on;
    plot(limits, limits, 'k--');
    xlim(limits);
    ylim(limits);
    axis square;
    xlabel('Ramp joint held-out R^2');
    ylabel('Gaussian joint held-out R^2');
    good = isfinite(gaussianJoint) & isfinite(rampJoint);
    outside = good & (gaussianJoint < limits(1) | gaussianJoint > limits(2) | ...
        rampJoint < limits(1) | rampJoint > limits(2));
    title(sprintf('%s | Center Gaussian vs ramp | N=%d (%d outside view)', ...
        name{iWindow}, nnz(good), nnz(outside)));
    grid on;
end
print(f, path, '-dpng', '-r150');
close(f);
end

function print_summary(OUT)
nBasis = numel(OUT.modelNames);
for iWindow = 1:2
    name = {'Early', 'Late'};
    R = OUT.(name{iWindow});
    cv = reshape([R.cvR2], nBasis, 3, []);
    for iBasis = 1:nBasis
        t = squeeze(cv(iBasis, 1, :));
        d = squeeze(cv(iBasis, 2, :));
        j = squeeze(cv(iBasis, 3, :));
        good = isfinite(t) & isfinite(d) & isfinite(j);
        fprintf('%s %s: N=%d | median R2 T=%.3f D=%.3f joint=%.3f | T>D %d/%d\n', ...
            name{iWindow}, OUT.modelNames{iBasis}, nnz(good), ...
            median(t(good)), median(d(good)), median(j(good)), ...
            nnz(t(good) > d(good)), nnz(good));
    end
    g = squeeze(cv(2, 3, :));
    r = squeeze(cv(3, 3, :));
    good = isfinite(g) & isfinite(r);
    fprintf('%s model comparison: median Gaussian-ramp joint R2 = %.3f | Gaussian better %d/%d\n', ...
        name{iWindow}, median(g(good) - r(good)), nnz(g(good) > r(good)), nnz(good));
end
end
