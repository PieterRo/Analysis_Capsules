function OUT = Analyze_IT_Gaussian_ColorGain_F()
% Compare held-out target and distractor predictions with color-specific gains.
% Select one Gaussian in each late training fold using color, not T/D role.
cfg = config();
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
cachePath = fullfile(cfg.repoRoot, 'results', 'it_spatial_tuning_figaro', ...
    'circular_mask_library_F.mat');
C = load(cachePath, 'Library', 'targetOverlap', 'distractorOverlap', ...
    'areaTarget', 'areaDistractor', 'stimulusTable');
M = load(fullfile(cfg.repoRoot, 'results', 'it_capsule_gaussian_mass', ...
    'full_gaussian_mass_timecourse_F.mat'), 'OUT');
S = load(fullfile(cfg.repoRoot, 'tmp', 'it_orientation_pooled', ...
    'IT_orientation_CV_pooled_NF.mat'), 'OUT');
sites = S.OUT.siteIndexGlobal(S.OUT.monkeyIndex == 2);
assert(numel(sites) == 159 && all(ismember(sites, M.OUT.siteIds)));
fold = M.OUT.fold;
nFolds = max(fold);
nStim = numel(fold);
nTimes = numel(M.OUT.timeMs);
assert(nStim == 216 && nFolds == 5 && nTimes == 70);
late = load_capsules_struct_exclusion_aware(fullfile(cfg.resultsDir, ...
    'SNR_capsules_F_d12.mat'), 'F', 'cfg', cfg, 'expectedMaxStim', nStim);
response = load_capsules_struct_exclusion_aware(fullfile(cfg.resultsDir, ...
    'Resp_capsules_F_d12.mat'), 'F', 'cfg', cfg, 'expectedMaxStim', nStim);
assert(isequal(double(late.timeWindows(3,:)), [300 500]));
assert(isequal(mean(double(response.timeWindows),2), M.OUT.timeMs));
assert(isequaln(late.nTrials, response.nTrials));
assert(all(ismember(C.stimulusTable(:,8), [1 2])));
assert(size(C.targetOverlap,1) == nStim && ...
    isequal(size(C.targetOverlap), size(C.distractorOverlap)));

% Recover unit-integral Gaussian mass from the existing geometry cache.
T = double(C.targetOverlap) .* (C.areaTarget / 1e6);
D = double(C.distractorOverlap) .* (C.areaDistractor / 1e6);
assert(min([min(T(:)), min(D(:))]) >= 0 && max([max(T(:)), max(D(:))]) <= 1 + 1e-4);
targetYellow = C.stimulusTable(:,8) == 2;
yellow = D;
purple = T;
yellow(targetYellow,:) = T(targetYellow,:);
purple(targetYellow,:) = D(targetYellow,:);
clear M S;

nSites = numel(sites);
best = nan(nSites, nFolds);
gains = nan(nSites, nFolds, 2, 3);
lateR2 = nan(nSites, 3);
timeR2 = nan(nSites, nTimes, 3);
for s = 1:nSites
    id = double(sites(s));
    if isvector(late.nTrials)
        n = double(late.nTrials(:));
    else
        n = double(late.nTrials(id,:)).';
    end
    [yL, wL] = responses_and_weights(late, id, n, 3);
    [yTime, wTime] = responses_and_weights(response, id, n, 1:nTimes);
    lateError = zeros(1,4);
    timeError = zeros(nTimes,4);
    for k = 1:nFolds
        train = isfinite(wL) & fold ~= k;
        test = isfinite(wL) & fold == k;
        assert(nnz(train) >= 40 && any(test));
        j = select_gaussian(yL(train), wL(train), yellow(train,:), purple(train,:));
        best(s,k) = j;

        % Each reduced model contributes only its capsule, gated by its color.
        intercept = ones(nStim,1);
        X = {[intercept, T(:,j).*targetYellow, T(:,j).*~targetYellow], ...
            [intercept, D(:,j).*~targetYellow, D(:,j).*targetYellow], ...
            [intercept, yellow(:,j), purple(:,j)]};
        assert(isequal(X{1}(:,2:3) + X{2}(:,2:3), X{3}(:,2:3)));
        [errors, beta] = score_models(X, yL, wL, train, test);
        gains(s,k,:,:) = beta;
        lateError = lateError + errors;
        for t = 1:nTimes
            w = wTime(:,t);
            train = isfinite(w) & fold ~= k;
            test = isfinite(w) & fold == k;
            assert(nnz(train) >= 40 && any(test));
            timeError(t,:) = timeError(t,:) + score_models(X, yTime(:,t), w, train, test);
        end
    end
    assert(lateError(4) > 0 && all(timeError(:,4) > 0));
    lateR2(s,:) = 1 - lateError(1:3)/lateError(4);
    timeR2(s,:,:) = 1 - timeError(:,1:3)./timeError(:,4);
    if mod(s,20) == 0 || s == nSites
        fprintf('Figaro color gains: %d/%d sites\n', s, nSites);
    end
end
assert(all(isfinite(lateR2(:))) && all(isfinite(timeR2(:))));
OUT = struct('sites', sites, 'fold', fold, 'timeMs', mean(double(response.timeWindows),2), ...
    'modelNames', {{'targetOnly','distractorOnly','jointSharedColor'}}, ...
    'gainNames', {{'yellow','purple'}}, 'bestGaussianByFold', best, ...
    'lateGains', gains, 'lateR2', lateR2, 'timeR2', timeR2, 'library', C.Library);
outDir = fullfile(cfg.repoRoot, 'results', 'it_figaro_gaussian_color_gains');
if ~isfolder(outDir)
    mkdir(outDir);
end
save(fullfile(outDir, 'figaro_gaussian_color_gains.mat'), 'OUT', '-v7.3');
end

function [y,w] = responses_and_weights(data, id, n, window)
y = reshape(double(data.meanAct(id,:,window)), numel(n), []);
ySquared = reshape(double(data.meanSqAct(id,:,window)), numel(n), []);
v = max(0, ySquared-y.^2) ./ max(n-1,1);
w = nan(size(v));
for t = 1:size(y,2)
    use = isfinite(y(:,t)) & isfinite(v(:,t)) & v(:,t)>0 & n>1;
    floorValue = max(1e-6, median(v(use,t))*1e-3);
    w(use,t) = 1 ./ max(v(use,t),floorValue);
end
end

function j = select_gaussian(y, w, Y, P)
% Compare joint weighted fits after removing the shared intercept.
minSupport = ceil(0.05*numel(y));
support = sum(Y > 0.1*max(Y,[],1),1) >= minSupport & ...
    sum(P > 0.1*max(P,[],1),1) >= minSupport;
w = w/sum(w);
Y = Y - w.'*Y;
P = P - w.'*P;
y = y - w.'*y;
yy = sum(w.*Y.^2,1);
pp = sum(w.*P.^2,1);
yp = sum(w.*Y.*P,1);
cross = [(w.*y).'*Y; (w.*y).'*P];
determinant = yy.*pp - yp.^2;
good = support & yy > max(yy)*1e-12 & pp > max(pp)*1e-12 & ...
    determinant > 1e-4*yy.*pp;
assert(any(good));
gain = -inf(size(yy));
u = cross(1,good);
v = cross(2,good);
gain(good) = (pp(good).*u.^2 + yy(good).*v.^2 - 2*yp(good).*u.*v) ./ determinant(good);
[~,j] = max(gain);
end

function [errors,gains] = score_models(X, y, w, tr, te)
z = sqrt(w(tr));
errors = zeros(1,4);
gains = nan(2,3);
for m = 1:3
    A = X{m}(tr,:).*z;
    b = y(tr).*z;
    if rank(A) < size(A,2)
        beta = lsqminnorm(A,b);
    else
        beta = A\b;
    end
    gains(:,m) = beta(2:3);
    errors(m) = sum(w(te).*(y(te)-X{m}(te,:)*beta).^2);
end
baseline = sum(w(tr).*y(tr))/sum(w(tr));
errors(4) = sum(w(te).*(y(te)-baseline).^2);
end
