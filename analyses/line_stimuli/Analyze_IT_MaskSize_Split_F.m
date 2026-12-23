function OUT = Analyze_IT_MaskSize_Split_F()
% Compare visible-area averaging versus overlap mass within Figaro size halves.
cfg = config();
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
C = load(fullfile(cfg.repoRoot, 'results', 'it_spatial_tuning_figaro', ...
    'circular_mask_library_F.mat'));
source = fullfile(cfg.repoRoot, 'results', 'it_capsule_gaussian_mass');
average = load(fullfile(source, 'mean_reproduction', 'full_gaussian_mask_timecourse_F.mat'), 'OUT');
mass = load(fullfile(source, 'full_gaussian_mass_timecourse_F.mat'), 'OUT');
selection = load(fullfile(cfg.repoRoot, 'tmp', 'it_orientation_pooled', ...
    'IT_orientation_CV_pooled_NF.mat'), 'OUT');
sites = selection.OUT.siteIndexGlobal(selection.OUT.monkeyIndex == 2);
[present, rows] = ismember(sites, average.OUT.siteIds);
assert(all(present) && numel(rows) == 159 && isequal(average.OUT.siteIds, mass.OUT.siteIds));
fold = average.OUT.fold;
assert(isequal(fold, mass.OUT.fold) && numel(fold) == 216);
base = [ones(size(fold)) double(C.stimulusTable(:,8) == 2)];
late = load_capsules_struct_exclusion_aware(fullfile(cfg.resultsDir, ...
    'SNR_capsules_F_d12.mat'), 'F', 'cfg', cfg, 'expectedMaxStim', numel(fold));
assert(isequal(double(late.timeWindows(3,:)), [300 500]));

area = [C.areaTarget, C.areaDistractor];
totalArea = sum(area, 2);
[sorted, order] = sort(totalArea);
half = ones(size(fold));
half(order(109:end)) = 2;
assert(sorted(108) < sorted(109));
% In Figaro both individual masks give the same split as the visible union.
assert(all(max(area(half==1,:),[],1) < min(area(half==2,:),[],1)));
for h = 1:2
    in = half == h;
    assert(nnz(in) == 108 && nnz(in & base(:,2)) == 54);
    fprintf('Half %d: total area %d-%d px^2, median %d; median T %.1f, D %.1f\n', ...
        h, min(totalArea(in)), max(totalArea(in)), median(totalArea(in)), median(area(in,:),1));
    [widths,~,iWidth] = unique(C.stimulusTable(in,7));
    disp([widths, accumarray(iWidth,1)]);
end

T = double(C.targetOverlap);
D = double(C.distractorOverlap);
predictors = {{T,D}, {T.*area(:,1)/1e6, D.*area(:,2)/1e6}};
stored = {average.OUT, mass.OUT};
nSites = numel(sites);
nFolds = max(fold);
scores = nan(nSites,3,2,2,2); % site, model, method, size half, training scope
fields = nan(nSites,nFolds,2,2);
for s = 1:nSites
    id = double(sites(s));
    y = reshape(double(late.meanAct(id,:,3)), [], 1);
    y2 = reshape(double(late.meanSqAct(id,:,3)), [], 1);
    if isvector(late.nTrials)
        n = double(late.nTrials(:));
    else
        n = double(late.nTrials(id,:)).';
    end
    v = max(0,y2-y.^2)./max(n-1,1);
    good = isfinite(y) & isfinite(v) & v>0 & n>1;
    assert(nnz(good) == average.OUT.validStimulusCount(rows(s)));
    w = 1./max(v, max(median(v(good))*average.OUT.settings.varianceFloorFraction, 1e-6));
    for m = 1:2
        t = predictors{m}{1};
        d = predictors{m}{2};
        totalError = zeros(4,2,2);
        for k = 1:nFolds
            train = good & fold~=k;
            test = good & fold==k;
            j = stored{m}.bestGaussianByFold(rows(s),k);
            for h = 1:2
                tr = train & half==h;
                te = test & half==h;
                assert(nnz(tr) >= 40 && any(te) && numel(unique(base(tr,2))) == 2);
                totalError(:,h,1) = totalError(:,h,1) + ...
                    model_errors(y,w,base,t(:,j),d(:,j),train,te);
                actual = select_field(y(tr),w(tr),base(tr,:),t(tr,:),d(tr,:));
                fields(s,k,m,h) = actual;
                totalError(:,h,2) = totalError(:,h,2) + ...
                    model_errors(y,w,base,t(:,actual),d(:,actual),tr,te);
            end
        end
        check = sum(totalError(:,:,1),2);
        assert(max(abs(1-check(1:3).'/check(4)-stored{m}.lateR2(rows(s),:))) < 1e-10);
        assert(all(reshape(totalError(4,:,:)>0,[],1)));
        scores(s,:,m,:,:) = reshape(1-totalError(1:3,:,:)./totalError(4,:,:),1,3,1,2,2);
    end
    if mod(s,20)==0 || s==nSites
        fprintf('Size-split fits: %d/%d sites\n', s, nSites);
    end
end
assert(all(isfinite(scores(:))));

stream = RandStream('mt19937ar', 'Seed', 210926);
ix = randi(stream,nSites,[nSites,5000]);
fprintf('\nT-D in percentage points, paired site bootstrap:\n');
% Store site-level scores and bootstrap-ready paired differences.
delta = reshape(scores(:,1,:,:,:)-scores(:,2,:,:,:), nSites,2,2,2);
for fit = 1:2
    fprintf('Training scope %d (1=all sizes, 2=within half)\n',fit);
    for h = 1:2
        values = squeeze(delta(:,:,h,fit));
        draw = [median(reshape(values(ix,1),size(ix)),1); ...
            median(reshape(values(ix,2),size(ix)),1)];
        print_bootstrap(sprintf('Half %d, mask average',h),median(values(:,1)),draw(1,:));
        print_bootstrap(sprintf('Half %d, overlap mass',h),median(values(:,2)),draw(2,:));
        print_bootstrap(sprintf('Half %d, mass minus average',h), ...
            median(values(:,2))-median(values(:,1)),draw(2,:)-draw(1,:));
    end
    for m = 1:2
        small = delta(:,m,1,fit);
        large = delta(:,m,2,fit);
        print_bootstrap(sprintf('Method %d, large minus small',m),median(large)-median(small), ...
            median(large(ix),1)-median(small(ix),1));
    end
end
OUT = struct('sites',sites,'fold',fold,'half',half,'maskAreas',area, ...
    'stimulusWidthPx',C.stimulusTable(:,7),'scores',scores,'targetMinusDistractor',delta, ...
    'sizeSpecificFields',fields, ...
    'methodNames',{{'maskAverage','overlapMass'}}, ...
    'modelNames',{{'targetOnly','distractorOnly','joint'}}, ...
    'fitScopes',{{'trainOnAllSizes','trainWithinHalf'}});
outDir = fullfile(cfg.repoRoot,'results','it_figaro_mask_size_split');
if ~isfolder(outDir)
    mkdir(outDir);
end
save(fullfile(outDir,'figaro_it_mask_size_split.mat'),'OUT','-v7.3');
end

function e = model_errors(y,w,z,t,d,train,test)
X = {[z,t], [z,d], [z,t,d], z};
rootW = sqrt(w(train));
e = zeros(4,1);
for m = 1:4
    A = X{m}(train,:).*rootW;
    b = y(train).*rootW;
    beta = A\b;
    e(m) = sum(w(test).*(y(test)-X{m}(test,:)*beta).^2);
end
end

function j = select_field(y,w,Z,T,D)
% Same weighted joint selection and candidate support criteria as the full fit.
minSupport = ceil(0.05*numel(y));
support = sum(T>0.1*max(T,[],1),1)>=minSupport & ...
    sum(D>0.1*max(D,[],1),1)>=minSupport;
P = (Z.'*(Z.*w))\(Z.'.*w.');
t = T-Z*(P*T);
d = D-Z*(P*D);
r = y-Z*(P*y);
tt = sum(w.*t.^2,1);
dd = sum(w.*d.^2,1);
td = sum(w.*t.*d,1);
ty = (w.*r).'*t;
dy = (w.*r).'*d;
determinant = tt.*dd-td.^2;
good = support & tt>max(tt)*1e-12 & dd>max(dd)*1e-12 & determinant>1e-4*tt.*dd;
assert(any(good));
gain = -inf(size(tt));
gain(good) = (dd(good).*ty(good).^2+tt(good).*dy(good).^2-2*td(good).*ty(good).*dy(good)) ...
    ./ determinant(good);
[~,j] = max(gain);
end

function print_bootstrap(label, point, draw)
ci = prctile(draw,[2.5 97.5]);
fprintf('%-32s %+.2f [%.2f, %.2f]\n', label, 100*point, 100*ci);
end
