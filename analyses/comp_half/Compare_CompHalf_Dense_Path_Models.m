function OUT = Compare_CompHalf_Dense_Path_Models(varargin)
% Compare matched dense growth-cone and pixel-path timing predictions.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'NFolds',5);
addParameter(p,'BootstrapIterations',1000);
addParameter(p,'RandomSeed',260927);
parse(p,varargin{:});
opt = p.Results;
inputDir = fullfile(char(opt.InputRoot),'metadata');
sourceFile = fullfile(inputDir, ...
    'comp_half_decoder_site_quartet_traces_dense_scale_invariant.mat');
A = load(sourceFile,'OUT'); source = A.OUT;
timeMs = double(source.timeMs(:).');
fitBins = timeMs>=80 & timeMs<=450;
baselineBins = timeMs>=-150 & timeMs<0;
lateBins = timeMs>=300 & timeMs<500;
nQ = numel(source.eligibleQuartets);
assert(nQ==145 && opt.NFolds>=3 && ...
    opt.BootstrapIterations>=100 && ...
    nnz(fitBins)>=30 && nnz(baselineBins)>=5);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
order = randperm(nQ);
fold = zeros(nQ,1);
fold(order) = mod(0:nQ-1,opt.NFolds)+1;
areas = ["V1";"V4";"IT"];
rows = cell(3,1);
result = cell(3,1);
for a = 1:3
    R = source.area{a};
    assert(R.area==areas(a) && ...
        all(isfinite(R.growthCone)) && ...
        all(isfinite(R.pixelPathPx)));
    qRow = double(R.quartetRow(:));
    siteRow = double(R.siteRow(:));
    nObs = numel(qRow);
    nSites = max(siteRow);
    S = sparse(qRow,1:nObs,1,nQ,nObs);
    Y = double(R.trace);
    Y = Y-mean(Y(:,baselineBins),2);
    target = S*Y(:,fitBins);
    activeQ = full(sum(S,2)>0);
    nActive = nnz(activeQ);
    assert(nActive>=opt.NFolds && all(isfinite(target(:))), ...
        'Too few quartets have decoder contributions.');
    errorGrowth = nan(nQ,1);
    errorPixel = nan(nQ,1);
    errorNull = nan(nQ,1);
    fits = cell(opt.NFolds,3);
    for f = 1:opt.NFolds
        trainQ = activeQ & fold~=f;
        testQ = activeQ & fold==f;
        assert(any(testQ),'A fold lacks scored quartets.');
        trainObs = trainQ(qRow);
        lateAmplitude = mean(Y(:,lateBins),2);
        amplitudeSum = accumarray(siteRow(trainObs), ...
            lateAmplitude(trainObs),[nSites 1],@sum,0);
        amplitudeCount = accumarray(siteRow(trainObs), ...
            1,[nSites 1],@sum,0);
        amplitude = amplitudeSum./max(amplitudeCount,1);
        ampObs = amplitude(siteRow);
        predictors = {double(R.growthCone(:)), ...
            double(R.pixelPathPx(:)),zeros(nObs,1)};
        for model = 1:3
            x = predictors{model};
            if model<3
                center = mean(x(trainObs));
                scale = std(x(trainObs));
                assert(isfinite(scale) && scale>0);
                x = (x-center)/scale;
            else
                center = 0;
                scale = 1;
            end
            useDistance = model<3;
            objective = @(theta) modelLoss(theta,x,ampObs,S, ...
                target,trainQ,timeMs(fitBins),useDistance);
            if useDistance
                start = [210 25 log(55)];
            else
                start = [210 log(55)];
            end
            settings = optimset('Display','off', ...
                'MaxFunEvals',1200,'MaxIter',1200, ...
                'TolX',1e-4,'TolFun',1e-6);
            [theta,loss,exitflag] = fminsearch( ...
                objective,start,settings);
            assert(exitflag>0 && isfinite(loss), ...
                '%s model %d fold %d did not converge.', ...
                R.area,model,f);
            [~,predicted,gain] = modelLoss(theta,x,ampObs,S, ...
                target,trainQ,timeMs(fitBins),useDistance);
            foldError = mean((predicted(testQ,:)- ...
                target(testQ,:)).^2,2);
            if model==1
                errorGrowth(testQ) = foldError;
            elseif model==2
                errorPixel(testQ) = foldError;
            else
                errorNull(testQ) = foldError;
            end
            fits{f,model} = struct('theta',theta, ...
                'distanceCenter',center,'distanceScale',scale, ...
                'gain',gain,'trainLoss',loss);
        end
    end
    assert(all(isfinite(errorGrowth(activeQ))) && ...
        all(isfinite(errorPixel(activeQ))) && ...
        all(isfinite(errorNull(activeQ))));
    growthRMSE = sqrt(mean(errorGrowth(activeQ)));
    pixelRMSE = sqrt(mean(errorPixel(activeQ)));
    nullRMSE = sqrt(mean(errorNull(activeQ)));
    improvement = 100*(1-mean(errorGrowth(activeQ))/ ...
        mean(errorPixel(activeQ)));
    boot = nan(opt.BootstrapIterations,1);
    activeIndex = find(activeQ);
    for b = 1:opt.BootstrapIterations
        draw = activeIndex(randi(nActive,nActive,1));
        boot(b) = 100*(1-mean(errorGrowth(draw))/ ...
            mean(errorPixel(draw)));
    end
    interval = prctile(boot,[2.5 97.5]);
    rows{a} = table(R.area,nActive,nObs,growthRMSE,pixelRMSE, ...
        nullRMSE,improvement,interval(1),interval(2), ...
        corr(R.growthCone,R.pixelPathPx,'type','Spearman'), ...
        'VariableNames',{'area','nQuartets','nSiteQuartets', ...
        'growthRMSE','pixelRMSE','noDistanceRMSE', ...
        'growthImprovementPct','improvementCILow', ...
        'improvementCIHigh','distanceSpearman'});
    result{a} = struct('area',R.area,'fold',fold, ...
        'errorGrowth',errorGrowth,'errorPixel',errorPixel, ...
        'errorNull',errorNull,'fits',{fits}, ...
        'bootstrapImprovementPct',boot);
    fprintf(['%s: growth %.4f, pixel %.4f, null %.4f; ' ...
        'growth improvement %.2f%% [%.2f, %.2f]\n'], ...
        R.area,growthRMSE,pixelRMSE,nullRMSE, ...
        improvement,interval(1),interval(2));
end
summary = vertcat(rows{:});
figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
h = figure('Color','w','Visible','off', ...
    'Position',[70 70 1350 800]);
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
ax = nexttile(layout,1);
hold(ax,'on');
for a = 1:3
    plot(ax,[summary.pixelRMSE(a) summary.growthRMSE(a)], ...
        [a a],'Color',[0.70 0.72 0.74],'LineWidth',2);
    plot(ax,summary.pixelRMSE(a),a,'o', ...
        'Color',[0.10 0.46 0.74], ...
        'MarkerFaceColor',[0.10 0.46 0.74], ...
        'MarkerSize',8);
    plot(ax,summary.growthRMSE(a),a,'o', ...
        'Color',[0.84 0.32 0.12], ...
        'MarkerFaceColor',[0.84 0.32 0.12], ...
        'MarkerSize',8);
end
set(ax,'YTick',1:3,'YTickLabel',cellstr(areas), ...
    'YDir','reverse');
ylim(ax,[0.5 3.5]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Held-out quartet RMSE (decoder score)');
title(ax,'Matched time-course prediction');
p1 = plot(ax,NaN,NaN,'o','Color',[0.10 0.46 0.74], ...
    'MarkerFaceColor',[0.10 0.46 0.74]);
p2 = plot(ax,NaN,NaN,'o','Color',[0.84 0.32 0.12], ...
    'MarkerFaceColor',[0.84 0.32 0.12]);
legend(ax,[p1 p2],{'Pixel path','Growth cone'}, ...
    'Location','best');
ax = nexttile(layout,2);
hold(ax,'on');
xline(ax,0,':','Color',[0.4 0.4 0.4]);
for a = 1:3
    interval = [summary.improvementCILow(a) ...
        summary.improvementCIHigh(a)];
    plot(ax,interval,[a a],'-','Color',[0.20 0.25 0.29], ...
        'LineWidth',2);
    plot(ax,summary.growthImprovementPct(a),a,'o', ...
        'Color',[0.20 0.25 0.29], ...
        'MarkerFaceColor',[0.20 0.25 0.29], ...
        'MarkerSize',8);
end
set(ax,'YTick',1:3,'YTickLabel',cellstr(areas), ...
    'YDir','reverse');
ylim(ax,[0.5 3.5]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Growth-cone reduction in mean squared error vs pixel path (%)');
title(ax,'Paired quartet-bootstrap 95% intervals');
title(layout,['CompHalf four animals | fixed decoder | ' ...
    'matched dense paths | 5-fold quartet holdout'], ...
    'FontWeight','bold');
stem = 'comp_half_dense_growth_vs_pixel_decoder_timing_scale_invariant';
OUT = struct('summary',summary,'result',{result}, ...
    'fold',fold,'options',opt, ...
    'sourceTraceFile',sourceFile, ...
    'description',['Five-fold quartet-held-out comparison of ' ...
    'decoder-score time courses from 80 to 450 ms. Site late ' ...
    'amplitudes are learned from training quartets only; both ' ...
    'distance models have one latency slope and shared sigmoid ' ...
    'width. The fixed decoder itself was trained in-sample.'], ...
    'pngFile',fullfile(figureDir,[stem '.png']), ...
    'resultFile',fullfile(metadataDir,[stem '.mat']), ...
    'summaryFile',fullfile(metadataDir,[stem '.csv']));
print(h,OUT.pngFile,'-dpng','-r180');
close(h);
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end

function [loss,predicted,gain] = modelLoss(theta,x,amplitude,S, ...
        target,trainQ,t,useDistance)
if useDistance
    latency = theta(1)+theta(2)*x;
    logWidth = theta(3);
    slope = theta(2);
else
    latency = repmat(theta(1),numel(x),1);
    logWidth = theta(2);
    slope = 0;
end
width = exp(logWidth);
if theta(1)<0 || theta(1)>500 || abs(slope)>200 || ...
        width<8 || width>220
    loss = 1e8+sum(theta.^2);
    predicted = [];
    gain = NaN;
    return;
end
rise = 1./(1+exp(-(t(:).'-latency)/width));
predicted = S*(amplitude.*rise);
fit = predicted(trainQ,:);
observed = target(trainQ,:);
gain = max(0,sum(fit(:).*observed(:))/ ...
    max(sum(fit(:).^2),eps));
predicted = gain*predicted;
residual = predicted(trainQ,:)-observed;
loss = mean(residual(:).^2);
end
