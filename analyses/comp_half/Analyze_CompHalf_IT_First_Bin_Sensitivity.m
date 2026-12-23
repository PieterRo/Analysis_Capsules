function OUT = Analyze_CompHalf_IT_First_Bin_Sensitivity(varargin)
% Compare pooled IT timing slopes with and without the first distance bin.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
parse(p,varargin{:});
outputRoot = char(p.Results.OutputRoot);
metadataDir = fullfile(outputRoot,'metadata');
figureDir = fullfile(outputRoot,'figures');
sourceFile = fullfile(metadataDir, ...
    'comp_half_growth_cone_attention_timing_pooled.mat');
assert(isfile(sourceFile),'Missing pooled CompHalf timing results.');
A = load(sourceFile,'OUT');
source = A.OUT;
pools = ["intact pair";"all four"];
results = cell(2,1);
summaryRows = cell(2,1);
for poolIndex = 1:2
    r = source.result{3,poolIndex+4};
    assert(r.area=="IT" && r.pool==pools(poolIndex) && ...
        height(r.groupTable)==6 && ...
        isequal(size(r.bootstrapT50),[300 6]) && ...
        all(r.groupTable.timingIdentifiable), ...
        'Pooled IT fit structure differs from the six-bin analysis.');
    x = r.groupTable.growthMedian;
    y = r.groupTable.t50;
    nBoot = size(r.bootstrapT50,1);
    omittedGroup = (0:1).';
    slope = nan(2,1);
    intercept = nan(2,1);
    regressionR2 = nan(2,1);
    regressionPValue = nan(2,1);
    slopeCILow = nan(2,1);
    slopeCIHigh = nan(2,1);
    nValidBootstrap = zeros(2,1);
    for j = 1:2
        mask = r.selectedMask;
        if omittedGroup(j)>0
            mask(omittedGroup(j)) = false;
        end
        fit = slopeFit(x,y,mask);
        slope(j) = fit.slope;
        intercept(j) = fit.intercept;
        regressionR2(j) = fit.r2;
        regressionPValue(j) = fit.pValue;
        bootSlope = nan(nBoot,1);
        for b = 1:nBoot
            available = mask(:).' & isfinite(r.bootstrapT50(b,:));
            if nnz(available)>=2
                bootFit = slopeFit(x,r.bootstrapT50(b,:).', ...
                    available(:));
                bootSlope(b) = bootFit.slope;
            end
        end
        finiteBoot = bootSlope(isfinite(bootSlope));
        nValidBootstrap(j) = numel(finiteBoot);
        if ~isempty(finiteBoot)
            bounds = prctile(finiteBoot,[2.5 97.5]);
            slopeCILow(j) = bounds(1);
            slopeCIHigh(j) = bounds(2);
        end
    end
    assert(abs(slope(1)-r.slopeSelected)<1e-8 && ...
        abs(regressionPValue(1)-r.regressionPValue)<1e-8 && ...
        abs(slopeCILow(1)-r.slopeCILow)<1e-8 && ...
        abs(slopeCIHigh(1)-r.slopeCIHigh)<1e-8, ...
        'The unmodified fit does not reproduce the saved result.');
    rows = table(repmat(pools(poolIndex),2,1),omittedGroup, ...
        slope,slopeCILow,slopeCIHigh,regressionR2, ...
        regressionPValue,nValidBootstrap, ...
        'VariableNames',{'pool','omittedGroup','slope', ...
        'slopeCILow','slopeCIHigh','regressionR2', ...
        'regressionPValue','nValidBootstrap'});
    summaryRows{poolIndex} = rows;
    results{poolIndex} = struct('source',r,'summary',rows, ...
        'intercept',intercept);
end
summary = vertcat(summaryRows{:});

if ~isfolder(figureDir); mkdir(figureDir); end
h = figure('Color','w','Visible','off', ...
    'Position',[50 50 1750 750]);
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
topAxes = gobjects(2,1);
for poolIndex = 1:2
    item = results{poolIndex};
    topAxes(poolIndex) = nexttile(layout,poolIndex);
    plotTiming(topAxes(poolIndex),item);
    t = item.summary;
    title(topAxes(poolIndex),{sprintf('IT | %s',pools(poolIndex)), ...
        sprintf(['All bins: %.1f [%.1f, %.1f]; ' ...
        'omit bin 1: %.1f [%.1f, %.1f] ms/cone'], ...
        t.slope(1),t.slopeCILow(1),t.slopeCIHigh(1), ...
        t.slope(2),t.slopeCILow(2),t.slopeCIHigh(2))}, ...
        'FontWeight','bold');
end
allTiming = [];
for poolIndex = 1:2
    g = results{poolIndex}.source.groupTable;
    allTiming = [allTiming;g.t50CILow;g.t50CIHigh]; %#ok<AGROW>
end
allTiming = allTiming(isfinite(allTiming));
for poolIndex = 1:2
    ylim(topAxes(poolIndex), ...
        [floor(min(allTiming)/50)*50-50, ...
        ceil(max(allTiming)/50)*50+50]);
end
title(layout,['CompHalf IT growth-cone timing | ' ...
    'original fit versus omission of distance bin 1'], ...
    'FontWeight','bold');
stem = 'comp_half_IT_growth_cone_first_bin_sensitivity';
OUT = struct();
OUT.results = results;
OUT.summary = summary;
OUT.sourceFile = sourceFile;
OUT.description = ['Sensitivity analysis on the saved pooled IT ' ...
    'six-bin timing fits. Group t50 estimates are unchanged; only ' ...
    'the regression and site-bootstrap slope are recomputed after ' ...
    'omitting distance bin 1. The original fit is retained.'];
OUT.pngFile = fullfile(figureDir,[stem '.png']);
OUT.resultFile = fullfile(metadataDir,[stem '.mat']);
OUT.summaryFile = fullfile(metadataDir,[stem '_summary.csv']);
print(h,OUT.pngFile,'-dpng','-r200');
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT','-v7.3');
close(h);
disp(summary);
end

function result = slopeFit(x,y,mask)
x = double(x(mask));
y = double(y(mask));
result = struct('slope',NaN,'intercept',NaN, ...
    'r2',NaN,'pValue',NaN);
if numel(x)<2; return; end
X = [ones(numel(x),1) x(:)];
beta = X\y(:);
residual = y(:)-X*beta;
result.intercept = beta(1);
result.slope = beta(2);
ssTotal = sum((y(:)-mean(y)).^2);
if ssTotal>0
    result.r2 = 1-sum(residual.^2)/ssTotal;
end
df = numel(x)-2;
if df>0
    covariance = (sum(residual.^2)/df)*inv(X.'*X); %#ok<MINV>
    se = sqrt(max(covariance(2,2),0));
    if se>0
        statistic = result.slope/se;
        result.pValue = betainc(df/(df+statistic.^2),df/2,0.5);
    elseif result.slope==0
        result.pValue = 1;
    end
end
end

function plotTiming(ax,item)
r = item.source;
g = r.groupTable;
hold(ax,'on');
for k = 1:height(g)
    color = [0.25 0.65 0.48];
    face = color;
    if k==1; face = 'w'; end
    hPoint = errorbar(ax,g.growthMedian(k),g.t50(k), ...
        g.t50(k)-g.t50CILow(k), ...
        g.t50CIHigh(k)-g.t50(k),'o', ...
        'Color',[0.25 0.25 0.25], ...
        'MarkerFaceColor',face,'MarkerSize',8,'CapSize',0);
end
x = g.growthMedian;
xx = linspace(min(x),max(x),100);
hOriginal = plot(ax,xx,item.intercept(1)+item.summary.slope(1)*xx, ...
    '--','Color',[0.35 0.35 0.35],'LineWidth',1.5);
xx = linspace(min(x(2:end)),max(x(2:end)),100);
hOmitted = plot(ax,xx,item.intercept(2)+item.summary.slope(2)*xx, ...
    '-','Color',[0.84 0.20 0.16],'LineWidth',2);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Predicted cue-to-RF distance (growth cones)');
ylabel(ax,'Attention timing t50 (ms)');
legend(ax,[hPoint hOriginal hOmitted], ...
    {'Distance bins','All six','Omit bin 1'}, ...
    'Location','best');
end
