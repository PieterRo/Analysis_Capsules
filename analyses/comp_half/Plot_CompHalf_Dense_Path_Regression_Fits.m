function OUT = Plot_CompHalf_Dense_Path_Regression_Fits(varargin)
% Show the physical-unit latency slopes from the saved path-model fits.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
parse(p,varargin{:});
opt = p.Results;
inputDir = fullfile(char(opt.InputRoot),'metadata');
A = load(fullfile(inputDir, ...
    'comp_half_dense_growth_vs_pixel_decoder_timing_scale_invariant.mat'), ...
    'OUT'); comparison = A.OUT;
B = load(fullfile(inputDir, ...
    'comp_half_decoder_site_quartet_traces_dense_scale_invariant.mat'), ...
    'OUT'); traces = B.OUT;
assert(numel(comparison.result)==3 && numel(traces.area)==3);

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
variables = {'growthCone','pixelPathPx'};
names = {'Growth-cone distance','Within-object pixel-path distance'};
units = {'ms/cone','ms/display pixel'};
fileNames = {'growth_cone','pixel_path'};
colors = [0.83 0.31 0.12;0.11 0.46 0.72];
rows = cell(6,1);
figureFiles = cell(2,1);
for model = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[60 60 1050 1230]);
    layout = tiledlayout(h,3,1,'Padding','compact', ...
        'TileSpacing','compact');
    for a = 1:3
        R = comparison.result{a};
        D = traces.area{a};
        assert(R.area==D.area);
        x = double(D.(variables{model})(:));
        limits = prctile(x,[2.5 97.5]);
        gridX = linspace(limits(1),limits(2),100);
        nFold = size(R.fits,1);
        slopes = nan(nFold,1);
        intercepts = nan(nFold,1);
        ax = nexttile(layout,a);
        hold(ax,'on');
        for f = 1:nFold
            F = R.fits{f,model};
            slopes(f) = F.theta(2)/F.distanceScale;
            intercepts(f) = F.theta(1)- ...
                slopes(f)*F.distanceCenter;
            plot(ax,gridX,intercepts(f)+slopes(f)*gridX, ...
                'Color',0.6*colors(model,:)+0.4*[1 1 1], ...
                'LineWidth',1.25,'HandleVisibility','off');
        end
        medianSlope = median(slopes);
        medianIntercept = median(intercepts);
        plot(ax,gridX,medianIntercept+medianSlope*gridX, ...
            'Color',colors(model,:),'LineWidth',3);
        nullT50 = nan(nFold,1);
        for f = 1:nFold
            nullT50(f) = R.fits{f,3}.theta(1);
        end
        yline(ax,median(nullT50),':','Color',[0.38 0.38 0.38], ...
            'LineWidth',1.25);
        xlim(ax,limits);
        ylim(ax,[0 500]);
        grid(ax,'on'); box(ax,'off');
        ylabel(ax,'Model-fitted t_{50} (ms)');
        title(ax,sprintf('%s | median slope %+.3g %s (fold range %+.3g to %+.3g)', ...
            R.area,medianSlope,units{model},min(slopes),max(slopes)), ...
            'FontWeight','bold');
        if a==3
            xlabel(ax,sprintf('%s (%s)',names{model}, ...
                ternary(model==1,'cones','display pixels')));
        end
        rows{2*(a-1)+model} = table(R.area,string(fileNames{model}), ...
            medianSlope,min(slopes),max(slopes), ...
            limits(1),limits(2), ...
            'VariableNames',{'area','model','medianSlope', ...
            'minFoldSlope','maxFoldSlope','xLimitLow','xLimitHigh'});
    end
    title(layout,sprintf(['CompHalf four animals | %s | ' ...
        'five quartet-training folds'],names{model}), ...
        'FontWeight','bold');
    stem = ['comp_half_dense_path_regression_' fileNames{model}];
    figureFiles{model} = fullfile(figureDir,[stem '.png']);
    print(h,figureFiles{model},'-dpng','-r180');
    close(h);
end
summary = vertcat(rows{:});
summaryFile = fullfile(metadataDir, ...
    'comp_half_dense_path_regression_slopes.csv');
writetable(summary,summaryFile);
OUT = struct('summary',summary,'figureFiles',{figureFiles}, ...
    'summaryFile',summaryFile, ...
    'sourceComparisonFile',comparison.resultFile, ...
    'description',['Each line shows fitted sigmoid midpoint t50 ' ...
    'versus path distance for one quartet-training fold; thick ' ...
    'line uses median fold slope and intercept. Dashed horizontal ' ...
    'line is the median no-distance fit. Slopes are converted from ' ...
    'standardized predictors to physical units. No empirical ' ...
    'binned latency points are implied.']);
disp(summary);
end

function result = ternary(condition,yes,no)
if condition; result = yes; else; result = no; end
end
