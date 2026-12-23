function OUT = Compare_CompHalf_Intact_SixBin_Path_Timing(varargin)
% Compare six pooled RF-distance groups using one fixed intact decoder.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','rf'));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'BootstrapIterations',300);
addParameter(p,'RandomSeed',260927);
parse(p,varargin{:});
opt = p.Results;
sourceFile = fullfile(char(opt.InputRoot),'metadata', ...
    ['comp_half_decoder_site_quartet_traces_dense_' ...
    'scale_invariant_intact.mat']);
A = load(sourceFile,'OUT'); source = A.OUT;
assert(strcmp(source.quartetSubset,'intact') && ...
    numel(source.eligibleQuartets)==78 && ...
    opt.BootstrapIterations>=0);
t = double(source.timeMs(:).');
baseline = t>=-150 & t<0;
assert(numel(t)==70 && nnz(baseline)>=5);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
draws = randi(78,78,opt.BootstrapIterations);
distanceFields = {'growthCone','pixelPathPx'};
distanceLabels = {'Growth-cone distance','Pixel-path distance'};
distanceUnits = {'cones','display pixels'};
slopeUnits = {'cone','display pixel'};
modelNames = {'growth_cone','pixel_path'};
rows = cell(6,1);
results = cell(3,2);
for a = 1:3
    R = source.area{a};
    nObs = numel(R.quartetRow);
    assert(nObs>=6 && size(R.trace,1)==nObs);
    selected = 1:6;
    if a==3; selected = 2:6; end
    for model = 1:2
        xObs = double(R.(distanceFields{model})(:));
        assert(all(isfinite(xObs)));
        [~,order] = sortrows([xObs (1:nObs).'],[1 2]);
        group = zeros(nObs,1,'uint8');
        group(order) = uint8(floor((0:nObs-1)*6/nObs)+1);
        groupCounts = accumarray(double(group),1,[6 1]);
        xMedian = accumarray(double(group),xObs,[6 1],@median);
        assert(all(diff(xMedian)>0));
        qGroup = nan(78,6,numel(t));
        quartetCounts = zeros(6,1);
        for g = 1:6
            keep = group==g;
            index = find(keep);
            S = sparse(double(R.quartetRow(keep)),index,1, ...
                78,nObs);
            counts = full(sum(S,2));
            score = S*double(R.trace);
            score(counts==0,:) = NaN;
            qGroup(:,g,:) = reshape(score,78,1,numel(t));
            quartetCounts(g) = nnz(counts);
        end
        groupMean = reshape(mean(qGroup,1,'omitnan'),6,numel(t));
        groupMean = groupMean-mean(groupMean(:,baseline),2);
        fit = fitGroups(groupMean(selected,:),t,xMedian(selected));
        assert(fit.exitflag>0 && ...
            all(isfinite(fit.summary.t50)));
        line = fitSlope(xMedian(selected),fit.summary.t50);
        t50Boot = nan(opt.BootstrapIterations,numel(selected));
        slopeBoot = nan(opt.BootstrapIterations,1);
        for b = 1:opt.BootstrapIterations
            bootMean = reshape(mean(qGroup(draws(:,b), ...
                selected,:),1,'omitnan'),numel(selected),numel(t));
            bootMean = bootMean-mean(bootMean(:,baseline),2);
            try
                bootFit = fitGroups(bootMean,t,xMedian(selected));
                if bootFit.exitflag>0 && ...
                        all(isfinite(bootFit.summary.t50))
                    t50Boot(b,:) = bootFit.summary.t50(:).';
                    bootLine = fitSlope(xMedian(selected), ...
                        bootFit.summary.t50);
                    slopeBoot(b) = bootLine.slope;
                end
            catch
                % A failed bootstrap fit contributes no timing estimate.
            end
        end
        t50CI = nan(numel(selected),2);
        for g = 1:numel(selected)
            valid = t50Boot(isfinite(t50Boot(:,g)),g);
            if ~isempty(valid)
                t50CI(g,:) = prctile(valid,[2.5 97.5]);
            end
        end
        validSlope = slopeBoot(isfinite(slopeBoot));
        slopeCI = [NaN NaN];
        if ~isempty(validSlope)
            slopeCI = prctile(validSlope,[2.5 97.5]);
        end
        results{a,model} = struct('area',R.area, ...
            'model',string(modelNames{model}), ...
            'groupByObservation',group, ...
            'groupSiteQuartetCounts',groupCounts, ...
            'groupQuartetCounts',quartetCounts, ...
            'medianDistance',xMedian,'quartetDifference',qGroup, ...
            'groupMean',groupMean,'selectedGroups',selected, ...
            'fit',fit,'line',line,'t50CI',t50CI, ...
            'bootstrapSlope',slopeBoot,'slopeCI',slopeCI);
        rows{2*(a-1)+model} = table(R.area, ...
            string(modelNames{model}),line.slope,slopeCI(1), ...
            slopeCI(2),line.rSquared,numel(validSlope), ...
            'VariableNames',{'area','model','slope', ...
            'slopeCILow','slopeCIHigh','timingRegressionRSquared', ...
            'nValidBootstrap'});
        fprintf('%s %s: slope %.3g [%.3g %.3g] %s; R2 %.3f; %d/%d bootstrap fits\n', ...
            R.area,modelNames{model},line.slope,slopeCI(1), ...
            slopeCI(2),['ms/' slopeUnits{model}], ...
            line.rSquared,numel(validSlope),opt.BootstrapIterations);
    end
    assert(isequal(results{a,1}.groupSiteQuartetCounts, ...
        results{a,2}.groupSiteQuartetCounts), ...
        '%s models have different group sizes.',R.area);
end

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
figureFiles = cell(2,1);
colors = lines(6);
for model = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[50 50 1900 1360]);
    layout = tiledlayout(h,3,2,'Padding','compact', ...
        'TileSpacing','compact');
    for a = 1:3
        Z = results{a,model};
        chosen = Z.selectedGroups;
        ax = nexttile(layout,2*a-1);
        hold(ax,'on');
        fitMax = max(Z.fit.yFit(:,t>=0 & t<=500),[],2);
        for j = 1:numel(chosen)
            g = chosen(j);
            observed = movmean(Z.groupMean(g,:)/fitMax(j), ...
                5,2,'omitnan');
            plot(ax,t,observed,'Color', ...
                0.65*colors(g,:)+0.35*[1 1 1], ...
                'LineWidth',1.2,'HandleVisibility','off');
            plot(ax,t,Z.fit.yFit(j,:)/fitMax(j), ...
                'Color',colors(g,:),'LineWidth',2, ...
                'DisplayName',sprintf('Group %d',g));
        end
        xline(ax,0,':','HandleVisibility','off');
        xlim(ax,[0 500]); ylim(ax,[-0.12 1.2]);
        grid(ax,'on'); box(ax,'off');
        ylabel(ax,'Fit normalized to max = 1');
        title(ax,sprintf('%s | %d intact quartets', ...
            Z.area,numel(source.eligibleQuartets)), ...
            'FontWeight','bold');
        if a==1
            legend(ax,'Location','southeast');
        end
        ax = nexttile(layout,2*a);
        hold(ax,'on');
        x = Z.medianDistance(chosen);
        y = Z.fit.summary.t50(:);
        for j = 1:numel(chosen)
            g = chosen(j);
            ci = Z.t50CI(j,:);
            if all(isfinite(ci))
                errorbar(ax,x(j),y(j),max(y(j)-ci(1),0), ...
                    max(ci(2)-y(j),0),'o', ...
                    'Color',colors(g,:),'MarkerFaceColor', ...
                    colors(g,:),'MarkerSize',7,'CapSize',0);
            else
                plot(ax,x(j),y(j),'o','Color',colors(g,:), ...
                    'MarkerFaceColor',colors(g,:),'MarkerSize',7);
            end
        end
        xx = linspace(min(x),max(x),100);
        plot(ax,xx,Z.line.intercept+Z.line.slope*xx, ...
            'k--','LineWidth',1.5);
        ylim(ax,[60 500]);
        grid(ax,'on'); box(ax,'off');
        ylabel(ax,'Fitted t_{50} (ms)');
        title(ax,sprintf('%s | slope %+.2f [%.2f, %.2f] ms/%s', ...
            Z.area,Z.line.slope,Z.slopeCI(1),Z.slopeCI(2), ...
            slopeUnits{model}),'FontWeight','bold');
        if a==3
            xlabel(ax,sprintf('%s (%s)', ...
                distanceLabels{model},distanceUnits{model}));
        end
    end
    title(layout,sprintf(['CompHalf intact | %s | six pooled ' ...
        'equal-count groups | IT group 1 excluded'], ...
        distanceLabels{model}),'FontWeight','bold');
    figureFiles{model} = fullfile(figureDir, ...
        ['comp_half_intact_six_bin_timing_' modelNames{model} '.png']);
    print(h,figureFiles{model},'-dpng','-r180');
    close(h);
end
summary = vertcat(rows{:});
summaryFile = fullfile(metadataDir, ...
    'comp_half_intact_six_bin_path_timing_slopes.csv');
resultFile = fullfile(metadataDir, ...
    'comp_half_intact_six_bin_path_timing.mat');
OUT = struct('result',{results},'summary',summary, ...
    'figureFiles',{figureFiles},'summaryFile',summaryFile, ...
    'resultFile',resultFile,'sourceFile',sourceFile, ...
    'options',opt,'description',['Same fixed intact-quartet decoder ' ...
    'for both distances. All eligible on-object RF site-quartets, ' ...
    'including zero-weight sites, are ranked into six pooled ' ...
    'equal-count groups per metric. Quartet scores sum fixed ' ...
    'decoder contributions without dividing by site count and ' ...
    'are averaged equally. IT group 1 is excluded from curves, ' ...
    'sigmoid fitting, and timing regression. Shared-width ' ...
    'sigmoids fit 80-450 ms; 5-point boxcar affects display only. ' ...
    'Bootstrap resamples quartets while keeping the decoder ' ...
    'weights fixed.']);
writetable(summary,summaryFile);
save(resultFile,'OUT','-v7.3');
disp(summary);
end

function fit = fitGroups(Y,t,x)
G = struct('groupMeanSigned',Y, ...
    'timeWindows',[t(:) t(:)], ...
    'groupSummary',table((1:numel(x)).',x(:),x(:), ...
    'VariableNames',{'groupIdx','alongMin','alongMax'}));
fit = fit_grouped_alonggc_sigmoid_sharedslope(G, ...
    'fitStartMs',80,'fitEndMs',450,'smoothW',1, ...
    'plotMode','none', ...
    'useT50SEWeightedRegression',false,'verbose',false);
end

function line = fitSlope(x,y)
x = double(x(:)); y = double(y(:));
assert(numel(x)==numel(y) && numel(x)>=3 && ...
    all(isfinite(x)) && all(isfinite(y)));
X = [ones(numel(x),1) x];
beta = X\y;
residual = y-X*beta;
total = sum((y-mean(y)).^2);
line = struct('intercept',beta(1),'slope',beta(2), ...
    'rSquared',1-sum(residual.^2)/max(total,eps));
end
