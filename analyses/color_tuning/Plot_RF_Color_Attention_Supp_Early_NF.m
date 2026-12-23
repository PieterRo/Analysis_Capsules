function OUT = Plot_RF_Color_Attention_Supp_Early_NF(varargin)
%PLOT_RF_COLOR_ATTENTION_SUPP_EARLY_NF Historical early-color selection in six panels.

p = inputParser;
p.addParameter('OutputDir', '', @(x) ischar(x) || isstring(x));
p.addParameter('SmoothMs', 50, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('PoolMonkeys', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;
cfg = config();
outputDir = char(opt.OutputDir);
if isempty(outputDir)
    if opt.PoolMonkeys
        outputDir = fullfile(cfg.resultsDir, ...
            'RF_color_attention_supp_early_selection_abs_peak_pooled_NF');
    else
        outputDir = fullfile(cfg.resultsDir, ...
            'RF_color_attention_supp_early_selection_abs_peak_NF');
    end
end

names = {'Nilson','Figaro'};
suffixes = {'N','F'};
areas = {'V1','V4','IT'};
panels = cell(2, 3);
for iMonkey = 1:2
    suffix = suffixes{iMonkey};
    if iMonkey == 1
        geometryDir = cfg.matDir;
        snrPath = fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat');
        responsePath = fullfile(cfg.matDir, 'Resp_capsules_N_d20.mat');
        threshold = 0.7;
        loadArgs = {'cfg',cfg};
        expectedStim = 384;
    else
        geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
        snrPath = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
        responsePath = fullfile(cfg.resultsDir, 'Resp_capsules_F_d12.mat');
        threshold = 0.5;
        loadArgs = {'cfg',cfg,'sessions',[1 2 3], ...
            'dayCol',10,'expectedMaxStim',216};
        expectedStim = 216;
    end
    summary = load_capsules_struct_exclusion_aware( ...
        snrPath, suffix, loadArgs{:});
    response = load_capsules_struct_exclusion_aware( ...
        responsePath, suffix, loadArgs{:});
    assert(isequal(double(summary.timeWindows(2,:)), [40 240]) && ...
        isequal(double(summary.timeWindows(3,:)), [300 500]), ...
        '%s color or attention selection windows differ.', suffix);
    assert(size(response.meanAct,2) == expectedStim, ...
        '%s stimulus count differs.', suffix);
    timeMs = mean(double(response.timeWindows), 2);
    smoothBins = max(1, round(opt.SmoothMs / median(diff(timeMs))));
    postBins = timeMs >= 0 & timeMs < 500;

    for iArea = 1:3
        area = areas{iArea};
        geometry = load(fullfile(geometryDir, ...
            sprintf('Tall_%s_lines_%s.mat', area, suffix)));
        tall = geometry.(sprintf('Tall_%s', area));
        [stimNums, order] = sort([tall.stimNum]);
        assert(isequal(stimNums(:), (1:expectedStim)'), ...
            '%s %s stimulus geometry differs.', suffix, area);
        tall = tall(order);
        if isfield(geometry, 'RFrange')
            globalSites = double(geometry.RFrange(:));
        else
            assert(strcmp(area, 'V1'), 'Only V1 may omit RFrange.');
            globalSites = (1:height(tall(1).T))';
        end
        assert(height(tall(1).T) == numel(globalSites) && ...
            max(globalSites) <= size(response.meanAct,1), ...
            '%s %s site geometry differs.', suffix, area);
        localSummary = summary;
        localSummary.meanAct = summary.meanAct(globalSites,:,:);
        localSummary.meanSqAct = summary.meanSqAct(globalSites,:,:);
        if ~isvector(summary.nTrials)
            localSummary.nTrials = summary.nTrials(globalSites,:);
        end
        nLocal = numel(globalSites);
        localSites = (1:nLocal)';
        snr = compute_snr_per_color_sites( ...
            localSummary, tall, localSites, 'Verbose', false);
        bestSNR = max([snr.yellowEarly(:),snr.yellowLate(:), ...
            snr.purpleEarly(:),snr.purpleLate(:)], [], 2, 'omitnan');
        keep = find(bestSNR > threshold);
        tuning = compute_color_tuning_balanced_sites( ...
            localSummary, tall, localSites, keep, 'Verbose', false);
        attention = attention_modulation_V1_3bin(localSummary, tall, snr, ...
            struct('v1Sites',localSites,'timeIdx',3, ...
            'excludeOverlap',true,'verbose',false,'epsDen',1e-6));
        if strcmp(area, 'IT')
            colorP = double(tuning.early.pairedP(:));
            preference = double(tuning.early.pairedWeightedDiff(:));
        else
            colorP = double(tuning.early.p(:));
            preference = double(tuning.early.colorIndex(:));
        end
        attentionP = double(attention.pValueTD(:));
        selected = find(isfinite(colorP) & colorP < 0.05 & ...
            isfinite(preference) & preference ~= 0 & ...
            isfinite(attentionP) & attentionP < 0.05);
        selectedGlobal = globalSites(selected);
        if iMonkey == 1
            verifyLegacySites(cfg, area, selectedGlobal);
        end

        nBins = numel(timeMs);
        curves = nan(numel(selected), nBins, 4);
        nTrials = zeros(numel(selected), 4);
        scale = nan(numel(selected), 1);
        for k = 1:numel(selected)
            local = selected(k);
            globalSite = selectedGlobal(k);
            assignment = strings(expectedStim, 1);
            color = strings(expectedStim, 1);
            overlap = false(expectedStim, 1);
            for s = 1:expectedStim
                T = tall(s).T;
                assignment(s) = string(T.assignment(local));
                color(s) = string(T.center_color(local));
                overlap(s) = logical(T.overlap(local));
            end
            onCapsule = ~overlap & ...
                (assignment == "target" | assignment == "distractor") & ...
                (contains(lower(color),'yellow') | ...
                contains(lower(color),'purple'));
            preferred = contains(lower(color), 'yellow');
            if preference(local) < 0
                preferred = contains(lower(color), 'purple');
            end
            masks = [onCapsule & assignment == "target" & preferred, ...
                onCapsule & assignment == "distractor" & preferred, ...
                onCapsule & assignment == "target" & ~preferred, ...
                onCapsule & assignment == "distractor" & ~preferred];
            if isvector(response.nTrials)
                counts = double(response.nTrials(:));
            else
                counts = double(response.nTrials(globalSite,:))';
            end
            activity = squeeze(double(response.meanAct(globalSite,:,:)));
            assert(isequal(size(activity), [expectedStim nBins]), ...
                '%s %s site %d response shape differs.', ...
                suffix, area, globalSite);
            traces = nan(4, nBins);
            for c = 1:4
                [traces(c,:), nTrials(k,c)] = weightedCurve( ...
                    activity, counts, masks(:,c));
            end
            traces = traces - double(snr.muSpont(local));
            smoothed = movmean(traces, smoothBins, 2, 'omitnan');
            scale(k) = max(abs(smoothed(:,postBins)), [], 'all', 'omitnan');
            if isfinite(scale(k)) && scale(k) > 0
                for c = 1:4
                    curves(k,:,c) = traces(c,:) / scale(k);
                end
            end
        end
        complete = all(nTrials > 0, 2) & isfinite(scale) & scale > 0;
        curves = curves(complete,:,:);
        selectedGlobal = selectedGlobal(complete);
        scale = scale(complete);
        if iMonkey == 1
            verifyLegacySites(cfg, area, selectedGlobal);
        end
        panels{iMonkey,iArea} = struct('monkey', names{iMonkey}, ...
            'area', area, 'siteGlobal', selectedGlobal, ...
            'timeMs', timeMs, 'curves', curves, ...
            'preferredEffect', curves(:,:,1)-curves(:,:,2), ...
            'otherEffect', curves(:,:,3)-curves(:,:,4), ...
            'scale', scale, 'smoothBinsForScale', smoothBins);
        fprintf('%s %s: N=%d; scale boxcar %d bins.\n', ...
            names{iMonkey}, area, numel(selectedGlobal), smoothBins);
    end
end

OUT = struct();
OUT.panels = panels;
OUT.selection = ['Early RF-color p<0.05 (V1/V4 pooled color test; ' ...
    'IT paired color-swap test), late 300-500 ms RF-attention p<0.05, ' ...
    'both uncorrected. Visual SNR >0.7 Nilson or >0.5 Figaro. ' ...
    'RF-overlap stimuli excluded from four response conditions.'];
OUT.normalization = sprintf(['Trial-weighted condition mean minus site ' ...
    'spontaneous baseline, divided by the maximum absolute 0-500 ms ' ...
    'response across four conditions after an approximately %g-ms ' ...
    'boxcar. Displayed traces are unsmoothed.'], opt.SmoothMs);
OUT.figaroITCaveat = ['Only one Figaro IT site meets the historical ' ...
    'early-color plus late-attention criteria; no across-site SEM.'];
if opt.PoolMonkeys
    OUT.pooled = poolPanels(panels);
    OUT.pooling = ['Equal weight per selected site after site-level ' ...
        'normalization. Figaro traces interpolated to the Nilson ' ...
        '20-ms time centers before averaging.'];
    plotPanels = OUT.pooled;
    baseName = 'RF_color_attention_supp_early_pooled_NF';
else
    plotPanels = panels;
    baseName = 'RF_color_attention_supp_early_NF';
end
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
save(fullfile(outputDir, [baseName '.mat']), 'OUT', '-v7.3');
fig = makeFigure(plotPanels);
print(fig, fullfile(outputDir, [baseName '.svg']), ...
    '-dsvg');
print(fig, fullfile(outputDir, [baseName '.png']), ...
    '-dpng', '-r180');
close(fig);
end

function pooled = poolPanels(panels)
pooled = cell(1, size(panels,2));
for iArea = 1:size(panels,2)
    nilson = panels{1,iArea};
    figaro = panels{2,iArea};
    timeMs = nilson.timeMs(:);
    assert(isequal(timeMs, panels{1,1}.timeMs(:)), ...
        'Nilson time grid differs between areas.');
    assert(timeMs(1) >= figaro.timeMs(1) && ...
        timeMs(end) <= figaro.timeMs(end), ...
        'Figaro time grid does not cover the Nilson grid.');
    figaroCurves = nan(size(figaro.curves,1), numel(timeMs), 4);
    for site = 1:size(figaro.curves,1)
        for condition = 1:4
            figaroCurves(site,:,condition) = interp1( ...
                figaro.timeMs, figaro.curves(site,:,condition), ...
                timeMs', 'linear');
        end
    end
    curves = cat(1, nilson.curves, figaroCurves);
    pooled{iArea} = struct('monkey','Pooled', 'area',nilson.area, ...
        'siteGlobal',[], 'nNilson',size(nilson.curves,1), ...
        'nFigaro',size(figaro.curves,1), 'timeMs',timeMs, ...
        'curves',curves, ...
        'preferredEffect',curves(:,:,1)-curves(:,:,2), ...
        'otherEffect',curves(:,:,3)-curves(:,:,4));
end
end

function verifyLegacySites(cfg, area, selectedGlobal)
if strcmp(area, 'V1')
    filename = 'attention_colorpref_timeseries_d20.mat';
elseif strcmp(area, 'V4')
    filename = 'attention_colorpref_timeseries_V4_N_d20.mat';
else
    filename = 'attention_colorpref_timeseries_IT_RFm_N_d20_early_paired.mat';
end
legacy = fullfile(cfg.resultsDir, filename);
if isfile(legacy)
    saved = load(legacy, 'OUT');
    assert(isequal(double(saved.OUT.siteIdxGlobal(:)), selectedGlobal(:)), ...
        'Nilson %s selection differs from the saved original.', area);
end
end

function [tc, nUsed] = weightedCurve(activity, counts, mask)
use = logical(mask(:)) & isfinite(counts(:)) & counts(:) > 0;
nUsed = sum(counts(use));
tc = nan(1, size(activity,2));
if nUsed == 0
    return;
end
values = activity(use,:);
weights = counts(use);
good = isfinite(values);
values(~good) = 0;
numerator = sum(bsxfun(@times, values, weights), 1);
denominator = sum(bsxfun(@times, double(good), weights), 1);
tc(denominator > 0) = numerator(denominator > 0) ./ ...
    denominator(denominator > 0);
end

function fig = makeFigure(panels)
nRows = size(panels,1);
if nRows == 1
    figureHeight = 590;
else
    figureHeight = 1120;
end
fig = figure('Visible','off','Color','w', ...
    'Position',[100 100 1560 figureHeight]);
set(fig,'DefaultAxesFontName','Calibri', ...
    'DefaultTextFontName','Calibri');
colors = [0.10 0.60 0.23; 0.43 0.75 0.42; ...
    0.56 0.27 0.69; 0.76 0.55 0.80];
for iMonkey = 1:nRows
    if nRows == 1
        rowBase = 0.14;
        topHeight = 0.50;
        effectHeight = 0.16;
        topOffset = 0.21;
    else
        rowBase = 0.53 - (iMonkey-1) * 0.48;
        topHeight = 0.275;
        effectHeight = 0.112;
        topOffset = 0.155;
    end
    for iArea = 1:3
        panel = panels{iMonkey,iArea};
        left = 0.055 + (iArea-1) * 0.315;
        topAx = axes('Parent',fig, ...
            'Position',[left rowBase+topOffset 0.278 topHeight]);
        hold(topAx,'on');
        for c = 1:4
            drawCurve(topAx,panel.timeMs,panel.curves(:,:,c), ...
                colors(c,:),c==2 || c==4);
        end
        xline(topAx,0,':','Color',[0.5 0.5 0.5]);
        xlim(topAx,[-200 500]);
        title(topAx,sprintf('%s %s | N=%d',panel.monkey, ...
            panel.area,size(panel.curves,1)));
        if iArea == 1
            ylabel(topAx,'Normalized response');
        end
        set(topAx,'XTickLabel',[],'Box','off','FontSize',10);
        if iMonkey == 1 && iArea == 1
            legend(topAx,{'Preferred attended','Preferred unattended', ...
                'Other attended','Other unattended'}, ...
                'Location','best','Box','off','FontSize',8);
        end

        effectAx = axes('Parent',fig, ...
            'Position',[left rowBase 0.278 effectHeight]);
        hold(effectAx,'on');
        drawCurve(effectAx,panel.timeMs,panel.preferredEffect, ...
            colors(1,:),false);
        drawCurve(effectAx,panel.timeMs,panel.otherEffect, ...
            colors(3,:),false);
        xline(effectAx,0,':','Color',[0.5 0.5 0.5]);
        yline(effectAx,0,':','Color',[0.5 0.5 0.5]);
        xlim(effectAx,[-200 500]);
        set(effectAx,'Box','off','FontSize',9);
        if iArea == 1
            ylabel(effectAx,'Att - unatt');
        end
        if iMonkey == nRows
            xlabel(effectAx,'Time (ms)');
        end
        if iMonkey == 1 && iArea == 1
            legend(effectAx,{'Preferred','Other'}, ...
                'Location','best','Box','off','FontSize',8);
        end
    end
end
end

function drawCurve(ax,timeMs,data,color,dashed)
if isempty(data)
    return;
end
avg = mean(data,1,'omitnan');
if size(data,1) >= 2
    sem = std(data,0,1,'omitnan') ./ sqrt(sum(isfinite(data),1));
    t = timeMs(:)';
    patch(ax,[t fliplr(t)],[avg-sem fliplr(avg+sem)], ...
        color,'FaceAlpha',0.12,'EdgeColor','none', ...
        'HandleVisibility','off');
end
if dashed
    style = '--';
else
    style = '-';
end
plot(ax,timeMs,avg,style,'Color',color,'LineWidth',1.7);
end
