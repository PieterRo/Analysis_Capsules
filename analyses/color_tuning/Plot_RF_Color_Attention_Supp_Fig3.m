function Plot_RF_Color_Attention_Supp_Fig3(varargin)
%PLOT_RF_COLOR_ATTENTION_SUPP_FIG3 Reformat pooled color-by-attention traces.

cfg = config();
p = inputParser;
p.addParameter('SourceMat', fullfile(cfg.resultsDir, ...
    'RF_color_attention_supp_early_pooled_NF', ...
    'RF_color_attention_supp_early_pooled_NF.mat'), ...
    @(x) ischar(x) || isstring(x));
p.addParameter('OutputDir', fullfile(cfg.resultsDir, 'Supp_Fig_3'), ...
    @(x) ischar(x) || isstring(x));
p.parse(varargin{:});

source = load(char(p.Results.SourceMat), 'OUT');
assert(isfield(source.OUT, 'pooled') && numel(source.OUT.pooled) == 3, ...
    'Source must contain the three pooled area panels.');
panels = source.OUT.pooled;
areas = {'V1','V4','IT'};
for k = 1:3
    assert(strcmp(panels{k}.area, areas{k}) && ...
        size(panels{k}.curves,3) == 4 && ...
        size(panels{k}.curves,1) == ...
        panels{k}.nNilson + panels{k}.nFigaro, ...
        'Pooled area panel is inconsistent.');
end

baseColors = [0.05 0.68 0.88; ...
              0.99 0.52 0.03; ...
              0.94 0.11 0.17];
fig = figure('Visible','off','Color','w', ...
    'Position',[100 100 1500 590]);
set(fig,'DefaultAxesFontName','Calibri', ...
    'DefaultTextFontName','Calibri');
for k = 1:3
    panel = panels{k};
    timeMs = panel.timeMs(:)';
    assert(timeMs(1) < 0 && timeMs(end) >= 490, ...
        'Expected pre-stimulus and 0-500 ms coverage.');
    preferredColor = baseColors(k,:);
    otherColor = 0.72 * preferredColor + 0.28 * [1 1 1];
    left = 0.075 + (k-1)*0.31;

    topAx = axes('Parent',fig,'Position',[left 0.385 0.255 0.47]);
    hold(topAx,'on');
    drawMean(topAx,timeMs,panel.curves(:,:,1),preferredColor,'-');
    drawMean(topAx,timeMs,panel.curves(:,:,2),preferredColor,'--');
    drawMean(topAx,timeMs,panel.curves(:,:,3),otherColor,'-');
    drawMean(topAx,timeMs,panel.curves(:,:,4),otherColor,'--');
    xline(topAx,0,':','Color',[0.5 0.5 0.5],'LineWidth',0.8, ...
        'HandleVisibility','off');
    yline(topAx,0,'-','Color',[0.35 0.35 0.35],'LineWidth',0.7, ...
        'HandleVisibility','off');
    xlim(topAx,[-200 500]);
    ylim(topAx,[-0.1 1.05]);
    set(topAx,'XTick',[-200 0 200 400],'XTickLabel',[], ...
        'YTick',[0 0.5 1]);
    styleAxes(topAx);
    title(topAx,panel.area,'Color',preferredColor, ...
        'FontSize',15,'FontWeight','normal');
    text(topAx,485,0.99,sprintf('N = %d',size(panel.curves,1)), ...
        'HorizontalAlignment','right','VerticalAlignment','top', ...
        'FontSize',10,'Color',[0.2 0.2 0.2]);
    if k == 1
        ylabel(topAx,'Normalized activity');
        legend(topAx,{'Preferred, attended','Preferred, unattended', ...
            'Other, attended','Other, unattended'}, ...
            'Location','northwest','Box','off','FontSize',8);
    end

    effectAx = axes('Parent',fig,'Position',[left 0.15 0.255 0.165]);
    hold(effectAx,'on');
    drawEffect(effectAx,timeMs,panel.preferredEffect,preferredColor);
    drawEffect(effectAx,timeMs,panel.otherEffect,otherColor);
    xline(effectAx,0,':','Color',[0.5 0.5 0.5],'LineWidth',0.8, ...
        'HandleVisibility','off');
    yline(effectAx,0,'-','Color',[0.35 0.35 0.35],'LineWidth',0.7, ...
        'HandleVisibility','off');
    xlim(effectAx,[-200 500]);
    ylim(effectAx,[-0.05 0.36]);
    set(effectAx,'XTick',[-200 0 200 400], ...
        'YTick',[0 0.2]);
    styleAxes(effectAx);
    xlabel(effectAx,'Time from stimulus onset (ms)');
    if k == 1
        ylabel(effectAx,'Attended - unattended');
    end
end

outputDir = char(p.Results.OutputDir);
if ~exist(outputDir,'dir')
    mkdir(outputDir);
end
print(fig,fullfile(outputDir,'Supp Fig 3.svg'),'-dsvg');
print(fig,fullfile(outputDir,'Supp Fig 3.png'),'-dpng','-r180');
close(fig);
end

function styleAxes(ax)
set(ax,'Box','off','Color','w','FontName','Calibri', ...
    'FontSize',10,'LineWidth',0.8,'TickDir','out', ...
    'TickLength',[0.012 0.012],'XColor',[0.1 0.1 0.1], ...
    'YColor',[0.1 0.1 0.1]);
end

function drawMean(ax,timeMs,data,color,lineStyle)
plot(ax,timeMs,mean(data,1,'omitnan'),lineStyle, ...
    'Color',color,'LineWidth',1.9);
end

function drawEffect(ax,timeMs,data,color)
avg = mean(data,1,'omitnan');
if size(data,1) >= 2
    sem = std(data,0,1,'omitnan') ./ sqrt(sum(isfinite(data),1));
    patch(ax,[timeMs fliplr(timeMs)], ...
        [avg-sem fliplr(avg+sem)],color, ...
        'FaceAlpha',0.12,'EdgeColor','none', ...
        'HandleVisibility','off');
end
plot(ax,timeMs,avg,'-','Color',color,'LineWidth',1.9);
end
