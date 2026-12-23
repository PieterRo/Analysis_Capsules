function figureFile = Plot_Capsule_Decoder_Noise_Comparison_NF()
% Compare the saved six-decoder matrices on a common color scale.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
names = {'Nilson', 'Figaro'};
areas = {'V1', 'V4', 'IT'};
headings = {'Attention x attention', 'Color x color', ...
    'Attention rows x color columns'};
epochs = {'Prestimulus (-200 to 0 ms)', 'Late (300 to 500 ms)'};
stats = cell(2,1);
limit = 0.55;
for m = 1:2
    stem = [lower(names{m}) '_capsule_decoder_noise'];
    s = load(fullfile(root, 'tmp', stem, [stem '.mat']), 'OUT');
    if isfield(s.OUT,'monkey'); assert(strcmp(s.OUT.monkey, names{m})); end
    assert(isequal(s.OUT.sampledWindows, [300 499; -200 -1]));
    assert(isequal(s.OUT.labels, {'A_V1','A_V4','A_IT','C_V1','C_V4','C_IT'}));
    stats{m} = s.OUT;
    offDiagonal = s.OUT.correlations(repmat(~eye(6), 1, 1, 2));
    limit = max(limit, max(abs(offDiagonal)));
end

fig = figure('Visible','off','Color','w','Position',[60 60 1440 610], ...
    'PaperPositionMode','auto');
cleanup = onCleanup(@() close(fig));
label(fig, [.02 .947 .96 .046], 'Capsule decoder noise correlations', 20, 'bold');
map = interp1([0 .35 1], [.99 .84 .22; .98 .55 .10; .75 .04 .10], ...
    linspace(0,1,256));
xStart = [.039 .506];
yStart = [.542 .112];
for m = 1:2
    out = stats{m};
    for c = 1:2
        w = 3-c;
        r = out.correlations(:,:,w);
        p = out.pValues(:,:,w);
        label(fig, [xStart(c)-.015 yStart(m)+.364 .441 .031], ...
            sprintf('%s | %s | %d trials', names{m}, epochs{c}, ...
            numel(out.trial)), 15, 'bold');
        for k = 1:3
            x = xStart(c)+.146*(k-1);
            ax = axes(fig, 'Position',[x yStart(m) .127 .300]);
            hold(ax,'on');
            rows = 1:3;
            cols = 1:3;
            if k == 2; rows = 4:6; end
            if k >= 2; cols = 4:6; end
            for i = 1:3
                for j = 1:3
                    shown = k == 3 || i > j;
                    v = r(rows(i),cols(j));
                    fill = [1 1 1];
                    ink = [.08 .10 .12];
                    if shown
                        fill = [.82 .84 .86];
                        if p(rows(i),cols(j)) < .05
                            z = abs(v)/limit;
                            fill = map(1+round(255*z),:);
                            if z > .62; ink = [1 1 1]; end
                        end
                    end
                    rectangle(ax,'Position',[j-.5 i-.5 1 1], ...
                        'FaceColor',fill,'EdgeColor',[.87 .88 .89]);
                    if shown
                        text(ax,j,i,sprintf('%.3f',v), ...
                            'HorizontalAlignment','center','Color',ink, ...
                            'FontName','Calibri','FontSize',12,'FontWeight','bold');
                    end
                end
            end
            axis(ax,[.5 3.5 .5 3.5]);
            set(ax,'YDir','reverse','XTick',1:3,'YTick',1:3, ...
                'XTickLabel',areas,'YTickLabel',areas,'TickLength',[0 0], ...
                'FontName','Calibri','FontSize',10);
            title(ax,headings{k},'FontSize',11);
            colormap(ax,map);
            caxis(ax,[0 limit]);
        end
    end
end
originalPosition = ax.Position;
cb = colorbar(ax,'Position',[.953 .112 .012 .730]);
cb.FontName = 'Calibri';
ax.Position = originalPosition;
annotation(fig,'line',[.478 .478],[.09 .935],'Color',[.82 .84 .86]);
label(fig,[.025 .012 .94 .038], ...
    'Fill: Pearson |r| at permutation p < 0.05 (uncorrected); grey otherwise',11,'normal');
outputDir = fullfile(root,'tmp','capsule_decoder_noise_comparison');
if ~isfolder(outputDir); mkdir(outputDir); end
figureFile = fullfile(outputDir,'nilson_figaro_decoder_noise_comparison.png');
print(fig,figureFile,'-dpng','-r160');
end

function label(fig, position, value, fontSize, weight)
annotation(fig,'textbox',position,'String',value,'HorizontalAlignment','center', ...
    'VerticalAlignment','middle','EdgeColor','none','Margin',0, ...
    'FontName','Calibri','FontSize',fontSize,'FontWeight',weight);
end
