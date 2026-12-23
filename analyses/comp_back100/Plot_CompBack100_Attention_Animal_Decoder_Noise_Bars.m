function figureFile = Plot_CompBack100_Attention_Animal_Decoder_Noise_Bars(varargin)
% Plot the saved decoder-noise correlations without refitting decoders.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
root = fullfile(cfg.resultsRoot,'CompBack100');
stem = 'comp_back100_V1_V4_attention_IT_animal_decoder_noise';
p = inputParser;
addParameter(p,'SummaryFile',fullfile(root,'metadata',[stem '_summary.csv']));
addParameter(p,'FigureFile',fullfile(root,'figures',[stem '_bars.png']));
parse(p,varargin{:});
summary = readtable(char(p.Results.SummaryFile));
assert(height(summary)==4 && ...
    isequal(summary.lowerArea,{'V1';'V1';'V4';'V4'}) && ...
    isequal(summary.attendedAnimal,{'monkey';'crocodile';'monkey';'crocodile'}), ...
    'Unexpected decoder-correlation summary layout.');

values = reshape(summary.pearsonR,2,2)';
lower = reshape(summary.ciLow,2,2)';
upper = reshape(summary.ciHigh,2,2)';
figureFile = char(p.Results.FigureFile);
outDir = fileparts(figureFile);
if ~isfolder(outDir); mkdir(outDir); end
h = figure('Color','w','Visible','off','Position',[60 60 920 570]);
ax = axes(h);
bars = bar(ax,1:2,values,'grouped','BarWidth',0.67);
bars(1).FaceColor = [0.75 0.27 0.19];
bars(2).FaceColor = [0.21 0.45 0.69];
bars(1).EdgeColor = 'none';
bars(2).EdgeColor = 'none';
hold(ax,'on');
for k = 1:2
    x = bars(k).XEndPoints;
    errorbar(ax,x,values(:,k),values(:,k)-lower(:,k), ...
        upper(:,k)-values(:,k),'k','LineStyle','none', ...
        'LineWidth',1.7,'CapSize',12,'HandleVisibility','off');
end
yline(ax,0,'-','Color',[0.35 0.35 0.35], ...
    'LineWidth',1,'HandleVisibility','off');
xlim(ax,[0.5 2.5]);
ylim(ax,[-0.30 0.30]);
xticks(ax,1:2);
xticklabels(ax,{'V1-IT','V4-IT'});
ylabel(ax,'Decoder residual correlation (Pearson r)');
title(ax,{'CompBack100 | attention and IT animal decoders', ...
    '300-500 ms | 95% quartet-bootstrap intervals'});
legend(ax,bars,{'Monkey attended','Crocodile attended'}, ...
    'Location','northeast');
grid(ax,'on');
ax.YGrid = 'on';
ax.XGrid = 'off';
ax.Box = 'off';
print(h,figureFile,'-dpng','-r200');
close(h);
end
