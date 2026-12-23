function OUT = Compare_CompHalf_CompBack100_Decoder_Slopes(varargin)
% Compare matched intact-animal decoder timing slopes across datasets.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'CompHalfRoot',fullfile(cfg.resultsRoot,'CompHalf'));
addParameter(p,'CompBack100Root',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
parse(p,varargin{:});
opt = p.Results;
halfFile = fullfile(char(opt.CompHalfRoot),'metadata', ...
    ['comp_half_attention_decoder_global_bins_insample_min1_' ...
    'intact_timing_fits_boxcar5_visible_v1all.mat']);
backFile = fullfile(char(opt.CompBack100Root),'metadata', ...
    ['comp_back100_attention_decoder_global_bins_insample_min1_' ...
    'timing_fits_boxcar5_visible_v1all.mat']);
A = load(halfFile,'OUT'); half = A.OUT;
B = load(backFile,'OUT'); back = B.OUT;
halfDecoderFile = fullfile(char(opt.CompHalfRoot),'metadata', ...
    ['comp_half_attention_decoder_growth_distance_global_bins_' ...
    'insample_min1_intact.mat']);
backDecoderFile = fullfile(char(opt.CompBack100Root),'metadata', ...
    ['comp_back100_attention_decoder_growth_distance_global_bins_' ...
    'insample_min1.mat']);
H = load(halfDecoderFile,'OUT'); halfDecoder = H.OUT;
J = load(backDecoderFile,'OUT'); backDecoder = J.OUT;
assert(numel(half.result)==3 && numel(back.result)==3 && ...
    strcmpi(half.options.AggregationMode,'quartet') && ...
    strcmpi(back.options.AggregationMode,'quartet') && ...
    numel(half.result{1}.bootstrapSlope)==300 && ...
    numel(back.result{1}.bootstrapSlope)==300 && ...
    strcmpi(half.options.QuartetSubset,'intact'), ...
    'The two analyses are not matched intact-animal decoder runs.');

areas = ["V1";"V4";"IT"];
halfSlope = nan(3,1);
backSlope = nan(3,1);
halfCI = nan(3,2);
backCI = nan(3,2);
difference = nan(3,1);
differenceCI = nan(3,2);
nHalfSites = zeros(3,1);
nBackSites = zeros(3,1);
for a = 1:3
    h = half.result{a};
    b = back.result{a};
    assert(h.area==areas(a) && b.area==areas(a) && ...
        all(isfinite(h.bootstrapSlope)) && ...
        all(isfinite(b.bootstrapSlope)) && ...
        isequal(h.selectedMask,b.selectedMask), ...
        'Area or bootstrap definitions differ at %s.',areas(a));
    halfSlope(a) = h.selectedSlope.slope;
    backSlope(a) = b.selectedSlope.slope;
    nHalfSites(a) = numel(halfDecoder.area{a}.sites);
    nBackSites(a) = numel(backDecoder.area{a}.sites);
    halfCI(a,:) = h.slopeCI;
    backCI(a,:) = b.slopeCI;
    difference(a) = halfSlope(a)-backSlope(a);
    draws = h.bootstrapSlope(:)-b.bootstrapSlope(:).';
    differenceCI(a,:) = prctile(draws(:),[2.5 97.5]);
end
summary = table(areas,nHalfSites,nBackSites, ...
    halfSlope,halfCI(:,1),halfCI(:,2), ...
    backSlope,backCI(:,1),backCI(:,2), ...
    difference,differenceCI(:,1),differenceCI(:,2), ...
    'VariableNames',{'area','compHalfSites','compBack100Sites', ...
    'compHalfSlope','compHalfCILow', ...
    'compHalfCIHigh','compBack100Slope','compBack100CILow', ...
    'compBack100CIHigh','slopeDifference','differenceCILow', ...
    'differenceCIHigh'});

figureDir = fullfile(char(opt.OutputRoot),'figures');
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
if ~isfolder(figureDir); mkdir(figureDir); end
if ~isfolder(metadataDir); mkdir(metadataDir); end
h = figure('Color','w','Visible','off', ...
    'Position',[60 60 1500 660]);
layout = tiledlayout(h,1,2,'Padding','compact', ...
    'TileSpacing','compact');
halfColor = [0.83 0.31 0.15];
backColor = [0.13 0.45 0.70];
ax = nexttile(layout,1);
hold(ax,'on');
xline(ax,0,':','Color',[0.35 0.35 0.35]);
for a = 1:3
    drawInterval(ax,halfSlope(a),halfCI(a,:),a-0.12,halfColor);
    drawInterval(ax,backSlope(a),backCI(a,:),a+0.12,backColor);
end
set(ax,'YTick',1:3,'YTickLabel',cellstr(areas), ...
    'YDir','reverse');
ylim(ax,[0.5 3.5]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'Timing slope (ms/cone)');
title(ax,'Decoder timing slopes','FontWeight','bold');
h1 = plot(ax,NaN,NaN,'o','Color',halfColor,'MarkerFaceColor',halfColor, ...
    'DisplayName','CompHalf intact');
h2 = plot(ax,NaN,NaN,'o','Color',backColor,'MarkerFaceColor',backColor, ...
    'DisplayName','CompBack100');
legend(ax,[h1 h2],'Location','southeast');

ax = nexttile(layout,2);
hold(ax,'on');
xline(ax,0,':','Color',[0.35 0.35 0.35]);
for a = 1:3
    drawInterval(ax,difference(a),differenceCI(a,:),a, ...
        [0.18 0.23 0.27]);
end
set(ax,'YTick',1:3,'YTickLabel',cellstr(areas), ...
    'YDir','reverse');
ylim(ax,[0.5 3.5]);
grid(ax,'on'); box(ax,'off');
xlabel(ax,'CompHalf minus CompBack100 (ms/cone)');
title(ax,'Difference between slopes','FontWeight','bold');
title(layout,['Monkey-crocodile decoder timing | fixed CompHalf ' ...
    'distance bins | quartet-bootstrap 95% intervals'], ...
    'FontWeight','bold');
stem = 'comp_half_vs_comp_back100_intact_decoder_timing_slopes_unnormalized';
OUT = struct('summary',summary,'sourceFiles',{{halfFile,backFile}}, ...
    'pngFile',fullfile(figureDir,[stem '.png']), ...
    'resultFile',fullfile(metadataDir,[stem '.mat']), ...
    'summaryFile',fullfile(metadataDir,[stem '.csv']));
print(h,OUT.pngFile,'-dpng','-r180');
close(h);
writetable(summary,OUT.summaryFile);
save(OUT.resultFile,'OUT');
disp(summary);
end

function drawInterval(ax,estimate,ci,y,color)
plot(ax,ci,[y y],'-','Color',color,'LineWidth',2);
plot(ax,[ci(1) ci(1)],[y-0.055 y+0.055],'-', ...
    'Color',color,'LineWidth',1.5);
plot(ax,[ci(2) ci(2)],[y-0.055 y+0.055],'-', ...
    'Color',color,'LineWidth',1.5);
plot(ax,estimate,y,'o','Color',color,'MarkerFaceColor',color, ...
    'MarkerSize',7);
end
