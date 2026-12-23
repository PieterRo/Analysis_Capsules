function OUT = Plot_CompBack100_IT_Preference_Noise_Coupling_Bars(varargin)
% Grouped bars for IT-preferred-animal coupling by RF attention and T/D.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
parse(p,varargin{:});
opt = p.Results;
stem = 'comp_back100_IT_preference_sitepair_noise_coupling_300_500ms';
sourceStem = [stem '_attention_and_target_strata'];
summaryFile = fullfile(char(opt.InputRoot),'metadata', ...
    [sourceStem '_summary.csv']);
overallFile = fullfile(char(opt.InputRoot),'metadata', ...
    [sourceStem '_overall.csv']);
assert(isfile(summaryFile) && isfile(overallFile), ...
    'Run the target/distractor stratification first.');
S = readtable(summaryFile);
O = readtable(overallFile);
areas = ["V1" "V4"];
assert(height(S)==4 && height(O)==2 && ...
    all(ismember(areas,string(O.area))), ...
    'Unexpected area or group summary.');

figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(figureDir); mkdir(figureDir); end
OUT = struct();
OUT.summaryFile = summaryFile;
OUT.overallFile = overallFile;
OUT.description = ['Bars show the paired mean Fisher-z noise-correlation ' ...
    'difference: RF on the IT-preferred animal minus RF on the other ' ...
    'animal, separately for RF on target or distractor. Error bars are ' ...
    '95% two-way site-bootstrap intervals, not independent pair errors.'];
OUT.figureFile = fullfile(figureDir,[sourceStem '_bars.png']);

h = figure('Color','w','Visible','off', ...
    'Position',[60 60 1540 720]);
layout = tiledlayout(h,1,2,'Padding','compact','TileSpacing','compact');
targetColor = [0.76 0.24 0.20];
distractorColor = [0.24 0.46 0.67];
for a = 1:2
    area = areas(a);
    overall = O(string(O.area)==area,:);
    significant = S(string(S.area)==area & ...
        S.lowerAttentionSignificant==1,:);
    other = S(string(S.area)==area & ...
        S.lowerAttentionSignificant==0,:);
    assert(height(overall)==1 && height(significant)==1 && ...
        height(other)==1,'A site group is missing.');
    values = [overall.targetDifferenceZ overall.distractorDifferenceZ; ...
        significant.targetDifferenceZ ...
        significant.distractorDifferenceZ; ...
        other.targetDifferenceZ other.distractorDifferenceZ];
    ciLow = [overall.targetCiLow overall.distractorCiLow; ...
        significant.targetCiLow significant.distractorCiLow; ...
        other.targetCiLow other.distractorCiLow];
    ciHigh = [overall.targetCiHigh overall.distractorCiHigh; ...
        significant.targetCiHigh significant.distractorCiHigh; ...
        other.targetCiHigh other.distractorCiHigh];
    ax = nexttile(layout,a);
    bars = bar(ax,1:3,values,'grouped','BarWidth',0.70);
    bars(1).FaceColor = targetColor;
    bars(2).FaceColor = distractorColor;
    for k = 1:2
        bars(k).EdgeColor = 'none';
    end
    hold(ax,'on');
    for k = 1:2
        errorbar(ax,bars(k).XEndPoints,values(:,k), ...
            values(:,k)-ciLow(:,k),ciHigh(:,k)-values(:,k), ...
            'k.','LineWidth',1.4,'CapSize',8, ...
            'HandleVisibility','off');
    end
    yline(ax,0,':','Color',[0.35 0.35 0.35], ...
        'HandleVisibility','off');
    ylim(ax,[-0.06 0.115]);
    xlim(ax,[0.45 3.55]);
    xticks(ax,1:3);
    xticklabels(ax,{sprintf('All (%d pairs)',overall.nSitePairs), ...
        sprintf('Attention+ (%d sites)',significant.nLowerSites), ...
        sprintf('Other (%d sites)',other.nLowerSites)});
    ylabel(ax,'Preferred - other animal (Fisher z)');
    title(ax,sprintf('%s-IT',area),'FontWeight','bold');
    grid(ax,'on'); box(ax,'off');
    if a==1
        legend(ax,bars,{'RF on target','RF on distractor'}, ...
            'Location','northwest');
    end
end
title(layout,{'CompBack100 | IT-preferred animal noise coupling', ...
    '300-500 ms; 16 monkey- and 4 crocodile-preferring IT sites; 95% site-bootstrap intervals'}, ...
    'FontWeight','bold');
print(h,OUT.figureFile,'-dpng','-r200');
close(h);
fprintf('Saved %s\n',OUT.figureFile);
end
