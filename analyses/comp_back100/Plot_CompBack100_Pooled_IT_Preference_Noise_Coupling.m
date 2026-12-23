function OUT = Plot_CompBack100_Pooled_IT_Preference_Noise_Coupling(varargin)
% Pool monkey- and crocodile-preferring IT sites in the RF-animal comparison.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(scriptDir)));
cfg = config();
p = inputParser;
addParameter(p,'InputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'BootstrapSamples',5000);
addParameter(p,'RandomSeed',241002);
parse(p,varargin{:});
opt = p.Results;
stem = 'comp_back100_IT_preference_sitepair_noise_coupling_300_500ms';
pairFile = fullfile(char(opt.InputRoot),'metadata',[stem '_pairs.csv']);
assert(isfile(pairFile),'Run the site-pair noise-coupling analysis first.');
T = readtable(pairFile);
areas = ["V1";"V4"];
summaryRows = cell(2,1);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(opt.RandomSeed,'twister');
for a = 1:2
    rows = string(T.area)==areas(a);
    P = T(rows,:);
    lowerSites = unique(P.lowerSite,'stable');
    itSites = unique(P.itSite,'stable');
    nLower = numel(lowerSites);
    nIT = numel(itSites);
    assert(height(P)==nLower*nIT && nIT==20 && ...
        all(ismember(string(P.itPreference),["monkey" "crocodile"])), ...
        'The area-by-IT site-pair grid or IT cohort changed.');
    [~,lowerIndex] = ismember(P.lowerSite,lowerSites);
    [~,itIndex] = ismember(P.itSite,itSites);
    preferred = nan(nLower,nIT);
    other = nan(nLower,nIT);
    for k = 1:height(P)
        values = [P.zMatchUnattended(k) P.zMatchAttended(k) ...
            P.zOtherUnattended(k) P.zOtherAttended(k)];
        if all(isfinite(values))
            preferred(lowerIndex(k),itIndex(k)) = mean(values(1:2));
            other(lowerIndex(k),itIndex(k)) = mean(values(3:4));
        end
    end
    valid = isfinite(preferred) & isfinite(other);
    assert(nnz(valid)>100 && isequal(valid,isfinite(preferred)), ...
        'Too few paired site-pair correlations.');
    difference = preferred-other;
    observed = [mean(preferred(valid)) mean(other(valid)) ...
        mean(difference(valid))];
    bootstrap = nan(opt.BootstrapSamples,3);
    for b = 1:opt.BootstrapSamples
        lowerDraw = randi(nLower,nLower,1);
        itDraw = randi(nIT,nIT,1);
        prefDraw = preferred(lowerDraw,itDraw);
        otherDraw = other(lowerDraw,itDraw);
        use = isfinite(prefDraw) & isfinite(otherDraw);
        if any(use(:))
            bootstrap(b,:) = [mean(prefDraw(use)) mean(otherDraw(use)) ...
                mean(prefDraw(use)-otherDraw(use))];
        end
    end
    ci = prctile(bootstrap,[2.5 97.5],1);
    summaryRows{a} = table(areas(a),nLower,nIT,nnz(valid), ...
        observed(1),ci(1,1),ci(2,1), ...
        observed(2),ci(1,2),ci(2,2), ...
        observed(3),ci(1,3),ci(2,3), ...
        'VariableNames',{'area','nLowerSites','nITSites','nSitePairs', ...
        'rfOnPreferredFisherZ','preferredCiLow','preferredCiHigh', ...
        'rfOnOtherFisherZ','otherCiLow','otherCiHigh', ...
        'pairedDifferenceFisherZ','differenceCiLow','differenceCiHigh'});
end
summary = vertcat(summaryRows{:});
OUT = struct();
OUT.summary = summary;
OUT.description = ['Equal weight per IT site and lower-area site pair. ' ...
    'Within each site pair, average Fisher-z correlations across RF ' ...
    'attended and RF unattended, then pool all IT preferences. ' ...
    'Intervals resample lower-area and IT sites independently.'];
OUT.caveat = ['The IT cohort contains 16 monkey-preferring and four ' ...
    'crocodile-preferring sites. Two-way site bootstrap does not resample ' ...
    'quartets, and IT preference was selected on these same trials.'];
OUT.sourcePairFile = pairFile;
OUT.options = opt;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
if ~isfolder(metadataDir); mkdir(metadataDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
outStem = [stem '_pooled_preferred_vs_other'];
OUT.resultFile = fullfile(metadataDir,[outStem '.mat']);
OUT.summaryFile = fullfile(metadataDir,[outStem '.csv']);
OUT.figureFile = fullfile(figureDir,[outStem '.png']);
writetable(summary,OUT.summaryFile);
h = figure('Visible','off','Color','w','Position',[50 50 950 540]);
hold on;
preferredHandle = plot(nan,nan,'o','MarkerFaceColor',[0.76 0.25 0.19], ...
    'MarkerEdgeColor',[0.76 0.25 0.19],'MarkerSize',10);
otherHandle = plot(nan,nan,'o','MarkerFaceColor',[0.35 0.42 0.48], ...
    'MarkerEdgeColor',[0.35 0.42 0.48],'MarkerSize',10);
for a = 1:2
    x = [a-0.12 a+0.12];
    y = [summary.rfOnPreferredFisherZ(a) summary.rfOnOtherFisherZ(a)];
    low = [summary.preferredCiLow(a) summary.otherCiLow(a)];
    high = [summary.preferredCiHigh(a) summary.otherCiHigh(a)];
    plot(x,y,'-','Color',[0.58 0.58 0.58],'LineWidth',1.5);
    for condition = 1:2
        color = [0.76 0.25 0.19];
        if condition==2; color = [0.35 0.42 0.48]; end
        plot([x(condition) x(condition)],[low(condition) high(condition)], ...
            '-','Color',color,'LineWidth',2.5);
        plot(x(condition),y(condition),'o','MarkerFaceColor',color, ...
            'MarkerEdgeColor',color,'MarkerSize',10);
    end
    label = sprintf('Delta z = %+.3f [%+.3f, %+.3f]', ...
        summary.pairedDifferenceFisherZ(a), ...
        summary.differenceCiLow(a),summary.differenceCiHigh(a));
    text(a,0.02+(a-1)*0.02,label, ...
        'HorizontalAlignment','center','FontSize',10);
end
yline(0,':','Color',[0.35 0.35 0.35]);
xlim([0.5 2.5]); xticks(1:2); xticklabels({'V1-IT','V4-IT'});
ylabel('Mean site-pair noise correlation (Fisher z)');
title({'CompBack100 | RF on IT-preferred versus other animal', ...
    '300-500 ms; 16 monkey- and 4 crocodile-preferring IT sites'});
legend([preferredHandle otherHandle], ...
    {'RF on preferred animal','RF on other animal'}, ...
    'Location','northwest');
grid on;
print(h,OUT.figureFile,'-dpng','-r200');
close(h);
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
end
