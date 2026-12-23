function OUT = Correlate_Figaro_Capsule_Decoder_Noise(outputDir, monkey, readoutOnly, revisedV1V4Files)
% Compare fixed late capsule readouts; default Figaro, optional Nilson ('N').
cfg = config();
if nargin < 2; monkey = 'F'; end
if nargin < 3; readoutOnly = false; end
assert(ismember(monkey, {'F','N'}));
if monkey == 'F'
    name = 'Figaro'; folder = name; dayCol = 10; nStim = 216;
    days = [1 2 3];
else
    name = 'Nilson'; folder = 'Mr Nilson'; dayCol = 11; nStim = 384;
    days = [1 2];
end
stem = [lower(name) '_capsule_decoder_noise'];
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(cfg.repoRoot, 'tmp', stem);
end
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'), ...
    fullfile(cfg.repoRoot, 'core', 'snr'));
excludedSites = analysis_excluded_sites(monkey);
if monkey == 'F'
files = {
    fullfile(cfg.resultsRoot, 'FigaroDecoderCrossover', ...
        'figaro_capsules_elastic_net_best_quartet_IT_snr0p5.mat')
    fullfile(cfg.resultsDir, ['Color_configuration_decoder_elastic_net_CV_' ...
        'V1_V4_quartetCentered_FigaroSNR0p5_minSites1_F.mat'])
    fullfile(cfg.resultsDir, ['Attention_decoder_elastic_net_CV_IT_combined_' ...
        'nearestCurve_ITfunctional_F_fixedCandidates_rfRoleOnly_days123_absPeak.mat'])
    fullfile(cfg.resultsDir, ['Color_configuration_decoder_elastic_net_CV_' ...
        'IT_combined_ITfunctional_F_absPeak_fixedSites.mat'])
    };
    legacyFile = fullfile(cfg.resultsDir, ...
        'Attention_decoder_Figaro_capsules_snr0p5_minSites1_F.mat');
    geometryDir = fullfile(fileparts(cfg.resultsRoot), 'Figaro files');
    summaryDir = cfg.resultsDir;
else
    files = {
        fullfile(cfg.resultsDir, ...
            'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat')
        fullfile(cfg.resultsDir, ['Color_configuration_decoder_elastic_net_CV_' ...
            'V1_V4_quartetCentered_minSites20_N.mat'])
        fullfile(cfg.resultsDir, ['Attention_decoder_elastic_net_CV_IT_combined_' ...
            'nearestCurve_ITfunctional_N_fixedCandidates_rfRoleOnly_absPeak.mat'])
        fullfile(cfg.resultsDir, ['Color_configuration_decoder_elastic_net_CV_' ...
            'IT_combined_ITfunctional_N_absPeak_fixedSites.mat'])
        };
    legacyFile = fullfile(cfg.resultsDir, ...
        'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
    geometryDir = cfg.matDir;
    summaryDir = cfg.matDir;
end
if nargin >= 4 && ~isempty(revisedV1V4Files)
    assert(iscellstr(revisedV1V4Files) && numel(revisedV1V4Files)==2, ...
        'Provide the V1/V4 attention and color refits, in that order.');
    files(1:2) = revisedV1V4Files(:);
end
D = cellfun(@(f) load(f, 'OUT'), files, 'UniformOutput', false);
for k = 1:4; assert(isequal(D{k}.OUT.responseWindow, [300 500])); end
if monkey=='F'
    assert(~any(ismember(D{1}.OUT.V1.sites,excludedSites)) && ...
        ~any(ismember(D{2}.OUT.V1.siteIndexGlobal,excludedSites)), ...
        'The saved Figaro V1 readouts still use excluded sites. Supply refitted readout files.');
end
legacy = load(legacyFile, 'OUT');
C = load(fullfile(cfg.resultsDir, 'Capsule_abspeak_normalization', ...
    ['ObjAtt_lines_abspeak_factors_' name '.mat']), 'C');
G = load(fullfile(geometryDir, ['Tall_IT_lines_' monkey '.mat']), ...
    'Tall_IT', 'RFrange');
summaryFile = fullfile(summaryDir, ['SNR_capsules_' monkey '_d12.mat']);
% The attention decoder's SNR reference always uses days 1 and 2.
itDays = {[1 2], days};
itScale = cell(1, 2);
cacheName = sprintf('SNR_capsules_%s_d12_daySplit_%s.mat', monkey, monkey);
reference = load(fullfile(cfg.resultsDir, cacheName), 'Split', 'meta');
scratch = tempname;
mkdir(scratch);
removeScratch = onCleanup(@() rmdir(scratch, 's'));
localCfg = cfg;
localCfg.resultsDir = scratch;
for k = 1:2
    [hasReference, ix] = ismember(itDays{k}, reference.meta.sessions);
    if all(hasReference)
        Split = reference.Split(ix);
        meta = reference.meta;
        meta.sessions = itDays{k};
        save(fullfile(scratch, cacheName), 'Split', 'meta', '-v7.3');
    end
    R = load_capsules_struct_exclusion_aware(summaryFile, monkey, ...
        'cfg', localCfg, 'sessions', itDays{k}, 'dayCol', dayCol, ...
        'expectedMaxStim', nStim, 'ApplySessionExclusions', false, ...
        'AbsPeakCorrection', C.C);
    itCounts = R.nTrials(G.RFrange,:);
    assert(all(all(itCounts == itCounts(1,:))));
    R.nTrials = itCounts(1,:)';
    S = compute_snr_per_color_region(R, G.Tall_IT, G.RFrange);
    itScale{k} = double(S.sdSpont(:));
end

areas = {'V1', 'V4', 'IT'};
readout = cell(2, 3);
for a = 1:2
    area = areas{a};
    A = D{1}.OUT.(area);
    source = legacy.OUT.(area);
    if monkey == 'F'
        readout{1,a} = defineReadout(A.trialIndex, A.trialStimulus, ...
            A.trialQuartet, A.sites, A.weights, A.spontaneousSD, ...
            A.signByQuartet(:, A.trialQuartet)', A.trialScore);
    else
        [found, loc] = ismember(A.siteIndexGlobal(:), source.siteIndexGlobal);
        [foundTrial, rows] = ismember(A.trialIndex(:), source.trialIndex);
        assert(all(found) && all(foundTrial));
        assert(isequal(A.stimulus(:), source.stimulus(rows)) && ...
            isequal(A.quartet(:), source.quartet(rows)));
        readout{1,a} = defineReadout(A.trialIndex, A.stimulus, ...
            A.quartet, A.siteIndexGlobal, A.finalCoefficient, ...
            source.responseScale(A.siteIndexLocal), ...
            source.canonicalSign(rows,loc) .* source.availability(rows,loc), ...
            A.finalClassScore);
    end
    B = D{2}.OUT.(area);
    if monkey == 'F'
        [found, loc] = ismember(B.siteIndexGlobal(:), source.globalSites);
        assert(all(found));
    else
        loc = B.siteIndexLocal;
    end
    alignment = B.classLabel(:) .* B.colorRole .* B.availability;
    readout{2,a} = defineReadout(B.trialIndex, B.stimulus, B.quartet, ...
        B.siteIndexGlobal, B.finalCoefficient, ...
        source.responseScale(loc), alignment, B.finalClassScore);
end
for k = 1:2
    I = D{2+k}.OUT.IT;
    assert(D{2+k}.OUT.absPeakCorrected);
    [found, loc] = ismember(double(I.siteIndexGlobal(:)), double(G.RFrange(:)));
    assert(all(found) && isequal(loc, double(I.siteIndexLocal(:))));
    readout{k,3} = defineReadout(I.trialIndex, I.stimulus, I.quartet, ...
        I.siteIndexGlobal, I.finalCoefficient, itScale{k}(loc), ...
        I.fullDataAlignmentByQuartetSite(I.quartet, :), I.finalClassScore);
end
readout = [readout(1,:), readout(2,:)];
if readoutOnly
    labels = cell(1,6);
    for a = 1:3
        if a==3
            labels{a} = D{3}.OUT.IT.classLabel;
            labels{a+3} = D{4}.OUT.IT.classLabel;
        else
            region = areas{a};
            attention = D{1}.OUT.(region);
            if monkey=='F'
                labels{a} = 2*double(attention.trialLabel(:))-1;
            else
                labels{a} = attention.classLabel;
            end
            labels{a+3} = D{2}.OUT.(region).classLabel;
        end
    end
    for k=1:6
        readout{k}.classLabel = double(labels{k}(:));
        assert(numel(readout{k}.classLabel)==numel(readout{k}.trial));
    end
    excluded = site_session_exclusions(monkey);
    OUT = struct('monkey',monkey,'folder',folder,'dataRoot',cfg.dataRoot, ...
        'readouts',{readout},'areas',{areas},'dayCol',dayCol,'files',{files}, ...
        'itCorrectionDay',C.C.dayIds,'itCorrection',C.C.factor, ...
        'excludedSite',excluded.siteGlobal,'excludedDay',excluded.day);
    if ~isfolder(outputDir); mkdir(outputDir); end
    save(fullfile(outputDir,['capsule_latency_readouts_' monkey '.mat']),'OUT','-v7');
    return
end
trial = readout{1}.trial;
for k = 2:6
    trial = intersect(trial, readout{k}.trial);
end
dataDir = fullfile(cfg.dataRoot, folder);
info = load(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'), 'ALLMAT', 'tb');
m = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
assert(size(m, 'normMUA', 2) == size(info.ALLMAT, 1));
assert(all(info.ALLMAT(trial,9) == 1));
stimulus = double(info.ALLMAT(trial,1));
day = double(info.ALLMAT(trial,dayCol));
assert(isequal(unique(day)', days));
[~, ~, group] = unique([day stimulus], 'rows');
counts = accumarray(group, 1);
keep = counts(group) >= 2;
trial = trial(keep);
stimulus = stimulus(keep);
day = day(keep);
[groups, ~, group] = unique([day stimulus], 'rows');
counts = accumarray(group, 1);
assert(all(counts >= 2));
rowsByGroup = accumarray(group, (1:numel(group))', [], @(x) {x});

tb = double(info.tb(:));
samples = {find(tb >= 300 & tb <= 500), find(tb >= -200 & tb < 0)};
assert(all(cellfun(@numel, samples) >= 200));
sites = unique(vertcatSites(readout));
means = readMeans(m, sites, trial, samples);
scores = nan(numel(trial), 6, 2);
reconError = nan(1, 6);
quartet = [];
bad = site_session_exclusions(monkey);
excludedSiteDays = zeros(1,6);
for k = 1:6
    A = readout{k};
    [found, rows] = ismember(trial, A.trial);
    assert(all(found) && isequal(A.stimulus(rows), stimulus));
    if isempty(quartet); quartet = A.quartet(rows); end
    assert(isequal(A.quartet(rows), quartet));
    [constantGroups, first] = unique(group);
    assert(numel(constantGroups) == numel(rowsByGroup));
    alignment = A.alignment(rows,:);
    assert(isequal(alignment, alignment(first(group),:)), ...
        'Alignment varies within an exact stimulus/block.');
    [found, loc] = ismember(A.sites, sites);
    assert(all(found));
    active = A.weight ~= 0;
    useSite = true(numel(day), numel(A.sites));
    for b = 1:height(bad)
        drop = A.sites == bad.siteGlobal(b) & active;
        if any(day == bad.day(b)) && any(drop)
            useSite(day == bad.day(b),drop) = false;
            excludedSiteDays(k) = excludedSiteDays(k) + 1;
        end
    end
    scale = A.scale';
    factor = ones(numel(trial), numel(A.sites));
    if ismember(k, [3 6])
        [found, idx] = ismember(day, C.C.dayIds);
        assert(all(found));
        factor = double(C.C.factor(A.sites, idx))';
    end
    for w = 1:2
        response = (means(:,loc,w) .* factor) ./ scale;
        features = response .* alignment;
        if w == 1
            original = centerGroups(features * A.weight, group, counts);
        end
        features(~useSite) = 0;
        score = features * A.weight;
        scores(:,k,w) = centerGroups(score, group, counts);
    end
    target = centerGroups(A.late(rows), group, counts);
    reconError(k) = max(abs(original - target));
    fprintf('%s readout %d: %d active, late reconstruction error %.3g\n', ...
        areas{mod(k-1,3)+1}, k, nnz(active), reconError(k));
    assert(reconError(k) < 1e-4, 'Late score reconstruction failed.');
end
assert(all(isfinite(scores(:))));
for w = 1:2
    for k = 1:6
        assert(max(abs(accumarray(group, scores(:,k,w)))) < 1e-8);
    end
end

% Within-group permutations preserve the grouping used for mean removal.
rngState = rng;
restoreRng = onCleanup(@() rng(rngState));
rng(281126, 'twister');
nPerm = 4999;
perm = zeros(numel(trial), nPerm);
for k = 1:numel(rowsByGroup)
    ix = rowsByGroup{k};
    [~, order] = sort(rand(numel(ix), nPerm), 1);
    perm(ix,:) = reshape(ix(order), numel(ix), nPerm);
end
windowLabel = {'Late 300-500 ms', 'Prestimulus -200-0 ms'};
labels = {'A_V1','A_V4','A_IT','C_V1','C_V4','C_IT'};
correlations = nan(6,6,2);
pValues = nan(6,6,2);
summary = table();
for w = 1:2
    X = scores(:,:,w);
    X = X ./ sqrt(sum(X.^2,1));
    correlations(:,:,w) = X' * X;
    for j = 2:6
        shuffled = reshape(X(perm(:),j), size(perm));
        null = X(:,1:j-1)' * shuffled;
        pValues(1:j-1,j,w) = (1 + sum(abs(null) >= ...
            abs(correlations(1:j-1,j,w)),2)) / (nPerm+1);
    end
    for j = 2:6
        for i = 1:j-1
            pv = pValues(i,j,w);
            pValues(j,i,w) = pv;
            row = table(string(windowLabel{w}), string(labels{i}), ...
                string(labels{j}), correlations(i,j,w), pv, ...
                'VariableNames', {'Window','Decoder1','Decoder2','PearsonR','PermutationP'});
            summary = [summary; row]; %#ok<AGROW>
        end
    end
end
OUT = struct('trial',trial,'stimulus',stimulus,'day',day,'quartet',quartet, ...
    'groups',groups,'counts',counts,'readoutFiles',{files}, ...
    'scores',scores,'correlations',correlations,'pValues',pValues, ...
    'numberOfPermutations',nPerm,'windowLabels',{windowLabel}, ...
    'excludedSiteDays',excludedSiteDays,'monkey',name, ...
    'labels',{labels},'summary',summary,'reconstructionError',reconError, ...
    'sampledWindows',cell2mat(cellfun(@(ix) tb(ix([1 end]))', ...
    samples(:),'UniformOutput',false)));
if ~exist(outputDir, 'dir'); mkdir(outputDir); end
save(fullfile(outputDir, [stem '.mat']), 'OUT');
writetable(summary, fullfile(outputDir, [stem '.csv']));
makeFigure(OUT, areas, windowLabel, fullfile(outputDir,[stem '.png']));
fprintf('%d matched trials, %d stimulus x block groups; trials by block %s.\n', ...
    numel(trial), numel(counts), mat2str(accumarray(day,1)'));
disp(summary);
end

function A = defineReadout(trial, stimulus, quartet, sites, weight, scale, alignment, late)
A = struct('trial',double(trial(:)), 'stimulus',double(stimulus(:)), ...
    'quartet',double(quartet(:)), 'sites',double(sites(:)), ...
    'weight',double(weight(:)), 'scale',double(scale(:)), ...
    'alignment',double(alignment), 'late',double(late(:)));
assert(isequal(size(A.alignment), [numel(A.trial), numel(A.sites)]));
assert(numel(A.weight) == numel(A.sites) && ...
    numel(A.scale) == numel(A.sites) && all(isfinite(A.scale) & A.scale > 0));
end

function sites = vertcatSites(readout)
ids = cellfun(@(x) x.sites, readout, 'UniformOutput',false);
sites = vertcat(ids{:});
end

function data = readMeans(m, sites, trial, samples)
data = nan(numel(trial), numel(sites), numel(samples));
for start = 1:80:max(trial)
    range = start:min(start+79, max(trial));
    ix = find(trial >= range(1) & trial <= range(end));
    if isempty(ix); continue; end
    for w = 1:numel(samples)
        raw = m.normMUA(min(sites):max(sites), range, samples{w});
        chosen = raw(sites-min(sites)+1, trial(ix)-start+1, :);
        data(ix,:,w) = mean(double(chosen), 3, 'omitnan')';
    end
end
end

function centered = centerGroups(x, group, counts)
groupMean = accumarray(group, x) ./ counts;
centered = x - groupMean(group);
end

function makeFigure(OUT, areas, windowLabel, pngPath)
fig = figure('Visible','off','Color','w','Position',[80 80 1040 690]);
t = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
title(t, sprintf('%s capsules | decoder noise correlations | %d matched trials', ...
    OUT.monkey, numel(OUT.trial)), 'FontWeight','bold');
panelLabel = {'Attention x attention','Color x color','Attention rows x color columns'};
map = interp1([0 0.35 1], [0.99 0.84 0.22; 0.98 0.55 0.10; 0.75 0.04 0.10], ...
    linspace(0,1,256));
limit = max(0.55, max(max(abs(OUT.correlations(:,:,1)-eye(6)))));
limit = max(limit, max(max(abs(OUT.correlations(:,:,2)-eye(6)))));
for w = 1:2
    R = OUT.correlations(:,:,w);
    P = OUT.pValues(:,:,w);
    for k = 1:3
        ax = nexttile(t);
        hold(ax,'on');
        rows = 1:3;
        cols = 1:3;
        if k == 2; rows = 4:6; end
        if k >= 2; cols = 4:6; end
        for i = 1:3
            for j = 1:3
                fill = [1 1 1];
                ink = [0.08 0.10 0.12];
                shown = k == 3 || i > j;
                v = R(rows(i),cols(j));
                if shown
                    fill = [0.82 0.84 0.86];
                    if P(rows(i),cols(j)) < 0.05
                        fill = map(1+round(255*min(1,abs(v)/limit)),:);
                        if abs(v)/limit > 0.62; ink = [1 1 1]; end
                    end
                end
                rectangle(ax,'Position',[j-.5 i-.5 1 1], ...
                    'FaceColor',fill,'EdgeColor',[.87 .88 .89]);
                if shown
                    text(ax,j,i,sprintf('%.3f',v),'HorizontalAlignment','center', ...
                        'Color',ink,'FontSize',13,'FontWeight','bold');
                end
            end
        end
        axis(ax,'equal');
        axis(ax,[.5 3.5 .5 3.5]);
        set(ax,'YDir','reverse','XTick',1:3,'YTick',1:3, ...
            'XTickLabel',areas,'YTickLabel',areas,'TickLength',[0 0], ...
            'FontName','Calibri','FontSize',11);
        title(ax,{windowLabel{w}, panelLabel{k}},'FontSize',11);
        colormap(ax,map);
        caxis(ax,[0 limit]);
    end
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
xlabel(t, 'Fill: Pearson |r| at permutation p < 0.05 (uncorrected); grey otherwise', ...
    'FontName','Calibri');
print(fig, pngPath, '-dpng','-r160');
close(fig);
end
