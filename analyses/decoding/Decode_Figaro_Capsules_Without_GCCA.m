function [OUT, inputs] = Decode_Figaro_Capsules_Without_GCCA(outputDir, maxComponents, nRandom, fitWindow)
% In-sample ablation of Figaro's late joint GCCA subspace, with fixed decoders.
% The readouts mode returns the underlying inputs without fitting or exporting.
cfg = config();
inputs = [];
if nargin < 2 || isempty(maxComponents); maxComponents = 30; end
validateattributes(maxComponents, {'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
if nargin < 3 || isempty(nRandom); nRandom = 0; end
validateattributes(nRandom, {'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
if nargin < 4 || isempty(fitWindow); fitWindow = 'late'; end
fitWindow = validatestring(fitWindow, {'late','prestimulus','readouts'});
if nargin < 1 || isempty(outputDir)
    folder = sprintf('figaro_capsule_gcca_ablation_K%d', maxComponents);
    if nRandom > 0; folder = sprintf('%s_random%d', folder, nRandom); end
    if strcmp(fitWindow, 'prestimulus'); folder = [folder '_prestimulus']; end
    outputDir = fullfile(cfg.repoRoot, 'tmp', folder);
end
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'), ...
    fullfile(cfg.repoRoot, 'core', 'snr'));
window = [300 500];
areas = {'V1','V4','IT'};
[decoders, correction, sources] = loadReadouts(cfg, window);

folder = fullfile(cfg.dataRoot, 'Figaro');
info = load(fullfile(folder, 'ObjAtt_lines_MUA_trials.mat'), 'ALLMAT', 'tb');
day = double(info.ALLMAT(:,10));
stim = double(info.ALLMAT(:,1));
positive = info.ALLMAT(:,9) == 1;
allTrial = [];
trial = decoders{1}.trial;
allSites = [];
for k = 1:numel(decoders)
    D = decoders{k};
    assert(all(positive(D.trial)) && isequal(stim(D.trial), D.stimulus));
    allTrial = union(allTrial, D.trial);
    trial = intersect(trial, D.trial);
    allSites = union(allSites, D.sites);
end
[~, ~, id] = unique([day(trial) stim(trial)], 'rows');
counts = accumarray(id, 1);
trial = trial(counts(id) >= 2);
[groups, ~, group] = unique([day(trial) stim(trial)], 'rows');
[~, common] = ismember(trial, allTrial);
bad = site_session_exclusions('F');
assert(~any(ismember(bad.siteGlobal, allSites) & ismember(bad.day, day(trial))), ...
    'An included site was marked bad on a shared recording day.');

samples = find(info.tb >= window(1) & info.tb <= window(2));
assert(~isempty(samples));
fprintf('Reading %d Figaro trials at %d sites.\n', numel(allTrial), numel(allSites));
X = read_capsule_trial_means(fullfile(folder, 'ObjAtt_lines_normMUA.mat'), ...
    allSites, allTrial, samples);

% Apply the same site/day correction as the archived Figaro IT decoders.
itSites = union(decoders{1,3}.sites, decoders{2,3}.sites);
[found, itCol] = ismember(itSites, allSites);
assert(all(found));
[found, corrCol] = ismember(day(allTrial), correction.dayIds);
assert(all(found));
X(:,itCol) = X(:,itCol) .* double(correction.factor(itSites,corrCol))';
assert(all(isfinite(X(:))));

% Fix the ridge at the Nilson value; no tuning to Figaro decoding accuracy.
nilson = load(fullfile(cfg.resultsDir, ...
    'Communication_subspace_ridge_GCCA_V1_V4_IT_300to500ms_K10_N.mat'), 'OUT');
ridge = nilson.OUT.finalRidge;
standardized = cell(1,3);
areaSites = cell(1,3);
gccaScale = cell(1,3);
centered = cell(2,3);
state = cell(2,3);
quartet = [];
for a = 1:3
    A = decoders{1,a};
    C = decoders{2,a};
    sites = union(A.sites, C.sites);
    if a < 3; assert(isequal(sites, A.sites, C.sites)); end
    [~, cols] = ismember(sites, allSites);
    Xarea = X(:,cols);
    commonX = Xarea(common,:);
    residual = commonX - groupMean(commonX, group, group);
    scale = std(residual, 0, 1);
    assert(all(isfinite(scale) & scale > 0));
    standardized{a} = (residual - mean(residual, 1)) ./ scale;
    areaSites{a} = sites;
    gccaScale{a} = scale;
    for k = 1:2
        D = decoders{k,a};
        [found, rows] = ismember(trial, D.trial);
        assert(all(found));
        if isempty(quartet); quartet = D.quartet(rows); end
        assert(isequal(quartet, D.quartet(rows)));
        [centered{k,a}, state{k,a}] = prepareReadout(D, allTrial, ...
            rows, sites, Xarea, scale);
    end
end
if strcmp(fitWindow, 'readouts')
    OUT = struct('trial',trial, 'quartet',quartet, 'responseWindow',window);
    inputs = struct('sites',{areaSites}, 'models',{state}, 'late',{standardized});
    return;
end
if strcmp(fitWindow, 'prestimulus')
    [coefficient, eigenvalue, prestimulus] = fit_capsule_prestimulus_gcca( ...
        folder, 10, trial, areaSites, gccaScale, ridge, maxComponents, correction);
    assert(isequal(prestimulus.day, day(trial)));
    fitDescription = 'Joint ridge MAXVAR-GCCA on block-centered prestimulus activity. ';
else
    [coefficient, eigenvalue] = fit_capsule_ridge_gcca(standardized, ridge, maxComponents);
    prestimulus = [];
    fitDescription = ['Joint ridge MAXVAR-GCCA on exact stimulus-by-recording-block ' ...
        'residuals, at least two matched repetitions per group. '];
end
OUT = struct('monkey','Figaro', 'responseWindow',window, ...
    'sampledWindow',info.tb(samples([1 end])), 'trial',trial, ...
    'stimulus',stim(trial), 'day',day(trial), 'quartet',quartet, ...
    'groups',groups, 'nRandom',nRandom, 'randomSeed',281126, 'ridge',ridge, ...
    'eigenvalue',eigenvalue, 'decoderFiles',{sources}, ...
    'fitWindow',fitWindow, 'prestimulus',prestimulus);
OUT.method = [fitDescription 'Remove the span ' ...
    'from quartet-centered responses before alignment. Fixed original ' ...
    'decoder fits; missing channel weights are zero in the union site space.'];
OUT.summary = table();
removed = (0:maxComponents)';
fprintf('%d shared trials across %d stimulus/block groups and %d quartets.\n', ...
    numel(trial), size(groups,1), numel(unique(quartet)));
for a = 1:3
    [basis, R] = qr(coefficient{a}, 0);
    assert(rank(R) == maxComponents);
    [aAccuracy, aScore] = projectReadout(centered{1,a}, state{1,a}, basis);
    [cAccuracy, cScore] = projectReadout(centered{2,a}, state{2,a}, basis);
    aLoss = aAccuracy(1) - aAccuracy;
    cLoss = cAccuracy(1) - cAccuracy;
    name = areas{a};
    OUT.(name) = struct('sites',areaSites{a}, 'attentionSites',decoders{1,a}.sites, ...
        'colorSites',decoders{2,a}.sites, 'attentionScore',aScore, 'colorScore',cScore, ...
        'attentionLabel',state{1,a}.label, 'colorLabel',state{2,a}.label, ...
        'basis',basis, 'gccaScale',gccaScale{a}, ...
        'reconstructionError',[state{1,a}.error state{2,a}.error]);
    rows = table(repmat({name}, numel(removed), 1), removed, ...
        100 * aAccuracy(:), 100 * cAccuracy(:), ...
        100 * aLoss(:), 100 * cLoss(:), 100 * (aLoss(:) - cLoss(:)), ...
        'VariableNames', {'Area','ComponentsRemoved','AttentionAccuracyPct', ...
        'ColorAccuracyPct','AttentionLossPP','ColorLossPP','ExcessAttentionLossPP'});
    if nRandom > 0
        [rows, aRandom, cRandom] = capsule_gcca_random_control(rows, ...
            state{1,a}, state{2,a}, quartet, nRandom, OUT.randomSeed + a);
        OUT.(name).randomAttentionAccuracy = aRandom;
        OUT.(name).randomColorAccuracy = cRandom;
    end
    OUT.summary = [OUT.summary; rows];
    fprintf('%s: %d sites; reconstruction errors %.3g, %.3g; %d-component loss %.2f, %.2f pp.\n', ...
        name, numel(areaSites{a}), OUT.(name).reconstructionError, ...
        maxComponents, rows.AttentionLossPP(end), rows.ColorLossPP(end));
end
if ~isfolder(outputDir); mkdir(outputDir); end
stem = fullfile(outputDir, 'Figaro_capsules_GCCA_ablation');
writetable(OUT.summary, [stem '.csv']);
save([stem '.mat'], 'OUT');
fig = plot_capsule_gcca_ablation(OUT, areas, 'Figaro');
print(fig, [stem '.png'], '-dpng', '-r175');
print(fig, [stem '.svg'], '-dsvg', '-painters');
close(fig);
end

function [decoders, correction, files] = loadReadouts(cfg, window)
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
D = cellfun(@(f) load(f, 'OUT'), files, 'UniformOutput', false);
assert(all(cellfun(@(s) isequal(s.OUT.responseWindow, window), D)));
assert(D{3}.OUT.absPeakCorrected && D{4}.OUT.absPeakCorrected);
assert(strcmpi(D{3}.OUT.alignmentMode, 'rfRole'));
assert(isequal(D{3}.OUT.days(:)', [1 2 3], D{4}.OUT.days(:)'));
legacy = load(fullfile(cfg.resultsDir, ...
    'Attention_decoder_Figaro_capsules_snr0p5_minSites1_F.mat'), 'OUT');
K = load(fullfile(cfg.resultsDir, 'Capsule_abspeak_normalization', ...
    'ObjAtt_lines_abspeak_factors_Figaro.mat'), 'C');
correction = K.C;
decoders = cell(2,3);
regions = {'V1','V4'};
for a = 1:2
    name = regions{a};
    A = D{1}.OUT.(name);
    C = D{2}.OUT.(name);
    F = legacy.OUT.(name);
    [found, loc] = ismember(C.siteIndexGlobal(:), F.globalSites);
    assert(all(found));
    decoders{1,a} = readout(A.trialIndex, A.trialStimulus, A.trialQuartet, ...
        A.sites, 2 * double(A.trialLabel) - 1, [], A.spontaneousSD, ...
        A.baseline, A.signByQuartet(:,A.trialQuartet)', ...
        A.weights, A.intercept, A.trialScore, true);
    decoders{2,a} = readout(C.trialIndex, C.stimulus, C.quartet, ...
        C.siteIndexGlobal, C.classLabel, C.targetColor, F.responseScale(loc), ...
        F.baseline(loc), C.classLabel(:) .* C.colorRole .* C.availability, ...
        C.finalCoefficient, C.finalIntercept, C.finalClassScore, false);
end
A = D{3}.OUT.IT;
C = D{4}.OUT.IT;
[colorSD, colorBaseline] = colorITNormalization(cfg, C.siteIndexGlobal, correction);
decoders{1,3} = readout(A.trialIndex, A.stimulus, A.quartet, A.siteIndexGlobal, ...
    A.classLabel, [], A.spontaneousSD, zeros(size(A.spontaneousSD)), ...
    A.fullDataAlignmentByQuartetSite(A.quartet,:), ...
    A.finalCoefficient, A.finalIntercept, A.finalClassScore, false);
decoders{2,3} = readout(C.trialIndex, C.stimulus, C.quartet, C.siteIndexGlobal, ...
    C.classLabel, C.targetColor, colorSD, colorBaseline, ...
    C.fullDataAlignmentByQuartetSite(C.quartet,:), ...
    C.finalCoefficient, C.finalIntercept, C.finalClassScore, false);
end

function [scale, baseline] = colorITNormalization(cfg, sites, correction)
% Use a scratch copy to keep the original day-split cache read-only.
scratch = tempname;
mkdir(scratch);
cleanup = onCleanup(@() rmdir(scratch, 's')); %#ok<NASGU>
cache = 'SNR_capsules_F_d12_daySplit_F.mat';
copyfile(fullfile(cfg.resultsDir, cache), fullfile(scratch, cache));
localCfg = cfg;
localCfg.resultsDir = scratch;
R = load_capsules_struct_exclusion_aware(fullfile(cfg.resultsDir, ...
    'SNR_capsules_F_d12.mat'), 'F', 'cfg',localCfg, 'sessions',[1 2 3], ...
    'dayCol',10, 'expectedMaxStim',216, 'ApplySessionExclusions',false, ...
    'AbsPeakCorrection',correction);
G = load(fullfile(fileparts(cfg.resultsRoot), 'Figaro files', ...
    'Tall_IT_lines_F.mat'), 'Tall_IT', 'RFrange');
itCounts = R.nTrials(G.RFrange,:);
assert(all(itCounts == itCounts(1,:), 'all'));
R.nTrials = itCounts(1,:)';
S = compute_snr_per_color_region(R, G.Tall_IT, G.RFrange);
[found, loc] = ismember(sites(:), G.RFrange(:));
assert(all(found));
scale = S.sdSpont(loc);
baseline = S.muSpont(loc);
end

function D = readout(trial, stimulus, quartet, sites, label, targetColor, ...
        scale, offset, align, weight, intercept, score, roundToSingle)
D = struct('trial',double(trial(:)), 'stimulus',double(stimulus(:)), ...
    'quartet',double(quartet(:)), 'sites',double(sites(:)), ...
    'label',double(label(:)), 'targetColor',double(targetColor(:)), ...
    'scale',double(scale(:)'), 'offset',double(offset(:)'), 'align',double(align), ...
    'weight',double(weight(:)'), 'intercept',double(intercept), ...
    'score',double(score(:)), 'roundToSingle',roundToSingle);
assert(all(isfinite(D.scale) & D.scale > 0));
end

function [Z, M] = prepareReadout(D, allTrial, rows, sites, X, scale)
[found, read] = ismember(D.trial, allTrial);
assert(all(found));
[found, col] = ismember(D.sites, sites);
assert(all(found));
raw = X(read,:);
Z = raw - decoderCenter(raw, D);
N = (raw(:,col) - D.offset) ./ D.scale;
if D.roundToSingle; N = single(N); end
NC = double(N) - decoderCenter(N, D);
Z(:,col) = NC .* D.scale;
baseline = sum(NC .* D.align .* D.weight, 2) + D.intercept;
M.error = max(abs(D.score - baseline));
assert(M.error < 1e-5, 'Original decoder scores did not reproduce: error %.3g.', M.error);
Z = Z(rows,:) ./ scale;
M.Z = Z;
M.weights = zeros(numel(rows), numel(sites));
M.weights(:,col) = D.align(rows,:) .* D.weight ./ D.scale .* scale(col);
M.score = baseline(rows);
M.label = D.label(rows);
end

function center = decoderCenter(X, D)
if isempty(D.targetColor)
    center = groupMean(X, D.quartet, D.quartet);
else
    base = 4 * (D.quartet - 1);
    group = base + 2 * (D.label == 1) + (D.targetColor == 1) + 1;
    center = zeros(size(X));
    for k = 1:4
        center = center + groupMean(X, group, base + k) / 4;
    end
end
end

function result = groupMean(X, group, select)
result = zeros(numel(select), size(X, 2));
for k = unique(select(:))'
    use = group == k;
    assert(any(use));
    mask = select == k;
    result(mask,:) = repmat(mean(X(use,:), 1), nnz(mask), 1);
end
end

function [accuracy, scores] = projectReadout(Z, M, basis)
contribution = (Z * basis) .* (M.weights * basis);
scores = M.score - [zeros(size(M.score)), cumsum(contribution, 2)];
projected = Z - (Z * basis) * basis';
assert(max(abs(M.score + sum((projected - Z) .* M.weights, 2) ...
    - scores(:,end))) < 1e-9);
assert(isequal(unique(M.label), [-1;1]));
accuracy = 0.5 * (mean(scores(M.label == 1,:) >= 0, 1) + ...
    mean(scores(M.label == -1,:) < 0, 1));
end
