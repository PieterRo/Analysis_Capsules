function OUT = Build_CompNat_RF_Visibility(varargin)
% Label the visible animal at each Nilson RF center for every comp_nat image.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'comp4'));
cfg = config();

parser = inputParser;
addParameter(parser, 'OutputRoot', fullfile(cfg.resultsRoot, 'CompNat'));
parse(parser, varargin{:});
metadataDir = fullfile(char(parser.Results.OutputRoot), 'metadata');

geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', 'temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp_nat_monkeyN_20220506_B1.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp_nat', ...
    'ObjAtt_Shapes_comp_nat_MUA_trials.mat');
rfFile = fullfile(cfg.matDir, 'THINGS_RF1s_N.mat');
stimulusDir = fullfile(cfg.extrasRoot, 'monkeyN', 'comp_nat');
assert(exist(geometryFile, 'file') == 2, 'Missing %s.', geometryFile);
assert(exist(sessionFile, 'file') == 2, 'Missing %s.', sessionFile);
assert(exist(trialFile, 'file') == 2, 'Missing %s.', trialFile);
assert(exist(rfFile, 'file') == 2, 'Missing %s.', rfFile);
assert(exist(stimulusDir, 'dir') == 7, 'Missing %s.', stimulusDir);

G = load(geometryFile, 'temp_figures');
S = load(sessionFile, 'ALLMAT', 'ALLCOORDS');
R = load(rfFile, 'all_centrex', 'all_centrey');
M = matfile(trialFile);
trialInfo = double(M.ALLMAT);
objects = {G.temp_figures.class1_complexity4, ...
    G.temp_figures.class2_complexity4};
nStimuli = size(S.ALLMAT, 1);
assert(nStimuli == 160 && ...
    all(max(abs(trialInfo(:,1:8) - ...
    S.ALLMAT(trialInfo(:,1),:)), [], 2) < 1e-9), ...
    'Neural trials do not match the May-6 stimulus definitions.');

xRF = double(R.all_centrex(:));
yRF = double(R.all_centrey(:));
nSites = numel(xRF);
assert(nSites == 1024 && numel(yRF) == nSites, ...
    'Expected 1,024 Nilson RF centers.');
inBounds = isfinite(xRF) & isfinite(yRF) & ...
    xRF >= -512 & xRF <= 512 & yRF >= -384 & yRF <= 384;

visibleClass = zeros(nSites, nStimuli, 'uint8');
onCrocodile = false(nSites, nStimuli / 2);
onMonkey = false(nSites, nStimuli / 2);
secondaryReflection = false(nStimuli / 2, 1);
reconstructionIoU = nan(nStimuli, 1);
for configuration = 1:nStimuli / 2
    odd = 2 * configuration - 1;
    even = odd + 1;
    row = S.ALLMAT(odd,:);
    pairedRow = S.ALLMAT(even,:);
    coordinates = S.ALLCOORDS.(sprintf('stim_%d', odd));
    pairedCoordinates = S.ALLCOORDS.(sprintf('stim_%d', even));
    assert(row(4) == 1 && pairedRow(4) == 2 && ...
        all(abs(row([2 3 5 6 7 8]) - pairedRow([2 3 5 6 7 8])) < 1e-9), ...
        'Stimuli %d-%d are not a foreground pair.', odd, even);
    assert(norm(double(coordinates.s - pairedCoordinates.s)) < 1e-5 && ...
        norm(double(coordinates.t_fig - pairedCoordinates.t_back)) < 1e-5 && ...
        norm(double(coordinates.t_back - pairedCoordinates.t_fig)) < 1e-5, ...
        'Stimuli %d-%d do not swap target coordinates.', odd, even);

    [transforms, info] = recover_comp4_object_transforms( ...
        objects, row, coordinates);
    secondaryReflection(configuration) = info.secondaryReflected;
    crocodileDisplay = apply_comp4_similarity( ...
        double([objects{1}.X(:), objects{1}.Y(:)]), transforms{1});
    monkeyDisplay = apply_comp4_similarity( ...
        double([objects{2}.X(:), objects{2}.Y(:)]), transforms{2});
    onCrocodile(:,configuration) = inBounds & ...
        inpolygon(xRF, yRF, crocodileDisplay(:,1), crocodileDisplay(:,2));
    onMonkey(:,configuration) = inBounds & ...
        inpolygon(xRF, yRF, monkeyDisplay(:,1), monkeyDisplay(:,2));

    imageSize = [768 1024];
    predictedMask = rasterizeDisplayPolygon( ...
        crocodileDisplay, imageSize) | ...
        rasterizeDisplayPolygon(monkeyDisplay, imageSize);
    for stimulus = [odd even]
        bitmap = imread(fullfile(stimulusDir, sprintf('%03d.bmp', stimulus)));
        observedMask = any(bitmap ~= 128, 3);
        assert(isequal(size(observedMask), imageSize), ...
            'Unexpected size for stimulus bitmap %d.', stimulus);
        reconstructionIoU(stimulus) = nnz(predictedMask & observedMask) / ...
            nnz(predictedMask | observedMask);
        assert(reconstructionIoU(stimulus) > 0.95, ...
            'Stimulus %d silhouette reconstruction is poor (IoU %.3f).', ...
            stimulus, reconstructionIoU(stimulus));
    end

    croc = onCrocodile(:,configuration);
    monkey = onMonkey(:,configuration);
    overlap = croc & monkey;
    oddVisible = zeros(nSites, 1, 'uint8');
    oddVisible(croc & ~monkey) = 1;
    oddVisible(monkey & ~croc) = 2;
    oddVisible(overlap) = uint8(3 - row(5));
    oddVisible(~inBounds) = 3;
    evenVisible = oddVisible;
    evenVisible(overlap) = uint8(row(5));
    visibleClass(:,odd) = oddVisible;
    visibleClass(:,even) = evenVisible;
end

OUT = struct();
OUT.description = ['Visible object at each RF center in the original May-6 ' ...
    'comp_nat images: 0 background, 1 crocodile, 2 monkey, 3 invalid RF. ' ...
    'Overlap is assigned to the foreground animal.'];
OUT.visibleClass = visibleClass;
OUT.onCrocodile = onCrocodile;
OUT.onMonkey = onMonkey;
OUT.inBounds = inBounds;
OUT.xRF = xRF;
OUT.yRF = yRF;
OUT.secondaryReflection = secondaryReflection;
OUT.reconstructionIoU = reconstructionIoU;
OUT.sourceRFFile = rfFile;
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.sourceGeometryFile = geometryFile;
OUT.sourceStimulusDir = stimulusDir;
OUT.rfProvenanceNote = ['Shared Nilson RF map used for Comp4; independent ' ...
    'verification that these RF estimates apply to the May-6 recording ' ...
    'is still needed.'];

if exist(metadataDir, 'dir') ~= 7
    mkdir(metadataDir);
end
outputFile = fullfile(metadataDir, 'comp_nat_rf_visible_object_N.mat');
save(outputFile, 'OUT', '-v7.3');
OUT.outputFile = outputFile;
fprintf('CompNat RF visibility: %d/%d in-bounds RF centers.\n', ...
    nnz(inBounds), nSites);
fprintf('Stimulus reconstruction IoU: minimum %.6f, median %.6f.\n', ...
    min(reconstructionIoU), median(reconstructionIoU));
fprintf('Sites ever on visible monkey/crocodile: %d/%d.\n', ...
    nnz(any(visibleClass == 2, 2)), ...
    nnz(any(visibleClass == 1, 2)));
fprintf('Saved %s\n', outputFile);
end


function mask = rasterizeDisplayPolygon(xy, imageSize)
mask = poly2mask(512 + xy(:,1), 384 - xy(:,2), ...
    imageSize(1), imageSize(2));
end
