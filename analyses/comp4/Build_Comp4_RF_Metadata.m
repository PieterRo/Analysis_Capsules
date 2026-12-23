function OUT = Build_Comp4_RF_Metadata(varargin)
%BUILD_COMP4_RF_METADATA Register Nilson RFs to both Comp4 objects.
%
% The output mirrors the capsule Tall geometry convention while preserving
% the two independently posed natural objects. Each RF receives independent
% monkey/crocodile membership flags and coordinates in both canonical object
% frames. Visibility and color are condition-specific annotations.

p = inputParser;
p.addParameter('SaveOutputs', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'core', 'comp4'));

cfg = config();
metadataDir = fullfile(cfg.resultsRoot, 'Comp4', 'metadata');
conditionFile = fullfile(metadataDir, 'comp4_stimulus_conditions.mat');
geometryFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot, 'monkeyN', '_logs', ...
    'ObjAtt_Shapes_comp4_monkeyN_20220502_B1.mat');
trialFile = fullfile(cfg.dataRoot, 'Mr Nilson', 'comp4', ...
    'ObjAtt_Shapes_comp4_MUA_trials.mat');
rfFile = fullfile(cfg.matDir, 'THINGS_RF1s_N.mat');
calibrationFile = fullfile(cfg.extrasRoot, 'monkeyN', 'RFs', ...
    'BarMap_Nilson.mat');

assert(isfile(conditionFile), ...
    'Missing %s. Run Check_Comp4_Stimulus_Quartets first.', conditionFile);
assert(isfile(geometryFile), 'Missing %s.', geometryFile);
assert(isfile(sessionFile), 'Missing %s.', sessionFile);
assert(isfile(trialFile), 'Missing %s.', trialFile);
assert(isfile(rfFile), 'Missing %s.', rfFile);
assert(isfile(calibrationFile), 'Missing %s.', calibrationFile);

C = load(conditionFile, 'stimulusConditions');
G = load(geometryFile, 'temp_figures');
S = load(sessionFile, 'ALLMAT', 'ALLCOORDS');
R = load(rfFile, 'all_centrex', 'all_centrey', ...
    'all_szx', 'all_szy');
Cali = load(calibrationFile, 'pixperdeg');
pixelsPerDegree = double(Cali.pixperdeg);
assert(isfinite(pixelsPerDegree) && pixelsPerDegree > 0, ...
    'Invalid Nilson pixels-per-degree calibration.');
validateRecordedStimuli(trialFile, S.ALLMAT);

crocodile = G.temp_figures.class1_complexity4;
monkey = G.temp_figures.class2_complexity4;
objects = {crocodile, monkey};
xRF = double(R.all_centrex(:));
yRF = double(R.all_centrey(:));
nSites = numel(xRF);
assert(nSites == 1024 && numel(yRF) == nSites, ...
    'Expected 1,024 Nilson RF centers.');

area = repmat("unknown", nSites, 1);
area(1:512) = "V1";
area(513:768) = "V4";
area(769:1024) = "IT";

[Tall_Comp4, qc] = build_comp4_rf_tables( ...
    S.ALLCOORDS, S.ALLMAT, objects, C.stimulusConditions, ...
    xRF, yRF, area, pixelsPerDegree);

siteMetadata = table((1:nSites).', area, xRF, yRF, ...
    double(R.all_szx(:)), double(R.all_szy(:)), ...
    'VariableNames', {'site', 'area', 'xDisplay', 'yDisplay', ...
    'rfWidth', 'rfHeight'});
summary = summarizeUniqueConfigurations(Tall_Comp4);

OUT = struct();
OUT.description = ['RF-center membership, visibility, and dual canonical ' ...
    'object coordinates for the recorded Nilson Comp4 stimuli.'];
OUT.coordinateConvention = ['xDisplay/yDisplay and ALLCOORDS are centered ' ...
    'display pixels. Canonical coordinates are in temp_figs object space; ' ...
    'cue coordinates are centered on the active object cue and divided by ' ...
    'that object''s mean_size.'];
OUT.distanceDefinition = ['Distances are in display pixels and measure the ' ...
    'shortest distance from the RF center to the filled monkey or crocodile ' ...
    'polygon: zero inside the object, positive outside, and NaN for invalid ' ...
    'RF centers. Degree columns divide these final-display distances by the ' ...
    'fixed Nilson screen calibration; no object-scale correction is applied. ' ...
    'The nearest-object distance is the smaller object distance and is also ' ...
    'the distance to the union of the two displayed objects.'];
OUT.membershipDefinition = ['onMonkey and onCrocodile are independent ' ...
    'polygon-membership flags. overlap means both are true. ' ...
    'visibleObjectAtRF resolves overlap using the front object.'];
OUT.sourceSessionFile = sessionFile;
OUT.sourceTrialFile = trialFile;
OUT.sourceGeometryFile = geometryFile;
OUT.sourceRFFile = rfFile;
OUT.sourceCalibrationFile = calibrationFile;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.siteMetadata = siteMetadata;
OUT.Tall_Comp4 = Tall_Comp4;
OUT.summary = summary;
OUT.qc = qc;

fprintf('Comp4 RF metadata (Mr Nilson)\n');
fprintf('  Stimuli: %d in %d quartets\n', qc.nStimuli, qc.nQuartets);
fprintf('  RF centers: %d finite, %d in bounds, of %d sites\n', ...
    qc.nFiniteRFs, qc.nInBoundsRFs, qc.nSites);
fprintf('  Display calibration: %.6f pixels/degree\n', pixelsPerDegree);
fprintf('  Maximum transform round-trip error: %.3g px\n', ...
    qc.maxRoundTripErrorPx);
fprintf('  Maximum within-quartet coordinate difference: %.3g\n', ...
    qc.maxWithinQuartetCanonicalDifference);
disp(summary);

if opt.SaveOutputs
    if exist(metadataDir, 'dir') ~= 7
        mkdir(metadataDir);
    end
    outputFile = fullfile(metadataDir, 'comp4_rf_metadata_N.mat');
    summaryFile = fullfile(metadataDir, 'comp4_rf_metadata_summary_N.csv');
    save(outputFile, 'OUT', '-v7.3');
    writetable(summary, summaryFile);
    OUT.outputFile = outputFile;
    OUT.summaryFile = summaryFile;
    fprintf('Saved %s\n', outputFile);
    fprintf('Saved %s\n', summaryFile);
end
end


function validateRecordedStimuli(trialFile, sessionALLMAT)
M = matfile(trialFile);
trialInfo = double(M.ALLMAT);
assert(size(trialInfo, 2) >= 8, ...
    'Neural trial ALLMAT must contain the original eight stimulus columns.');
for stimulus = 1:size(sessionALLMAT, 1)
    rows = trialInfo(trialInfo(:,1) == stimulus, 1:8);
    assert(~isempty(rows), ...
        'Stimulus %d is absent from neural trial ALLMAT.', stimulus);
    assert(all(max(abs(rows - rows(1,:)), [], 1) < 1e-9), ...
        'Stimulus %d has inconsistent neural trial metadata.', stimulus);
    assert(max(abs(rows(1,:) - sessionALLMAT(stimulus,:))) < 1e-9, ...
        'Stimulus %d does not match the 2 May session geometry.', stimulus);
end
end


function summary = summarizeUniqueConfigurations(Tall)
uniqueStimuli = 1:4:numel(Tall);
areaNames = ["V1"; "V4"; "IT"];
nAreas = numel(areaNames);
meanMonkey = nan(nAreas, 1);
meanCrocodile = nan(nAreas, 1);
meanOverlap = nan(nAreas, 1);
meanBackground = nan(nAreas, 1);
nFiniteRFs = nan(nAreas, 1);
for areaIdx = 1:nAreas
    counts = nan(numel(uniqueStimuli), 4);
    for configuration = 1:numel(uniqueStimuli)
        T = Tall(uniqueStimuli(configuration)).T;
        select = T.area == areaNames(areaIdx) & T.inBounds;
        counts(configuration,:) = [nnz(select & T.onMonkey), ...
            nnz(select & T.onCrocodile), nnz(select & T.overlap), ...
            nnz(select & T.region == "background")];
    end
    meanMonkey(areaIdx) = mean(counts(:,1));
    meanCrocodile(areaIdx) = mean(counts(:,2));
    meanOverlap(areaIdx) = mean(counts(:,3));
    meanBackground(areaIdx) = mean(counts(:,4));
    firstTable = Tall(1).T;
    nFiniteRFs(areaIdx) = nnz(firstTable.area == areaNames(areaIdx) & ...
        firstTable.inBounds);
end
summary = table(areaNames, nFiniteRFs, meanMonkey, meanCrocodile, ...
    meanOverlap, meanBackground, 'VariableNames', ...
    {'area', 'nInBoundsRFs', 'meanOnMonkey', 'meanOnCrocodile', ...
    'meanOverlap', 'meanBackground'});
end
