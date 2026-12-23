function OUT = Run_Figaro_Color_Configuration_Decoders()
%RUN_FIGARO_COLOR_CONFIGURATION_DECODERS Rebuild Figaro capsule color decoders.
% Figaro ALLTAB has the same eight-column stimulus-table layout as the
% RTAB384 field expected by the established IT prerequisite analyses.

cfg = config();
geometryFile = fullfile(fileparts(cfg.resultsRoot), ...
    'Figaro files', 'Tall_IT_lines_F.mat');
responseFile = fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat');
assert(isfile(geometryFile) && isfile(responseFile), ...
    'Figaro IT geometry or response summary is missing.');

workDir = tempname(tempdir);
mkdir(workDir);
workCfg = cfg;
workCfg.matDir = workDir;
workCfg.resultsDir = workDir;
localGeometryFile = fullfile(workDir, 'Tall_IT_lines_F.mat');
copyfile(geometryFile, localGeometryFile);
G = load(localGeometryFile, 'ALLTAB', 'Tall_IT');
assert(size(G.ALLTAB, 1) == numel(G.Tall_IT) && ...
    size(G.ALLTAB, 2) == 8, 'Unexpected Figaro stimulus table.');
RTAB384 = G.ALLTAB;
save(localGeometryFile, 'RTAB384', '-append');
copyfile(responseFile, fullfile(workDir, 'SNR_capsules_F_d12.mat'));

P = struct('Monkey', 2, 'Config', workCfg, ...
    'makeSummaryFigures', false, 'makeExampleFigures', false, ...
    'makeAngleReferenceFigure', false, 'progressEvery', 0, ...
    'saveResult', true);
Attention_TargetSide_Tuning_IT(P);
P = struct('Monkey', 2, 'Config', workCfg, ...
    'makeSummaryFigure', false, 'saveResult', false);
OUT = Attention_TargetSide_DistanceControl_IT(P);
savePrerequisite(OUT, cfg.resultsDir, ...
    'Attention_TargetSide_DistanceControl_IT_F.mat', geometryFile);

OUT = Color_direction_tuning_IT('Monkey', 'F', 'Config', workCfg, ...
    'ResponseSNRThreshold', 0, 'MinPairs', 45, ...
    'MakeFigure', false, 'SaveOutputs', false);
savePrerequisite(OUT, cfg.resultsDir, ...
    'Color_direction_tuning_IT_respSNR0_F.mat', geometryFile);

OUT = Color_tuning_IT_nearest_curve('Monkey', 'F', 'Config', workCfg, ...
    'ResponseSNRThreshold', 0, 'PixelsPerDegree', 1, ...
    'MakeFigure', false, 'SaveOutputs', false);
savePrerequisite(OUT, cfg.resultsDir, ...
    'Color_tuning_IT_nearest_curve_respSNR0_F.mat', geometryFile);

IT_functional_inclusion_N('Monkey', 'F', 'VisualSNRThreshold', 0.5);
Color_configuration_decoding_elastic_net_CV_V1_V4('Monkey', 'F');
Color_configuration_decoding_elastic_net_CV_IT( ...
    'Monkey', 'F', 'SiteSelection', 'attention', ...
    'ResponseSNRThreshold', 0.5);
OUT = Plot_color_configuration_elastic_net_summary_V1_V4_IT( ...
    'Monkey', 'F', 'ITSites', 'attention');
end

function savePrerequisite(OUT, resultsDir, filename, geometryFile)
OUT.resultFile = fullfile(resultsDir, filename);
OUT.figaroGeometrySource = geometryFile;
OUT.figaroStimulusTable = 'ALLTAB (eight-column Figaro stimulus table)';
save(OUT.resultFile, 'OUT', '-v7.3');
end
