function OUT = Fit_CompBack100_Attention_Decoder_Timing()
% Fit CompBack100 fixed-decoder growth-distance timing with quartet bootstrap.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(repoRoot,'analyses','comp_half'));
addpath(repoRoot);
cfg = config();
root = fullfile(cfg.resultsRoot,'CompBack100');
OUT = Fit_CompHalf_Attention_Decoder_Timing( ...
    'Dataset','comp_back100','InputRoot',root,'OutputRoot',root, ...
    'MinSitesPerSextile',1,'AggregationMode','quartet', ...
    'BootstrapIterations',300,'DisplayBoxcarPoints',5);
end
