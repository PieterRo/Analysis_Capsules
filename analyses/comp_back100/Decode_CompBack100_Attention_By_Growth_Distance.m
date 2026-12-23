function OUT = Decode_CompBack100_Attention_By_Growth_Distance()
% Apply the CompHalf fixed-weight decoder analysis to CompBack100.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(repoRoot,'analyses','comp_half'));
addpath(repoRoot);
cfg = config();
root = fullfile(cfg.resultsRoot,'CompBack100');
OUT = Decode_CompHalf_Attention_By_Growth_Distance( ...
    'Dataset','comp_back100','InputRoot',root,'OutputRoot',root, ...
    'EvaluationMode','insample','MinSitesPerSextile',1, ...
    'AggregationMode','quartet', ...
    'GroupingMode','pooled_reference');
end
