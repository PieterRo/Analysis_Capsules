function export_capsule_attended_color_inputs(outputDir)
% Export verified stimulus labels and the existing functional IT site masks.
cfg = config();
addpath(fullfile(cfg.repoRoot, 'analyses', 'decoding'));
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
for monkey = 'NF'
    if monkey == 'N'
        folder = 'Mr Nilson';
        name = 'Nilson';
        threshold = .7;
        dayCol = 11;
        sessions = [1 2];
        geometry = fullfile(cfg.matDir, 'Tall_IT_lines_N.mat');
        tabName = 'RTAB384';
    else
        folder = 'Figaro';
        name = folder;
        threshold = .5;
        dayCol = 10;
        sessions = [1 2 3];
        geometry = fullfile(fileparts(cfg.resultsRoot), 'Figaro files', 'Tall_IT_lines_F.mat');
        tabName = 'ALLTAB';
    end
    dataDir = fullfile(cfg.dataRoot, folder);
    S = IT_functional_inclusion_N('Monkey', monkey, 'VisualSNRThreshold', threshold);
    sites = double(S.siteIndexGlobal(S.included));
    sites = sites(~ismember(sites, analysis_excluded_sites(monkey)));
    E = site_session_exclusions(monkey);
    excluded = [double(E.siteGlobal), double(E.day)];
    c = load(fullfile(cfg.resultsDir, 'Capsule_abspeak_normalization', ...
        ['ObjAtt_lines_abspeak_factors_' name '.mat']), 'C');
    C = c.C;
    G = load(geometry, tabName);
    table = double(G.(tabName));
    assert(all(ismember(table(:,8), [1 2])));
    pos = mod((0:size(table,1)-1)',8) + 1;
    assert(isequal(table(:,8)==2,pos>=5));
    % Match the established capsule color-config decoder's coding.
    % Within each quartet all combinations of display color and target side occur.
    quartet = 2*floor((0:size(table,1)-1)'/8)+1+ismember(pos,[3 4 7 8]);
    physicalColor = ismember(pos,[1 3 6 8]);
    targetSide = mod(pos,2)==1;
    targetYellow = table(:,8)==2;
    labelByStimulus = [quartet, physicalColor, targetSide, targetYellow];
    output = fullfile(outputDir, [monkey '_inputs.mat']);
    save(output, 'dataDir', 'sites', 'excluded', 'C', 'dayCol', 'sessions', ...
        'labelByStimulus', '-v7');
end
end
