function OUT = Audit_Nilson_CompHalf_IT_Half_Pairs(varargin)
% Audit the two animal parts at the cue and opposite end of each quartet.

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(repoRoot);
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(repoRoot,'results','NilsonCompHalfITParts'));
parse(p,varargin{:});

sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_half_monkeyN_20230317_B1.mat');
S = load(sessionFile,'ALLMAT','ALLCOORDS');
rows = double(S.ALLMAT);
assert(isequal(size(rows),[596 9]));

% Checked against the canonical silhouettes: intact crocodile head is
% cue 2, chimera crocodile head cue 1; the monkey is the reverse.
headCue = [2 1;1 2];
partNames = ["front" "back"];
pairNames = ["monkey front vs crocodile front"; ...
    "monkey back vs crocodile back"; ...
    "monkey front vs crocodile back"; ...
    "monkey back vs crocodile front"];
n = size(rows,1);
stimulus = (1:n).';
quartet = ceil(stimulus/4);
animalSet = rows(:,9);
primary = rows(:,5);
foreground = primary;
foreground(rows(:,4)==1) = 3-foreground(rows(:,4)==1);
cuePart = zeros(n,2);
for s = 1:n
    assert(rows(s,1)==s && ismember(primary(s),[1 2]) && ...
        ismember(rows(s,7),[1 2]) && ismember(rows(s,4),[1 2]));
    cueIndex = ones(1,2);
    cueIndex(primary(s)) = rows(s,7);
    cuePart(s,:) = 1 + (cueIndex ~= headCue(animalSet(s)+1,:));
    if s==4*(quartet(s)-1)+1
        coords = S.ALLCOORDS.(sprintf('stim_%d',s));
        assert(all(isfield(coords,{'s','t_fig','t_back'})));
    end
end
targetPart = 3-cuePart;
cuePair = pairType(cuePart);
targetPair = pairType(targetPart);
assert(all(cuePair(1:4:end)==cuePair(2:4:end)) && ...
    all(cuePair(1:4:end)==cuePair(3:4:end)) && ...
    all(cuePair(1:4:end)==cuePair(4:4:end)));
assert(all(targetPair(1:4:end)==targetPair(2:4:end)) && ...
    all(targetPair(1:4:end)==targetPair(3:4:end)) && ...
    all(targetPair(1:4:end)==targetPair(4:4:end)));
assert(all(cuePair(1:4)==4) && all(targetPair(1:4)==3), ...
    'Quartet 1 should be crocodile front/monkey back at cue.');

T = table(stimulus,quartet,animalSet,primary,foreground, ...
    rows(:,7),reshape(partNames(cuePart(:,1)),[],1), ...
    reshape(partNames(cuePart(:,2)),[],1), ...
    reshape(partNames(targetPart(:,1)),[],1), ...
    reshape(partNames(targetPart(:,2)),[],1), ...
    cuePair,string(pairNames(cuePair)),targetPair, ...
    string(pairNames(targetPair)), ...
    'VariableNames',{'stimulus','quartet','animalSet','primaryClass', ...
    'foregroundClass','primaryCueIndex','crocodileAtCue', ...
    'monkeyAtCue','crocodileAtTarget','monkeyAtTarget', ...
    'cueDecoder','cuePair','targetDecoder','targetPair'});
counts = table((1:4).',pairNames, ...
    accumarray(cuePair(1:4:end),1,[4 1]), ...
    accumarray(targetPair(1:4:end),1,[4 1]), ...
    'VariableNames',{'decoder','pair','nCueQuartets', ...
    'nTargetQuartets'});
assert(sum(counts.nCueQuartets)==149 && ...
    sum(counts.nTargetQuartets)==149);
outputDir = fullfile(char(p.Results.OutputRoot),'metadata');
if ~isfolder(outputDir); mkdir(outputDir); end
stem = 'nilson_comp_half_IT_half_pair_label_audit';
writetable(T,fullfile(outputDir,[stem '.csv']));
writetable(counts,fullfile(outputDir,[stem '_counts.csv']));
OUT = struct('stimuli',T,'counts',counts,'headCue',headCue, ...
    'sourceSession',sessionFile);
save(fullfile(outputDir,[stem '.mat']),'OUT');
disp(T(1:4,:));
disp(counts);
end

function code = pairType(parts)
% Columns are crocodile and monkey; codes follow the proposed decoders.
code = zeros(size(parts,1),1);
code(parts(:,1)==1 & parts(:,2)==1) = 1;
code(parts(:,1)==2 & parts(:,2)==2) = 2;
code(parts(:,1)==2 & parts(:,2)==1) = 3;
code(parts(:,1)==1 & parts(:,2)==2) = 4;
assert(all(code>0));
end
