function T = Test_Nilson_Capsule_Error_Late(outputDir)
% Paired late scores, retaining quartet dependence without resampling.
cfg = config();
if nargin < 1
    outputDir = fullfile(cfg.repoRoot,'tmp','nilson_capsule_error_cv');
end
L = load(fullfile(outputDir,'Nilson_correct_error_opposite_reference.mat'), ...
    'pairs','scores','T');
window = double(L.T.TimeMs)>=300 & double(L.T.TimeMs)<500;
assert(nnz(window)==10);
pair = L.pairs;
n = height(pair);
assert(n==146 && numel(unique(pair.CorrectTrial))==n && numel(unique(pair.ErrorTrial))==n);
q = nan(n,1);
for fold = 1:5
    p = load(fullfile(outputDir,sprintf('Capsule_pooled_N_attention_fold%d.mat',fold)),'OUT');
    use = pair.Fold==fold;
    g = p.OUT.preprocessing{1};
    [found,i] = ismember(pair.Stimulus(use),g.stimulus);
    assert(all(found) && all(ismember(pair.CorrectTrial(use),p.OUT.testTrial)));
    q(use) = g.stimulusQuartet(i);
end
assert(all(isfinite(q)) && numel(unique(pair.Day))==2);
% Day is binary; centering preserves the observed day mix in the intercept.
day = double(pair.Day)-mean(double(pair.Day));
quartet = categorical(q);
T = table();
for task = ["attention","color"]
    score = L.scores.(task);
    correct = mean(score.correct(:,window),2);
    error = mean(score.error(:,window),2);
    difference = correct-error;
    assert(all(isfinite(difference)));
    data = table(difference,day,quartet,'VariableNames',{'Drop','DayCentered','Quartet'});
    model = fitlme(data,'Drop ~ DayCentered + (1|Quartet)','FitMethod','REML');
    [~,names,stats] = fixedEffects(model,'DFMethod','satterthwaite','Alpha',0.05);
    i = strcmp(names.Name,'(Intercept)');
    assert(nnz(i)==1 && isfinite(stats.pValue(i)));
    row = table(task,n,numel(categories(quartet)),mean(correct),mean(error), ...
        mean(difference),stats.Estimate(i),stats.Lower(i),stats.Upper(i), ...
        stats.tStat(i),stats.DF(i),stats.pValue(i), ...
        'VariableNames',{'Decoder','Pairs','Quartets','MeanCorrect','MeanError', ...
        'RawMeanDrop','ModelDrop','Lower95','Upper95','t','DF','TwoSidedP'});
    T = [T;row]; %#ok<AGROW>
end
disp(T);
writetable(T,fullfile(outputDir,'Nilson_correct_error_late_tests.csv'));
end
