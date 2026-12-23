function T = Score_Nilson_Capsule_Error_Timecourse(outputDir)
% Evaluate matching correct and distractor-choice trials with the same fold.
cfg = config();
if nargin < 1
    outputDir = fullfile(cfg.repoRoot,'tmp','nilson_capsule_error_cv');
end
M = load(fullfile(outputDir,'matched_response_N.mat'));
rawPath = fullfile(cfg.dataRoot,'Mr Nilson','ObjAtt_lines_MUA_trials.mat');
meta = load(rawPath,'ALLMAT');
a = meta.ALLMAT;
assert(all(a(M.correct,9)==1) && all(a(M.error,9)==-1));
assert(isequal(a(M.correct,[1 11]),a(M.error,[1 11])));
assert(isequal(logical(M.sameBlock),a(M.correct,10)==a(M.error,10)));
assert(numel(unique(M.correct))==numel(M.correct) && numel(unique(M.error))==numel(M.error));
assert(isequal(M.time,(-190:20:490)'));

nPairs = numel(M.correct);
nTime = numel(M.time);
fold = double(M.fold);
scores = struct();
T = table(M.time,'VariableNames',{'TimeMs'});
for task = ["attention","color"]
    correct = nan(nPairs,nTime);
    error = nan(nPairs,nTime);
    label = nan(nPairs,1);
    fixedOffset = nan(nPairs,1);
    maxReconstructionError = 0;
    for f = 1:5
        S = load(fullfile(outputDir,sprintf('Capsule_pooled_N_%s_fold%d.mat',task,f)),'OUT');
        model = S.OUT;
        pairs = find(fold==f);
        c = double(M.correct(pairs));
        e = double(M.error(pairs));
        assert(~any(ismember([c;e],model.trainingTrial)));
        [valid,k] = ismember(c,model.testTrial);
        assert(all(valid));
        for area = 1:numel(model.areas)
            assert(~any(ismember([c;e],model.preprocessing{area}.trainingTrial)));
        end
        [class, output, offset] = score_capsule_trial_timecourse(model,[c;e],M,a);
        n = numel(c);
        y = class(1:n);
        assert(isequal(y,class(n+1:end)) && isequal(y,model.label(k)));
        assert(max(abs(offset(1:n)-offset(n+1:end)))<1e-10);
        late = M.time>=300 & M.time<500;
        reconstruction = max(abs(mean(output(1:n,late),2)-model.score(k)));
        assert(reconstruction<1e-5,'Binned score did not reproduce the held-out late fit.');
        maxReconstructionError = max(maxReconstructionError,reconstruction);
        correct(pairs,:) = y.*output(1:n,:);
        error(pairs,:) = y.*output(n+1:end,:);
        label(pairs) = y;
        fixedOffset(pairs) = y.*offset(1:n);
    end
    assert(all(isfinite(correct(:))) && all(isfinite(error(:))));
    late = M.time>=300 & M.time<500;
    early = M.time>=40 & M.time<200;
    before = M.time<0;
    summary = [mean(correct(:,before),'all'),mean(error(:,before),'all'); ...
        mean(correct(:,early),'all'),mean(error(:,early),'all'); ...
        mean(correct(:,late),'all'),mean(error(:,late),'all')];
    fprintf('%s: max reconstruction error %.3g. Correct, error signed scores:\n', ...
        task,maxReconstructionError);
    disp(array2table(summary,'RowNames',{'Pre','Early','Late'}, ...
        'VariableNames',{'Correct','Error'}));
    fprintf('  Mean signed score at zero block-corrected response: %.4f\n',mean(fixedOffset));
    scores.(task) = struct('correct',correct,'error',error,'class',label, ...
        'fixedOffset',fixedOffset,'summary',summary, ...
        'maxReconstructionError',maxReconstructionError);
    T.([char(task) '_correct']) = mean(correct,1)';
    T.([char(task) '_error']) = mean(error,1)';
end
pairs = table(M.correct,M.error,fold,a(M.correct,1),a(M.correct,11), ...
    a(M.correct,10),a(M.error,10),logical(M.sameBlock),'VariableNames', ...
    {'CorrectTrial','ErrorTrial','Fold','Stimulus','Day','CorrectBlock','ErrorBlock','SameBlock'});
disp(groupsummary(pairs,'Fold'));
writetable(pairs,fullfile(outputDir,'Nilson_correct_error_pairs.csv'));
writetable(T,fullfile(outputDir,'Nilson_correct_error_timecourse.csv'));
save(fullfile(outputDir,'Nilson_correct_error_timecourse.mat'),'pairs','scores','T');
end
