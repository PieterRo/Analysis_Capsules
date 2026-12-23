function [summary, tests] = Score_Figaro_Capsule_Error_References(outputDir)
% Score Figaro's separately exported wrong-object choices with correct-trial folds.
cfg = config();
if nargin < 1
    outputDir = fullfile(cfg.repoRoot,'tmp','figaro_capsule_error_cv');
end
M = load(fullfile(outputDir,'matched_response_F.mat'));
source = load(fullfile(outputDir,'figaro_correct_binned.mat'));
assert(isequal(M.sites,source.sites) && isequal(M.time,(-190:20:490)'));
rawMeta = [M.correctMeta;M.errorMeta];
session = double(rawMeta(:,10));
% Shared readout expects columns 10 and 11 to index baseline group and day.
meta = [rawMeta,session];
assert(all(meta(M.correct,9)==1) && all(meta(M.error,9)==-1));
assert(isequal(meta(M.correct,[1 11]),meta(M.error,[1 11])));
assert(numel(unique(M.correct))==numel(M.correct) && ...
    numel(unique(M.error))==numel(M.error));
assert(all(M.error == size(M.correctMeta,1) + M.errorExportRow));

tasks = {'attention','color'};
n = numel(M.correct);
nTime = numel(M.time);
nFolds = 5;
late = M.time>=300 & M.time<500;
pre = M.time<0;
scores = struct();
quartet = nan(n,1);
refsPerPair = zeros(n,numel(tasks));
for t = 1:numel(tasks)
    scores.(tasks{t}) = struct('rawCorrect',nan(n,nTime),'rawError',nan(n,nTime), ...
        'reference',nan(n,nTime),'maxReconstructionError',0);
end
for f = 1:nFolds
    models = cell(1,numel(tasks));
    for t = 1:numel(tasks)
        input = load(fullfile(outputDir,sprintf('Capsule_pooled_F_%s_fold%d.mat', ...
            tasks{t},f)),'OUT');
        models{t} = input.OUT;
        assert(models{t}.monkey=='F' && models{t}.testFold==f);
    end
    p = find(M.fold==f);
    c = double(M.correct(p));
    e = double(M.error(p));
    if isempty(p); continue; end
    [thisQ,~] = design(models{1},meta(c,1));
    quartet(p) = thisQ;
    for t = 1:numel(tasks)
        model = models{t};
        control = models{3-t};
        assert(~any(ismember([c;e],model.trainingTrial)));
        [valid,k] = ismember(c,model.testTrial);
        assert(all(valid));
        for area = 1:numel(model.areas)
            assert(~any(ismember([c;e],model.preprocessing{area}.trainingTrial)));
        end
        [label,output,offset] = score_capsule_trial_timecourse(model,[c;e],M,meta);
        useLabel = label(1:numel(p));
        assert(isequal(useLabel,label(numel(p)+1:end),model.label(k)));
        assert(max(abs(offset(1:numel(p))-offset(numel(p)+1:end)))<1e-10);
        heldOutDiff = max(abs(mean(output(1:numel(p),late),2)-model.score(k)));
        assert(heldOutDiff<1e-5,'Binned score did not reproduce held-out predictions.');
        result = scores.(tasks{t});
        result.rawCorrect(p,:) = useLabel.*output(1:numel(p),:);
        result.rawError(p,:) = useLabel.*output(numel(p)+1:end,:);
        result.maxReconstructionError = max(result.maxReconstructionError,heldOutDiff);

        training = double(model.trainingTrial(:));
        assert(all(meta(training,9)==1));
        [trainQ,trainLabel] = design(model,meta(training,1));
        [controlQ,controlLabel] = design(control,meta(training,1));
        [controlThisQ,controlThisLabel] = design(control,meta(c,1));
        assert(isequal(trainQ,controlQ) && isequal(thisQ,controlThisQ));
        assert(all(ismember(training,source.trial)));
        [~,sourceRows] = ismember(training,source.trial);
        R = struct('trial',training,'sites',source.sites, ...
            'response',source.response(sourceRows,:,:),'time',M.time);
        [trainClass,trainScore,trainOffset] = score_capsule_trial_timecourse(model,training,R,meta);
        assert(isequal(trainClass,trainLabel));
        for i = 1:numel(p)
            use = trainQ==thisQ(i) & trainLabel==-useLabel(i) & ...
                controlLabel==controlThisLabel(i) & session(training)==session(c(i));
            refsPerPair(p(i),t) = nnz(use);
            if any(use)
                assert(max(abs(trainOffset(use)-offset(i)))<1e-10);
                result.reference(p(i),:) = useLabel(i)*mean(trainScore(use,:),1);
            end
        end
        scores.(tasks{t}) = result;
    end
end
assert(all(isfinite(quartet)));
keep = all(refsPerPair>0,2);
assert(any(keep));
assert(all(isfinite(scores.attention.rawCorrect(:))) && all(isfinite(scores.color.rawError(:))));
pairTable = table(M.correct,M.errorExportRow,double(M.fold),meta(M.correct,1), ...
    session(M.correct),M.errorBlock,M.errorTrialInBlock,quartet, ...
    refsPerPair(:,1),refsPerPair(:,2),keep,'VariableNames',{'CorrectTrial','ErrorExportTrial', ...
    'Fold','Stimulus','Session','ErrorBlock','ErrorTrialInBlock','Quartet', ...
    'AttentionTrainingReferences','ColorTrainingReferences','UsedInFinalAnalysis'});
fprintf('%d matched pairs, %d with attention refs, %d with color refs, %d with both.\n', ...
    n,nnz(refsPerPair(:,1)),nnz(refsPerPair(:,2)),nnz(keep));
disp(groupsummary(pairTable(keep,:),'Session'));
summary = table(M.time,'VariableNames',{'TimeMs'});
tests = table();
preCenteredTests = table();
diagnostics = table();
for t = 1:numel(tasks)
    task = tasks{t};
    R = scores.(task);
    R.correct = R.rawCorrect(keep,:)-R.reference(keep,:);
    R.error = R.rawError(keep,:)-R.reference(keep,:);
    assert(all(isfinite(R.correct(:))) && all(isfinite(R.error(:))));
    assert(max(abs((R.correct-R.error) - (R.rawCorrect(keep,:)-R.rawError(keep,:))), ...
        [],'all') < 1e-10,'The reference must not change the paired contrast.');
    summary.([task '_correct']) = mean(R.correct,1)';
    summary.([task '_error']) = mean(R.error,1)';
    scores.(task) = R;
    lateCorrect = mean(R.correct(:,late),2);
    lateError = mean(R.error(:,late),2);
    row = fitLate(task,lateCorrect,lateError,session(M.correct(keep)),quartet(keep));
    tests = [tests;row]; %#ok<AGROW>
    % Sensitivity check for residual prestimulus differences, not part of the
    % primary Nilson-matched analysis.
    centeredRow = fitLate(task,lateCorrect-mean(R.correct(:,pre),2), ...
        lateError-mean(R.error(:,pre),2),session(M.correct(keep)),quartet(keep));
    preCenteredTests = [preCenteredTests;centeredRow]; %#ok<AGROW>
    diagnostics = [diagnostics;table(string(task),R.maxReconstructionError, ...
        mean(R.rawCorrect(keep,pre),'all'),mean(R.rawError(keep,pre),'all'), ...
        mean(R.correct(:,pre),'all'),mean(R.error(:,pre),'all'), ...
        'VariableNames',{'Decoder','MaxHeldOutScoreError','RawCorrectPre','RawErrorPre', ...
        'ReferencedCorrectPre','ReferencedErrorPre'})]; %#ok<AGROW>
end
disp(tests);
disp(diagnostics);
fprintf('Sensitivity: late-minus-prestimulus paired differences.\n');
disp(preCenteredTests);
stem = fullfile(outputDir,'Figaro_correct_error');
writetable(pairTable,[stem '_pairs.csv']);
writetable(summary,[stem '_opposite_reference.csv']);
writetable(tests,[stem '_late_tests.csv']);
writetable(preCenteredTests,[stem '_late_tests_precentered.csv']);
writetable(diagnostics,[stem '_diagnostics.csv']);
save([stem '_opposite_reference.mat'],'pairTable','scores','summary','tests','diagnostics','preCenteredTests');
end

function [q,label] = design(model,stimulus)
P = model.preprocessing{1};
[ok,k] = ismember(stimulus,P.stimulus);
assert(all(ok));
q = double(P.stimulusQuartet(k));
label = double(P.stimulusClass(k));
end

function result = fitLate(task,correct,error,session,q)
% As for Nilson, the intercept is the average paired drop at the observed
% session mix; a quartet intercept accounts for paired drops in one quartet.
Day2 = double(session==2);
Day3 = double(session==3);
quartet = categorical(q);
data = table(correct-error,Day2-mean(Day2),Day3-mean(Day3),quartet, ...
    'VariableNames',{'Drop','Day2Centered','Day3Centered','Quartet'});
fit = fitlme(data,'Drop ~ Day2Centered + Day3Centered + (1|Quartet)','FitMethod','REML');
[~,names,stats] = fixedEffects(fit,'DFMethod','satterthwaite','Alpha',0.05);
i = strcmp(names.Name,'(Intercept)');
assert(nnz(i)==1 && isfinite(stats.pValue(i)));
result = table(string(task),numel(q),numel(categories(quartet)), ...
    mean(correct),mean(error),mean(correct-error),stats.Estimate(i), ...
    stats.Lower(i),stats.Upper(i),stats.tStat(i),stats.DF(i),stats.pValue(i), ...
    'VariableNames',{'Decoder','Pairs','Quartets','MeanCorrect','MeanError', ...
    'RawMeanDrop','ModelDrop','Lower95','Upper95','t','DF','TwoSidedP'});
end
