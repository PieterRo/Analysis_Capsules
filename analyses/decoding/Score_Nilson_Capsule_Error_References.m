function T = Score_Nilson_Capsule_Error_References(outputDir)
% Reference signed test scores to the opposite condition on correct training trials.
cfg = config();
if nargin < 1
    outputDir = fullfile(cfg.repoRoot,'tmp','nilson_capsule_error_cv');
end
D = load(fullfile(cfg.dataRoot,'Mr Nilson','ObjAtt_lines_MUA_trials.mat'),'ALLMAT');
a = D.ALLMAT;
R = load(fullfile(outputDir,'opposite_reference_response_N.mat'));
raw = load(fullfile(outputDir,'Nilson_correct_error_timecourse.mat'),'pairs','scores','T');
pairs = raw.pairs(R.pairIndex,:);
assert(isequal(double(R.time),raw.T.TimeMs));
assert(numel(unique(R.pairIndex))==height(pairs));

tasks = {'attention','color'};
T = table(R.time,'VariableNames',{'TimeMs'});
models = cell(2,5);
scores = struct();
for k = 1:2
    for f = 1:5
        S = load(fullfile(outputDir,sprintf('Capsule_pooled_N_%s_fold%d.mat',tasks{k},f)),'OUT');
        models{k,f} = S.OUT;
    end
end
for k = 1:2
    task = tasks{k};
    rawScore = raw.scores.(task);
    y = rawScore.class(R.pairIndex);
    refs = R.([task 'Refs']);
    reference = nan(height(pairs),numel(R.time));
    for f = 1:5
        idx = find(pairs.Fold==f);
        model = models{k,f};
        control = models{3-k,f};
        byPair = cellfun(@(v) double(v(:)),refs(idx),'UniformOutput',false);
        trial = unique(vertcat(byPair{:}));
        assert(all(ismember(trial,model.trainingTrial)) && all(a(trial,9)==1));
        assert(~any(ismember(trial,[pairs.CorrectTrial(idx);pairs.ErrorTrial(idx)])));
        [referenceClass, output, offset] = score_capsule_trial_timecourse(model,trial,R,a);
        [qRef,~] = design(model,a(trial,1));
        [~,controlRef] = design(control,a(trial,1));
        [qTest,testClass] = design(model,pairs.Stimulus(idx));
        [~,controlTest] = design(control,pairs.Stimulus(idx));
        assert(isequal(testClass,y(idx)));
        for i = 1:numel(idx)
            j = idx(i);
            [hasRef,loc] = ismember(double(refs{j}),trial);
            assert(~isempty(loc) && all(hasRef));
            assert(all(a(trial(loc),11)==pairs.Day(j)) && all(qRef(loc)==qTest(i)));
            assert(all(referenceClass(loc)==-y(j)) && all(controlRef(loc)==controlTest(i)));
            assert(max(abs(y(j)*offset(loc)-rawScore.fixedOffset(R.pairIndex(j))))<1e-10);
            reference(j,:) = y(j)*mean(output(loc,:),1);
        end
    end
    assert(all(isfinite(reference(:))));
    rawCorrect = rawScore.correct(R.pairIndex,:);
    rawError = rawScore.error(R.pairIndex,:);
    correct = rawCorrect-reference;
    error = rawError-reference;
    maxGapChange = max(abs((correct-error)-(rawCorrect-rawError)),[],'all');
    assert(maxGapChange<1e-10,'The shared reference changed the paired outcome contrast.');
    before = R.time<0;
    early = R.time>=40 & R.time<120;
    late = R.time>=300 & R.time<500;
    summary = tableMean([rawCorrect;rawError;correct;error],height(pairs),{before,early,late});
    nRef = cellfun(@numel, refs);
    fprintf('%s: %d pairs; %d-%d references per pair (median %.1f); max gap change %.3g.\n', ...
        task,height(pairs),min(nRef),max(nRef),median(nRef),maxGapChange);
    disp(summary);
    T.([task '_correct']) = mean(correct,1)';
    T.([task '_error']) = mean(error,1)';
    pairs.([task '_NReference']) = nRef;
    scores.(task) = struct('correct',correct,'error',error, ...
        'reference',reference,'referenceTrial',{refs},'summary',summary);
end
fprintf('%d matched pairs, %d from the same acquisition block.\n',height(pairs),nnz(pairs.SameBlock));
stem = fullfile(outputDir,'Nilson_correct_error_opposite_reference');
writetable(T,[stem '.csv']);
writetable(pairs,[stem '_pairs.csv']);
save([stem '.mat'],'T','pairs','scores');
end

function [quartet,label] = design(model,stimulus)
p = model.preprocessing{1};
[found,i] = ismember(stimulus,p.stimulus);
assert(all(found));
quartet = p.stimulusQuartet(i);
label = p.stimulusClass(i);
end

function T = tableMean(x,n,windows)
values = nan(4,numel(windows));
for outcome = 1:4
    rows = (outcome-1)*n+(1:n);
    for w = 1:numel(windows)
        values(outcome,w) = mean(x(rows,windows{w}),'all');
    end
end
T = array2table(values,'RowNames',{'RawCorrect','RawError','OppositeRefCorrect','OppositeRefError'}, ...
    'VariableNames',{'Pre','Early40to120','Late300to500'});
end
