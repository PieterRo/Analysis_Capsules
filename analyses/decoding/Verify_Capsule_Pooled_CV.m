function T = Verify_Capsule_Pooled_CV(outputDir)
% Reconstruct held-out scores from the saved model parameters, then bundle folds.
cfg = config();
oldDir = fullfile(cfg.repoRoot,'tmp','fig2_capsule_decoder_accuracy_cv');
if nargin < 1
    outputDir = fullfile(cfg.repoRoot,'tmp','capsule_pooled_decoder_cv');
end
T = table();
for monkey = 'NF'
    if monkey=='N'
        folder = 'Mr Nilson'; dayCol = 11;
    else
        folder = 'Figaro'; dayCol = 10;
    end
    D = load(fullfile(cfg.dataRoot,folder,'ObjAtt_lines_MUA_trials.mat'),'ALLMAT','tb');
    P = load(fullfile(oldDir,['late_means_' monkey '.mat']));
    baseline = load(fullfile(oldDir,['Fig2_capsule_decoder_accuracy_CV_' monkey '_part1.mat']), ...
        'trial','quartet','group','fold');
    assert(all(D.ALLMAT(baseline.trial,9)==1));
    for decoder = ["attention","color"]
        rows = nan(numel(baseline.trial),2);
        models = cell(1,5);
        maxError = 0;
        for f = 1:5
            prefix = sprintf('Capsule_pooled_%s_%s',monkey,decoder);
            path = fullfile(outputDir,sprintf('%s_fold%d.mat',prefix,f));
            M = load(path,'OUT');
            model = M.OUT;
            use = baseline.fold==f;
            trial = baseline.trial(use);
            assert(model.monkey==monkey && model.testFold==f);
            assert(isequal(model.trial,baseline.trial) && isequal(model.fold,baseline.fold) ...
                && isequal(model.quartet,baseline.quartet) && isequal(model.group,baseline.group));
            assert(isequal(model.testTrial,trial) && all(isnan(rows(use,:)),'all'));
            assert(~any(ismember(trial,model.trainingTrial)) ...
                && all(D.ALLMAT(model.trainingTrial,9)==1));
            assert(isequal(reshape(D.tb(model.sampleIndex([1 end])),1,[]),[300 499]));
            parts = cell(1,numel(model.areas));
            for a = 1:numel(parts)
                prep = model.preprocessing{a};
                assert(all(D.ALLMAT(prep.trainingTrial,9)==1) ...
                    && ~any(ismember(trial,prep.trainingTrial)));
                [hasTrial,i] = ismember(trial,P.allTrials);
                [hasSite,j] = ismember(prep.siteGlobal,P.allSites);
                [hasStim,loc] = ismember(D.ALLMAT(trial,1),prep.stimulus);
                assert(all(hasTrial) && all(hasSite) && all(hasStim));
                assert(isequal(prep.stimulusClass(loc),model.label));
                q = prep.stimulusQuartet(loc);
                resp = P.response(i,j);
                day = D.ALLMAT(trial,dayCol);
                if strcmp(model.areas{a},'IT')
                    [hasDay,k] = ismember(day,model.correctionDayIDs);
                    assert(all(hasDay));
                    resp = resp.*model.itCorrectionFactors(:,k)';
                end
                block = (resp-prep.quartetMean(q,:)).*prep.quartetAlignment(q,:);
                bad = model.siteDayExclusions;
                for b = 1:height(bad)
                    block(day==bad.day(b),prep.siteGlobal==bad.siteGlobal(b)) = 0;
                end
                parts{a} = block;
            end
            assert(isequal(vertcatSites(model.preprocessing),model.siteGlobal));
            score = [parts{:}]*model.weights+model.intercept;
            err = max(abs(score-model.score));
            assert(err<1e-10,'Held-out scores did not reconstruct from the saved model.');
            maxError = max(maxError,err);
            rows(use,:) = [model.label score];
            models{f} = model;
        end
        assert(all(isfinite(rows(:))) && isequal(unique(rows(:,1)),[-1;1]));
        positive = rows(:,1)==1;
        acc = 50*(mean(rows(positive,2)>=0)+mean(rows(~positive,2)<0));
        counts = arrayfun(@(m) nnz(m.weights),[models{:}]);
        trainingCounts = cellfun(@(m) numel(m.trainingTrial),models);
        row = table(string(monkey),decoder,acc,size(rows,1),models{1}.nEligible, ...
            min(trainingCounts),max(trainingCounts),numel(models{1}.siteGlobal), ...
            min(counts),max(counts),maxError, ...
            'VariableNames',{'Monkey','Decoder','BalancedAccuracyPct','HeldOutTrials', ...
            'SharedEligibleCorrectTrials','MinTrainingTrials','MaxTrainingTrials', ...
            'CandidateSites','MinNonzeroSites','MaxNonzeroSites','ScoreReconstructionError'});
        T = [T;row]; %#ok<AGROW>
        heldout = table(baseline.trial,baseline.fold,rows(:,1),rows(:,2), ...
            'VariableNames',{'Trial','Fold','TrueClass','Score'});
        save(fullfile(outputDir,[prefix '.mat']),'models','heldout','row','-v7');
    end
end
disp(T);
writetable(T,fullfile(outputDir,'Capsule_pooled_CV_summary.csv'));
end

function sites = vertcatSites(prep)
sites = cellfun(@(r) r.siteGlobal,prep,'UniformOutput',false);
sites = vertcat(sites{:});
end
