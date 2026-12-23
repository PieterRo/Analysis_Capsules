function compare_background_centering(analysisRoot, outputDir)
% Replay the saved IT fits, then change only how training means are grouped.

stem = 'comp_back100_V1_V4_attention_IT_animal_decoder_noise';
names = {'Nilson','Figaro'};
summaries = cell(2,1);
scores = cell(2,1);
fits = cell(2,2,2);
for a = 1:2
    figaro = a==2;
    if figaro
        path = fullfile(analysisRoot,'FigaroCompBack100','metadata',['figaro_' stem '.mat']);
    else
        path = fullfile(analysisRoot,'CompBack100','metadata',[stem '.mat']);
    end
    A = load(path,'OUT');
    A = A.OUT;
    fold = A.foldIndex;
    sites = A.models{3,1}.sites;
    assert(isequal(sites,A.models{3,2}.sites));
    if figaro
        C = load(A.sourceTrialResponseFile,'sites','siteResponse','sourceTrialFile');
        S = load(A.sourceSelectionFile,'OUT');
        N = S.OUT.siteTable;
        m = matfile(C.sourceTrialFile);
        info = double(m.ALLMAT);
        trial = (1:size(info,1)).';
        [found,col] = ismember(sites,C.sites);
        assert(all(found) && numel(sites)==177 && numel(trial)==2880);
        response = double(C.siteResponse(:,col))./N.sdSpont(sites).';
        block = info(:,10)-5;
        alpha = A.options.Alpha;
        nLambda = A.options.NumLambda;
        expectedAcc = A.accuracy(3,:);
    else
        D = load(A.sourceDecoderFile,'OUT');
        S = load(D.OUT.sourceSelectionFile,'OUT');
        N = S.OUT.siteTable;
        m = matfile(A.sourceTrialFile);
        trial = A.trialIndex;
        allInfo = double(m.ALLMAT);
        info = allInfo(trial,:);
        block = ones(size(trial));
        time = double(m.tb(1,:));
        late = find(time>=300 & time<500);
        assert(numel(late)==200 && numel(sites)==135 && numel(trial)==1920);
        cache = fullfile(outputDir,'nilson_late_it_cache.mat');
        if isfile(cache)
            Q = load(cache,'raw','sites','trial');
            assert(isequal(sites,double(Q.sites)) && isequal(trial,double(Q.trial)));
            response = Q.raw;
        else
            response = nan(numel(trial),numel(sites));
            firstSite = min(sites);
            lastSite = max(sites);
            for i = 1:40:numel(trial)
                rows = i:min(i+39,numel(trial));
                firstTrial = trial(rows(1));
                raw = double(m.ALLMUA(firstSite:lastSite,firstTrial:trial(rows(end)),late));
                x = raw(sites-firstSite+1,trial(rows)-firstTrial+1,:);
                response(rows,:) = mean(x,3,'omitnan').';
            end
        end
        response = (response-N.muSpont(sites).')./N.sdSpont(sites).';
        alpha = D.OUT.options.Alpha;
        nLambda = D.OUT.options.NumLambda;
        expectedAcc = [A.accuracy.fold1(3),A.accuracy.fold2(3)];
    end
    assert(all(info(:,9)==1) && all(isfinite(response(:))) && numel(fold)==numel(trial));
    fprintf('%s: loaded late responses; replaying original and background-centered fits.\n',names{a});
    stimulus = info(:,1);
    quartet = ceil(stimulus/4);
    background = info(:,8);
    assert(isequal(unique(background),[1;2]));
    assert(all(background==1+mod(stimulus-1,2)),'Unexpected background encoding.');
    front = info(:,5);
    front(info(:,4)==1) = 3-front(info(:,4)==1);
    label = front==2;
    if ~figaro
        assert(isequal(label,A.attendedAnimalCode==2) && isequal(stimulus,A.stimulus));
    end
    [~,~,baseGroup] = unique([quartet block],'rows');
    [~,~,bgGroup] = unique([quartet block background],'rows');
    for g = unique(bgGroup).'
        assert(numel(unique(label(bgGroup==g)))==2);
    end

    % Replay fold assignment and the four earlier V1/V4 inner partitions.
    rng(A.options.RandomSeed,'twister');
    rebuiltFolds = zeros(size(fold));
    for s = unique(stimulus).'
        for b = unique(block).'
            rows = find(stimulus==s & block==b);
            assert(numel(rows)>=2);
            rows = rows(randperm(numel(rows)));
            rebuiltFolds(rows) = 1+mod(0:numel(rows)-1,2);
        end
    end
    assert(isequal(rebuiltFolds,fold),'Original outer split did not replay.');
    for area = 1:2
        for k = 1:2
            cvpartition(nnz(fold~=k),'KFold',3);
        end
    end

    out = nan(numel(fold),2);
    for k = 1:2
        train = fold~=k;
        cp = cvpartition(nnz(train),'KFold',3);
        for v = 1:2
            if v==1
                groups = baseGroup;
            else
                groups = bgGroup;
            end
            features = response;
            for g = unique(groups).'
                inGroup = groups==g;
                rows = train & inGroup;
                assert(any(rows & label) && any(rows & ~label));
                features(inGroup,:) = response(inGroup,:) - mean(response(rows,:),1);
            end
            variable = std(features(train,:),0,1)>1e-8;
            [B,stats] = lassoglm(features(train,variable),label(train), ...
                'binomial','Alpha',alpha,'NumLambda',nLambda,'CV',cp);
            chosen = stats.Index1SE;
            beta = B(:,chosen);
            intercept = stats.Intercept(chosen);
            out(~train,v) = features(~train,variable)*beta + intercept;
            if v==1
                model = A.models{3,k};
                assert(isequal(variable,model.variable) && ...
                    max(abs(beta-model.weights))<1e-7 && ...
                    abs(intercept-model.intercept)<1e-7 && ...
                    abs(stats.Lambda(chosen)-model.lambda)<1e-9, ...
                    'Original IT coefficients did not replay.');
                assert(abs(mean((out(~train,1)>0)==label(~train))-expectedAcc(k))<1e-12);
            end
            fprintf('%s fold %d, centering %d: %.3f%%\n',names{a},k,v, ...
                100*mean((out(~train,v)>0)==label(~train)));
            fits{a,k,v} = struct('sites',sites,'variable',variable,'weights',beta, ...
                'intercept',intercept,'lambda',stats.Lambda(chosen));
        end
    end
    if ~figaro
        assert(max(abs(out(:,1)-A.itMonkeyPositiveScore))<1e-7);
    end
    assert(all(isfinite(out(:))));
    correct = (out>0)==label;
    delta = double(correct(:,2))-double(correct(:,1));
    [~,~,cluster] = unique(quartet);
    clusterTotal = accumarray(cluster,delta);
    clusterCount = accumarray(cluster,1);
    rng(840+a,'twister');
    sample = randi(numel(clusterTotal),numel(clusterTotal),10000);
    ci = prctile(sum(clusterTotal(sample),1)./sum(clusterCount(sample),1),[2.5 97.5]);
    result = nan(3,10);
    for i = 1:3
        take = true(size(label));
        if i>1
            take = background==(i-1);
        end
        acc = mean(correct(take,:),1);
        result(i,:) = [nnz(take) acc 100*diff(acc) ...
            mean(correct(take & fold==1,:),1) mean(correct(take & fold==2,:),1) ...
            nnz(take & delta>0) nnz(take & delta<0)];
    end
    T = array2table(result,'VariableNames',{'nTrials','originalAccuracy','backgroundAccuracy', ...
        'differencePP','originalFold1','backgroundFold1','originalFold2','backgroundFold2', ...
        'newCorrect','newIncorrect'});
    T.animal = repmat(string(names{a}),3,1);
    T.background = ["All";"Forest";"City"];
    T.deltaCILowPP = [100*ci(1);NaN;NaN];
    T.deltaCIHighPP = [100*ci(2);NaN;NaN];
    summaries{a} = T;
    scores{a} = table(trial,stimulus,quartet,background,block,label,fold,out(:,1),out(:,2), ...
        'VariableNames',{'trial','stimulus','quartet','background','block','attendMonkey', ...
        'fold','originalScore','backgroundScore'});
    fprintf('%s: original weights and both held-out accuracies reproduced.\n',names{a});
    disp(T);
end
summary = vertcat(summaries{:});
writetable(summary,fullfile(outputDir,'CompBack100_IT_background_centering_accuracy.csv'));
save(fullfile(outputDir,'CompBack100_IT_background_centering_results.mat'), ...
    'summary','scores','fits','names','-v7.3');
end
