function [class, output, offset] = score_capsule_trial_timecourse(model,trial,M,a)
% Read out a fixed block-corrected pooled decoder on binned trial responses.
day = double(a(trial,11));
block = double(a(trial,10));
stim = double(a(trial,1));
[valid,i] = ismember(trial,M.trial);
assert(all(valid));
nTime = numel(M.time);
output = repmat(model.intercept,numel(trial),nTime);
offset = output(:,1);
first = 1;
for k = 1:numel(model.areas)
    prep = model.preprocessing{k};
    [hasSite,j] = ismember(prep.siteGlobal,M.sites);
    [hasStim,loc] = ismember(stim,prep.stimulus);
    [hasBlock,b] = ismember([day,block],prep.blockKeys,'rows');
    assert(all(hasSite) && all(hasStim) && all(hasBlock));
    q = prep.stimulusQuartet(loc);
    y = prep.stimulusClass(loc);
    if k==1; class = y; else; assert(isequal(class,y)); end
    siteRows = first:first+numel(j)-1;
    assert(isequal(prep.siteGlobal,model.siteGlobal(siteRows)));
    w = model.weights(siteRows);
    resp = double(M.response(i,j,:));
    if strcmp(model.areas{k},'IT')
        [hasDay,id] = ismember(day,model.correctionDayIDs);
        assert(all(hasDay));
        resp = resp.*model.itCorrectionFactors(:,id)';
    end
    z = (resp-prep.blockBaseline(b,:)-prep.quartetMean(q,:)).*prep.quartetAlignment(q,:);
    zero = -prep.quartetMean(q,:).*prep.quartetAlignment(q,:);
    bad = model.siteDayExclusions;
    for n = 1:height(bad)
        z(day==bad.day(n),prep.siteGlobal==bad.siteGlobal(n),:) = 0;
        zero(day==bad.day(n),prep.siteGlobal==bad.siteGlobal(n)) = 0;
    end
    for time = 1:nTime
        output(:,time) = output(:,time)+z(:,:,time)*w;
    end
    offset = offset+zero*w;
    first = siteRows(end)+1;
end
assert(first==numel(model.weights)+1);
end
