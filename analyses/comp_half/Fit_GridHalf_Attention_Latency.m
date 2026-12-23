function OUT = Fit_GridHalf_Attention_Latency(monkey,cacheDir,outputRoot,varargin)
% Grid-pair counterpart of the CompHalf growth-cone latency analyses.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root,fullfile(root,'core','rf'),fullfile(root,'core','decoding'));
cfg = config();
p = inputParser;
addParameter(p,'Train','all');
addParameter(p,'Evaluate','all');
addParameter(p,'BootstrapIterations',300);
parse(p,varargin{:});
opt = p.Results;
assert(ismember(opt.Train,{'all','intact'}) && ismember(opt.Evaluate,{'all','intact'}) && ...
    (~strcmp(opt.Train,'intact') || strcmp(opt.Evaluate,'intact')));
metadata = fullfile(outputRoot,'metadata');
stem = sprintf('GridHalf_%s_train_%s_eval_%s',monkey,opt.Train,opt.Evaluate);
resultFile = fullfile(metadata,[stem '.mat']);
assert(~isfile(resultFile),'Grid timing output already exists.');
P = load(fullfile(metadata,['GridHalf_growth_predictors_' monkey '.mat']),'OUT');
P = P.OUT;
if strcmp(monkey,'N')
    localName = 'Mr Nilson';
    area = [repmat("V1",512,1);repmat("V4",256,1);repmat("IT",256,1)];
    threshold = 0.7;
else
    localName = 'Figaro';
    area = figaro_comp_half_area_map();
    threshold = 0.5;
end
source = fullfile(cfg.dataRoot,localName,'back_grid_half_NEW1', ...
    'ObjAtt_back_grid_half_NEW1_trial_metadata.mat');
S = load(source,'ALLMAT','tb');
T = double(S.ALLMAT);
assert(isequal(double(S.tb(:)).',-200:499) && all(T(:,10)==1));
assert(isequal(T(:,1:9),double(P.stimulusDesign(T(:,1),:))));
cache = fullfile(cacheDir,['GridHalf_raw_moments_' monkey '.h5']);
W = h5read(cache,'/windows');
assert(isequal(size(W),[1024 size(T,1) 4]));
n = size(T,1);
nPairs = size(P.pair,1);
layout = ceil(T(:,1)/2);
positive = T(:,4)==2;
assert(isequal(T(:,1),P.pair(sub2ind(size(P.pair),layout,1+double(positive)))));
choices = cell(nPairs,2);
pairCounts = zeros(nPairs,2);
pairedWithinDay = false(nPairs,1);
for k = 1:nPairs
    for r = 1:2
        choices{k,r} = find(layout==k & positive==(r==2));
        pairCounts(k,r) = numel(choices{k,r});
    end
    pairedWithinDay(k) = ~isempty(intersect(T(choices{k,1},11),T(choices{k,2},11)));
end
eligible = all(pairCounts>=2,2);
train = eligible & (~strcmp(opt.Train,'intact') | ~P.isChimera);
eval = eligible & (~strcmp(opt.Evaluate,'intact') | ~P.isChimera);
mu = mean(W(:,:,1),2,'omitnan');
v = mean(W(:,:,4),2,'omitnan')-mu.^2;
nBase = sum(isfinite(W(:,:,1)),2);
sd = sqrt(max(0,v).*nBase./(nBase-1));
[visibleMax,itMax,stimMean] = visualScores(W,layout,T(:,1),P,mu,sd);
stable = isfinite(mu) & isfinite(sd) & sd>0 & ...
    ~ismember((1:1024).',analysis_excluded_sites(monkey));
areas = ["V1";"V4";"IT"];
methods = ["elastic_net";"dprime"];
t = -195.5:10:494.5;
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(260927,'twister');
results = cell(3,2);
allRows = cell(3,2);
groupRows = cell(3,2);
for a = 1:3
    name = areas(a);
    if name=="IT"
        pass = itMax > threshold;
    else
        pass = visibleMax > threshold;
    end
    use = area==name & stable & pass;
    if name=="IT" && strcmp(monkey,'F')
        use = use & any(isfinite(P.growthCone(:,eligible)),2);
    end
    sites = find(use);
    fprintf('%s %s: %d visually responsive sites; %d eligible layouts (%d training, %d test).\n', ...
        monkey,name,numel(sites),nnz(eligible),nnz(train),nnz(eval));
    if isempty(sites)
        error('No visually responsive grid sites for %s %s.',monkey,name);
    end
    sign = double(P.objectCode(sites,:)==1)-double(P.objectCode(sites,:)==2);
    distances = P.growthCone(sites,:);
    groups = distanceGroups(distances,eligible,monkey);
    ids = sites(1):sites(end);
    B = h5read(cache,'/bins',[ids(1) 1 1],[numel(ids) n 70]);
    B = B(sites-sites(1)+1,:,:);
    assert(isequal(size(B),[numel(sites) n 70]));
    rawContrast = nan(numel(sites),nPairs,70,'single');
    for k = find(eligible).'
        rawContrast(:,k,:) = mean(B(:,choices{k,2},:),2,'omitnan') ...
            -mean(B(:,choices{k,1},:),2,'omitnan');
    end
    clear B
    [beta,acc] = elasticWeights(W(sites,:,3),mu(sites),sd(sites),sign, ...
        layout,positive,train,name);
    for method = 1:2
        tag = methods(method);
        methodGroups = groups;
        if method==1
            weight = beta./sd(sites);
            den = ones(1,nPairs);
            scorable = eval;
            nSites = numel(sites);
            okSite = true(size(sites));
            fittedWeight = beta;
        else
            [d,scale] = dprimeWeights(W(sites,:,3),stimMean(sites,:,:), ...
                mu(sites),sign,choices,train,monkey,opt.Train);
            okSite = any(groups>0,2);
            if strcmp(monkey,'F') && name~="IT"
                okSite = P.inFrame(sites);
            end
            fittedWeight = d;
            validD = isfinite(d) & isfinite(scale) & scale>0 & okSite;
            d(~validD) = 0;
            scale(~validD) = 1;
            weight = d./scale;
            den = sum(abs(d).*abs(sign),1);
            scorable = eval & den(:)>0;
            den(den==0) = 1;
            nSites = nnz(okSite);
            methodGroups(~okSite,:) = 0;
        end
        trace = double(rawContrast).*reshape(weight,[],1,1).* ...
            reshape(sign,[],nPairs,1)./reshape(den,1,nPairs,1);
        assert(~any(any(~isfinite(trace),3) & methodGroups>0,'all'), ...
            'A scored site-layout has no finite trial averages.');
        trace(~isfinite(trace)) = 0;
        methodGroups(:,~scorable) = 0;
        curve = nan(6,70);
        x = nan(6,1);
        legacyX = x;
        nGroups = zeros(6,1);
        nGroupSites = nGroups;
        nGroupObservations = nGroups;
        legacyDistances = P.compHalfCalibrationGrowthCone(sites,:);
        groupMask = cell(6,1);
        groupTrace = cell(6,1);
        for g = 1:6
            k = methodGroups==g;
            groupMask{g} = double(k(okSite,:));
            nGroups(g) = nnz(any(k,1));
            nGroupSites(g) = nnz(any(k,2));
            nGroupObservations(g) = nnz(k);
            v = reshape(sum(trace.*k,1),nPairs,70);
            curve(g,:) = mean(v(any(k,1),:),1);
            groupTrace{g} = reshape(trace(okSite,:,:).*k(okSite,:),nSites,nPairs*70);
            x(g) = median(distances(k));
            legacyX(g) = median(legacyDistances(k));
        end
        reconstructed = zeros(nPairs,70);
        for g = 1:6
            reconstructed = reconstructed + reshape(sum(groupTrace{g},1),nPairs,70);
        end
        expected = reshape(sum(trace.*(methodGroups>0),1),nPairs,70);
        assert(max(abs(expected-reconstructed),[],'all')<1e-8);
        [Y,status,yFit,t50,A] = fitPoint(curve,t,x);
        selected = true(6,1);
        if name=="IT"; selected(1)=false; end
        slope = NaN;
        allSix = NaN;
        legacySlope = NaN;
        slopeCI = [NaN NaN];
        t50CI = nan(6,2);
        bootSlope = nan(opt.BootstrapIterations,1);
        if status=="ok"
            slope = fitLine(x,t50,selected);
            allSix = fitLine(x,t50,true(6,1));
            legacySlope = fitLine(legacyX,t50,selected);
            bootT50 = nan(opt.BootstrapIterations,6);
            for h = 1:opt.BootstrapIterations
                draw = accumarray(randi(nSites,nSites,1),1,[nSites 1]).';
                v = nan(6,70);
                for g = 1:6
                    present = draw*groupMask{g}>0;
                    values = reshape(draw*groupTrace{g},nPairs,70);
                    v(g,:) = mean(values(present,:),1);
                end
                try
                    [~,s,~,y] = fitPoint(v,t,x);
                    if s=="ok"
                        bootSlope(h) = fitLine(x,y,selected);
                        bootT50(h,:) = y.';
                    end
                catch
                    % Preserve failed bootstrap estimates as missing.
                end
            end
            good = isfinite(bootSlope);
            if any(good)
                slopeCI = prctile(bootSlope(good),[2.5 97.5]);
                t50CI = prctile(bootT50(good,:),[2.5 97.5],1).';
            end
        end
        nOutside = nnz(isfinite(t50) & (t50<80 | t50>450));
        R = struct('sites',sites,'sitesInMethod',sites(okSite), ...
            'weights',fittedWeight,'sign',sign,'groupByPair',methodGroups, ...
            'curve',curve,'baselineCorrected',Y,'fit',yFit,'t50',t50, ...
            'amplitude',A,'bootSlope',bootSlope,'slopeCI',slopeCI, ...
            'growthMedian',x,'legacyGrowthMedian',legacyX,'status',status);
        results{a,method} = R;
        slopeAccuracy = NaN;
        if method==1; slopeAccuracy = acc; end
        allRows{a,method} = table(string(monkey),name,tag,string(opt.Train),string(opt.Evaluate), ...
            nSites,nnz(any(methodGroups>0,2)),nnz(weight),nnz(train),nnz(scorable), ...
            min(x),max(x),slope,allSix,legacySlope,slopeCI(1),slopeCI(2), ...
            nnz(isfinite(bootSlope)),nOutside,slopeAccuracy,status, ...
            'VariableNames',{'monkey','area','method','train','evaluation', ...
            'nSites','nRFSites','nNonzeroWeights','nTrainPairs','nScorablePairs', ...
            'minMedianGrowth','maxMedianGrowth','primarySlope','allSixSlope', ...
            'slopeUsingLegacyCalibration','ciLow','ciHigh','nValidBootstrap', ...
            'nExtrapolatedT50','elasticInSampleAccuracy','status'});
        groupRows{a,method} = table(repmat(string(monkey),6,1),repmat(name,6,1), ...
            repmat(tag,6,1),repmat(string(opt.Train),6,1),repmat(string(opt.Evaluate),6,1), ...
            (1:6).',selected,nGroups,nGroupSites,nGroupObservations,x,legacyX,t50, ...
            t50CI(:,1),t50CI(:,2), ...
            'VariableNames',{'monkey','area','method','train','evaluation','bin', ...
            'inPrimarySlope','nPairs','nSites','nSitePairs','growthMedian', ...
            'legacyGrowthMedian','t50','t50Low','t50High'});
        fprintf('%s %s %s: slope %.4g [%.4g %.4g], %s, %d RF sites, %d extrapolated bins.\n', ...
            monkey,name,tag,slope,slopeCI(1),slopeCI(2),status, ...
            nnz(any(methodGroups>0,2)),nOutside);
    end
end
OUT = struct('results',{results},'sitesArea',area,'slopeTable',vertcat(allRows{:}), ...
    'groupTable',vertcat(groupRows{:}),'time',t,'options',opt,'pairCounts',pairCounts, ...
    'eligible',eligible,'train',train,'eval',eval,'pairedWithinDay',pairedWithinDay, ...
    'visualThreshold',threshold,'cache',cache,'sourceMetadata',source);
save(resultFile,'OUT','-v7.3');
writetable(OUT.slopeTable,fullfile(metadata,[stem '_slopes.csv']));
writetable(OUT.groupTable,fullfile(metadata,[stem '_bins.csv']));
end

function [v,it,stimMean] = visualScores(W,layout,stimulus,P,mu,sd)
codes = P.objectCode(:,layout);
type = P.isChimera(layout);
v = nan(1024,8);
for a = 1:2
    for k = 1:2
        on = codes==a & (type(:).'==logical(k-1));
        for w = 1:2
            x = W(:,:,w+1);
            x(~on) = NaN;
            v(:,4*(k-1)+2*(a-1)+w) = (mean(x,2,'omitnan')-mu)./sd;
        end
    end
end
v = max(v,[],2,'omitnan');
it = nan(1024,104,2);
stimMean = nan(1024,208,2);
for w = 1:2
    for k = unique(layout).'
        it(:,k,w) = (mean(W(:,layout==k,w+1),2,'omitnan')-mu)./sd;
    end
    for k = unique(stimulus).'
        stimMean(:,k,w) = mean(W(:,stimulus==k,w+1),2,'omitnan');
    end
end
it = max(it,[],[2 3],'omitnan');
end

function g = distanceGroups(x,eligible,monkey)
g = zeros(size(x),'uint8');
valid = isfinite(x) & eligible.';
if strcmp(monkey,'N')
    z = sort(x(valid));
    if numel(z)<6; return; end
    i = floor((1:5)*numel(z)/6);
    edges = [-Inf;reshape((z(i)+z(i+1))/2,[],1);Inf];
    if any(diff(edges)<=0); return; end
    g(valid) = uint8(discretize(x(valid),edges));
else
    for k = find(eligible).'
        ids = find(valid(:,k));
        [~,order] = sort(x(ids,k));
        n = numel(order);
        if n>0
            g(ids(order),k) = uint8(floor((0:n-1)*6/n)+1);
        end
    end
end
end

function [weights,accuracy] = elasticWeights(v,mu,sd,sign,layout,positive,train,name)
if name=="IT"
    sign(sign==0) = 1;
end
rows = train(layout);
y = positive(rows);
q = layout(rows);
z = single((v(:,rows)-mu)./sd).';
for k = find(train).'
    j = q==k;
    z(j,:) = (z(j,:)-mean(z(j,:),1)).*sign(:,k).';
end
variable = std(z,0,1)>1e-8;
assert(nnz(variable)>=2 && all(isfinite(z(:))), ...
    'Grid elastic-net training lacks usable sites.');
[B,stats] = lassoglm(double(z(:,variable)),y,'binomial','Alpha',0.25, ...
    'NumLambda',12,'LambdaRatio',0.05,'CV','resubstitution');
weights = zeros(size(v,1),1);
weights(variable) = B(:,1);
accuracy = mean((double(z)*weights+stats.Intercept(1)>0)==y);
end

function [d,scale] = dprimeWeights(v,stimMean,mu,sign,choices,train,monkey,subset)
if strcmp(monkey,'F') && strcmp(subset,'intact')
    useStim = ismember(ceil((1:208)/2),find(train));
else
    useStim = true(1,208);
end
scale = max(stimMean(:,useStim,:),[],[2 3],'omitnan')-mu;
n = size(v,1);
first = zeros(n,2);
second = first;
count = zeros(n,1);
total = zeros(n,1);
for k = find(train).'
    a = v(:,choices{k,1});
    b = v(:,choices{k,2});
    w = min(sum(isfinite(a),2),sum(isfinite(b),2));
    swap = sign(:,k)==-1;
    valid = sign(:,k)~=0 & w>0;
    moments = [mean(b,2,'omitnan'),mean(a,2,'omitnan')];
    squares = [mean(b.^2,2,'omitnan'),mean(a.^2,2,'omitnan')];
    moments(swap,:) = moments(swap,[2 1]);
    squares(swap,:) = squares(swap,[2 1]);
    first(valid,:) = first(valid,:)+w(valid).*moments(valid,:);
    second(valid,:) = second(valid,:)+w(valid).*squares(valid,:);
    total(valid) = total(valid)+w(valid);
    count(valid) = count(valid)+1;
end
first = first./total;
second = second./total;
sd = sqrt(mean(max(0,second-first.^2),2));
d = (first(:,1)-first(:,2))./sd;
d(count<5 | sd<=0) = NaN;
end

function [Y,status,yFit,t50,A] = fitPoint(curve,t,x)
Y = curve-mean(curve(:,t>=-150 & t<=-1),2);
t50 = nan(6,1);
A = t50;
yFit = nan(size(Y));
status = "insufficient_support";
if any(~isfinite(Y(:))) || any(~isfinite(x)) || any(diff(x)<=0); return; end
G = struct('groupMeanSigned',Y,'timeWindows',[t(:) t(:)], ...
    'groupSummary',table((1:6).',x,x,'VariableNames',{'groupIdx','alongMin','alongMax'}));
F = fit_grouped_alonggc_sigmoid_sharedslope(G,'fitStartMs',80,'fitEndMs',450, ...
    'smoothW',1,'plotMode','none','useT50SEWeightedRegression',false,'verbose',false);
t50 = F.summary.t50;
A = F.summary.A;
yFit = F.yFit;
status = "ok";
if F.exitflag<=0 || any(~isfinite(t50)) || any(A<=0)
    status = "fit_not_identifiable";
end
end

function s = fitLine(x,y,keep)
b = [ones(nnz(keep),1) x(keep)]\y(keep);
s = b(2);
end
