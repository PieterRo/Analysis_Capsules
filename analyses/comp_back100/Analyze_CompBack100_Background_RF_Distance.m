function OUT = Analyze_CompBack100_Background_RF_Distance(varargin)
% Test whether background-RF responses depend on nearby animal attention.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'Threshold',0.7);
addParameter(p,'DistanceEdgesDeg', ...
    [0 0.5 1 1.5 2 3 4 5 7.5 10 15 20 30]);
parse(p,varargin{:});
opt = p.Results;
metadataDir = fullfile(char(opt.OutputRoot),'metadata');
figureDir = fullfile(char(opt.OutputRoot),'figures');
responseFile = fullfile(metadataDir,'comp_back100_responses_3window_raw_N.mat');
rfFile = fullfile(metadataDir,'comp_back100_rf_visible_object_N.mat');
selectionFile = fullfile(metadataDir,'comp_back100_visual_responsiveness_object_windows_N.mat');
geometryFile = fullfile(cfg.extrasRoot,'monkeyN','_logs','temp_figs.mat');
sessionFile = fullfile(cfg.extrasRoot,'monkeyN','_logs', ...
    'ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat');
calibrationFile = fullfile(cfg.extrasRoot,'monkeyN','RFs','BarMap_Nilson.mat');
assert(isfile(responseFile) && isfile(rfFile) && isfile(selectionFile) && ...
    isfile(geometryFile) && isfile(sessionFile) && isfile(calibrationFile), ...
    'Required CompBack100 inputs are missing.');
A = load(responseFile,'OUT'); R = A.OUT;
A = load(rfFile,'OUT'); RF = A.OUT;
A = load(selectionFile,'OUT'); siteTable = A.OUT.siteTable;
A = load(geometryFile,'temp_figures');
objects = {A.temp_figures.class1_complexity4, ...
    A.temp_figures.class2_complexity4};
S = load(sessionFile,'ALLMAT','ALLCOORDS');
A = load(calibrationFile,'pixperdeg');
pixelsPerDegree = double(A.pixperdeg);
edges = double(opt.DistanceEdgesDeg(:).');
assert(isfinite(pixelsPerDegree) && pixelsPerDegree>0 && ...
    numel(edges)>=3 && edges(1)==0 && all(diff(edges)>0));
assert(isequal(size(R.meanAct),[1024 320 3]) && ...
    isequal(double(R.timeWindows),[-200 0;40 240;300 500]) && ...
    isequal(size(S.ALLMAT),[320 8]) && ...
    isequal(double(siteTable.site),(1:1024).'), ...
    'Response, selection, or stimulus definitions changed.');
trialCounts = double(reshape(R.nObservations(1,:,1),[],1));
assert(all(trialCounts>=2),'Some stimuli lack two correct trials.');

areas = ["V1";"V4";"IT"];
allSamples = cell(3,1);
selectedCounts = zeros(3,1);
for a = 1:3
    if a==3
        score = siteTable.itQuartetMax;
    else
        score = siteTable.maxFour;
    end
    sites = double(siteTable.site(siteTable.area==areas(a) & ...
        RF.inBounds & isfinite(score) & score>opt.Threshold));
    selectedCounts(a) = numel(sites);
    assert(~isempty(sites) && all(isfinite(siteTable.muSpont(sites))) && ...
        all(siteTable.sdSpont(sites)>0));
    mu = double(siteTable.muSpont(sites));
    sd = double(siteTable.sdSpont(sites));
    capacity = numel(sites)*80*2;
    siteColumn = zeros(capacity,1);
    quartetColumn = zeros(capacity,1);
    backgroundColumn = zeros(capacity,1);
    nearestAnimal = zeros(capacity,1);
    distanceDeg = nan(capacity,1);
    nearZ = nan(capacity,2);
    farZ = nan(capacity,2);
    next = 0;
    displayXY = [RF.xRF(sites),RF.yRF(sites)];
    for q = 1:80
        stimuli = 4*(q-1)+(1:4);
        rows = double(S.ALLMAT(stimuli,:));
        assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
            all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))), ...
            'Quartet design changed.');
        coords = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
        [transforms,info] = recover_comp4_object_transforms( ...
            objects,rows(1,:),coords);
        assert(info.secondaryReflected==RF.secondaryReflection(q), ...
            'Geometry and RF visibility disagree.');
        onBackground = ~RF.onCrocodile(sites,q) & ...
            ~RF.onMonkey(sites,q);
        ids = find(onBackground);
        if isempty(ids); continue; end
        d = nan(numel(ids),2);
        for object = 1:2
            polygon = apply_comp4_similarity( ...
                double([objects{object}.X(:),objects{object}.Y(:)]), ...
                transforms{object});
            d(:,object) = polygonDistance(displayXY(ids,:),polygon) / ...
                pixelsPerDegree;
        end
        [nearest,nearClass] = min(d,[],2);
        assert(all(nearest>=0 & isfinite(nearest)));
        for bg = 1:2
            pair = stimuli([bg bg+2]);
            primaryClass = rows(1,5);
            attendedClass = [3-primaryClass,primaryClass];
            assert(all(rows([bg bg+2],8)==bg) && ...
                rows(bg,4)==1 && rows(bg+2,4)==2);
            nearIndex = 1 + (nearClass==attendedClass(2));
            farIndex = 3-nearIndex;
            zNear = nan(numel(ids),2);
            zFar = nan(numel(ids),2);
            for w = 1:2
                responses = double(R.meanAct(sites(ids),pair,w+1));
                linearNear = sub2ind(size(responses), ...
                    (1:numel(ids)).',nearIndex);
                linearFar = sub2ind(size(responses), ...
                    (1:numel(ids)).',farIndex);
                zNear(:,w) = (responses(linearNear)-mu(ids))./sd(ids);
                zFar(:,w) = (responses(linearFar)-mu(ids))./sd(ids);
            end
            keep = all(isfinite(zNear) & isfinite(zFar),2);
            kept = find(keep);
            dest = next+(1:numel(kept));
            siteColumn(dest) = sites(ids(kept));
            quartetColumn(dest) = q;
            backgroundColumn(dest) = bg;
            nearestAnimal(dest) = nearClass(kept);
            distanceDeg(dest) = nearest(kept);
            nearZ(dest,:) = zNear(kept,:);
            farZ(dest,:) = zFar(kept,:);
            next = next+numel(kept);
        end
    end
    use = (1:next).';
    allSamples{a} = table(siteColumn(use),quartetColumn(use), ...
        backgroundColumn(use),nearestAnimal(use),distanceDeg(use), ...
        nearZ(use,1),farZ(use,1),nearZ(use,2),farZ(use,2), ...
        'VariableNames',{'site','quartet','background','nearestAnimal', ...
        'distanceDeg','earlyNearZ','earlyFarZ','lateNearZ','lateFarZ'});
    jungle = allSamples{a}(allSamples{a}.background==1,:);
    city = allSamples{a}(allSamples{a}.background==2,:);
    assert(isequal(jungle{:,{'site','quartet','nearestAnimal', ...
        'distanceDeg'}},city{:,{'site','quartet','nearestAnimal', ...
        'distanceDeg'}}), ...
        'Backgrounds have unmatched site-quartet samples.');
end

summaryRows = cell(3,2,numel(edges)-1,3);
for a = 1:3
    samples = allSamples{a};
    for w = 1:2
        if w==1
            near = samples.earlyNearZ;
            far = samples.earlyFarZ;
        else
            near = samples.lateNearZ;
            far = samples.lateFarZ;
        end
        for b = 1:numel(edges)-1
            inBin = samples.distanceDeg>=edges(b) & ...
                samples.distanceDeg<edges(b+1);
            for group = 0:2
                take = inBin;
                if group>0
                    take = take & samples.nearestAnimal==group;
                end
                ids = unique(samples.site(take));
                siteNear = nan(numel(ids),1);
                siteFar = nan(numel(ids),1);
                for i = 1:numel(ids)
                    own = take & samples.site==ids(i);
                    siteNear(i) = mean(near(own));
                    siteFar(i) = mean(far(own));
                end
                siteDelta = siteNear-siteFar;
                n = numel(ids);
                semNear = NaN; semFar = NaN; semDelta = NaN;
                if n>1
                    semNear = std(siteNear)/sqrt(n);
                    semFar = std(siteFar)/sqrt(n);
                    semDelta = std(siteDelta)/sqrt(n);
                end
                summaryRows{a,w,b,group+1} = table( ...
                    areas(a),w,edges(b),edges(b+1),group, ...
                    nnz(take),n,mean(siteNear),semNear, ...
                    mean(siteFar),semFar,mean(siteDelta),semDelta, ...
                    'VariableNames',{'area','windowIndex', ...
                    'distanceLowDeg','distanceHighDeg','nearestClass', ...
                    'nObservations','nSites','nearMeanZ','nearSemZ', ...
                    'farMeanZ','farSemZ','deltaMeanZ','deltaSemZ'});
            end
        end
    end
end
summary = vertcat(summaryRows{:});
if ~isfolder(figureDir); mkdir(figureDir); end
figureFiles = strings(2,1);
for w = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[20 20 1600 1450]);
    layout = tiledlayout(h,3,2,'Padding','compact','TileSpacing','compact');
    for a = 1:3
        ax = nexttile(layout,(a-1)*2+1);
        hold(ax,'on');
        rows = summary.area==areas(a) & summary.windowIndex==w & ...
            summary.nearestClass==0 & summary.nSites>=20;
        x = (summary.distanceLowDeg(rows)+summary.distanceHighDeg(rows))/2;
        errorbar(ax,x,summary.nearMeanZ(rows),summary.nearSemZ(rows), ...
            '-o','Color',[0.82 0.20 0.14],'LineWidth',1.5, ...
            'DisplayName','Nearest animal attended');
        errorbar(ax,x,summary.farMeanZ(rows),summary.farSemZ(rows), ...
            '-o','Color',[0.20 0.43 0.68],'LineWidth',1.5, ...
            'DisplayName','Farther animal attended');
        xlabel(ax,'RF-center distance to nearest animal edge (deg)');
        ylabel(ax,'Response above spontaneous (SD)');
        title(ax,sprintf('%s | %d sites with an in-display RF', ...
            areas(a),selectedCounts(a)));
        legend(ax,'Location','best'); grid(ax,'on');
        ax = nexttile(layout,(a-1)*2+2);
        hold(ax,'on');
        colors = [0.12 0.57 0.53;0.61 0.34 0.66];
        labels = {'Crocodile nearest','Monkey nearest'};
        for animal = 1:2
            rows = summary.area==areas(a) & ...
                summary.windowIndex==w & ...
                summary.nearestClass==animal & summary.nSites>=20;
            x = (summary.distanceLowDeg(rows)+ ...
                summary.distanceHighDeg(rows))/2;
            errorbar(ax,x,summary.deltaMeanZ(rows), ...
                summary.deltaSemZ(rows),'-o', ...
                'Color',colors(animal,:),'LineWidth',1.5, ...
                'DisplayName',labels{animal});
        end
        yline(ax,0,'k:','HandleVisibility','off');
        xlabel(ax,'RF-center distance to nearest animal edge (deg)');
        ylabel(ax,'Near-attended minus far-attended (SD)');
        title(ax,sprintf('%s | paired attention contrast',areas(a)));
        legend(ax,'Location','best'); grid(ax,'on');
    end
    if w==1
        windowText = '40-240 ms';
        stem = 'comp_back100_background_RF_distance_40_240ms';
    else
        windowText = '300-500 ms';
        stem = 'comp_back100_background_RF_distance_300_500ms';
    end
    title(layout,sprintf(['CompBack100 background RFs | %s | jungle + city | ' ...
        'responsive score > %.1f'],windowText,opt.Threshold));
    figureFiles(w) = string(fullfile(figureDir,[stem '.png']));
    print(h,char(figureFiles(w)),'-dpng','-r180');
    close(h);
end
OUT = struct();
OUT.samples = allSamples;
OUT.summary = summary;
OUT.selectedCounts = selectedCounts;
OUT.figureFiles = figureFiles;
OUT.options = opt;
OUT.pixelsPerDegree = pixelsPerDegree;
OUT.rfProvenanceNote = RF.rfProvenanceNote;
OUT.description = ['Only RF centers outside both animals. Distance is ' ...
    'to the nearest displayed polygon edge, in display degrees. ' ...
    'Within each site, quartet, and background, the two foreground ' ...
    'states swap which animal is attended; the RF-local bitmap remains ' ...
    'unchanged. Responses are normalized to pooled spontaneous SD. ' ...
    'Binned means and SEM first average repeated observations per site.'];
OUT.resultFile = fullfile(metadataDir, ...
    'comp_back100_background_RF_distance.mat');
save(OUT.resultFile,'OUT','-v7.3');
writetable(summary,fullfile(metadataDir, ...
    'comp_back100_background_RF_distance_summary.csv'));
disp(summary(summary.nearestClass==0 & ...
    summary.windowIndex==2, ...
    {'area','distanceLowDeg','distanceHighDeg','nObservations', ...
    'nSites','deltaMeanZ'}));
end

function distance = polygonDistance(points,polygon)
polygon = [double(polygon);double(polygon(1,:))];
best = inf(size(points,1),1);
for k = 1:size(polygon,1)-1
    edge = polygon(k+1,:)-polygon(k,:);
    denom = sum(edge.^2);
    if denom==0; continue; end
    fraction = max(0,min(1,((points-polygon(k,:))*edge.')/denom));
    nearest = polygon(k,:)+fraction.*edge;
    best = min(best,sum((points-nearest).^2,2));
end
distance = sqrt(best);
end
