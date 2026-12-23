function OUT = Plot_CompBack100_Visual_Response_Maps_By_Background(varargin)
% Compare matched jungle/city responses in canonical animal coordinates.

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(scriptDir));
addpath(repoRoot);
addpath(fullfile(repoRoot,'core','comp4'));
cfg = config();
p = inputParser;
addParameter(p,'OutputRoot',fullfile(cfg.resultsRoot,'CompBack100'));
addParameter(p,'Threshold',0.7);
addParameter(p,'WindowMs',[300 500]);
addParameter(p,'OtherObjectDistanceDeg',1);
addParameter(p,'SmoothSigma',15);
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
    'A required CompBack100 input is missing.');
A = load(responseFile,'OUT'); R = A.OUT;
A = load(rfFile,'OUT'); RF = A.OUT;
A = load(selectionFile,'OUT'); siteTable = A.OUT.siteTable;
A = load(geometryFile,'temp_figures');
objects = {A.temp_figures.class1_complexity4, ...
    A.temp_figures.class2_complexity4};
S = load(sessionFile,'ALLMAT','ALLCOORDS');
A = load(calibrationFile,'pixperdeg');
pixelsPerDegree = double(A.pixperdeg);
assert(isfinite(pixelsPerDegree) && pixelsPerDegree>0);
assert(isequal(double(siteTable.site),(1:1024).') && ...
    isequal(size(R.meanAct),[1024 320 3]) && ...
    isequal(size(RF.onMonkey),[1024 80]) && ...
    isequal(size(S.ALLMAT),[320 8]),'Unexpected input dimensions.');
windowIndex = find(all(double(R.timeWindows)==opt.WindowMs(:).',2),1);
assert(~isempty(windowIndex),'Response cache lacks requested window.');
trialCounts = double(reshape(R.nObservations(1,:,windowIndex),[],1));
assert(all(trialCounts>=2) && ...
    all(all(reshape(trialCounts,4,[])>=2)), ...
    'At least one stimulus has fewer than two correct trials.');

areas = ["V1";"V4";"IT"];
objectNames = ["crocodile";"monkey"];
backgroundNames = ["jungle";"city"];
results = cell(2,3,2);
siteCounts = zeros(3,1);
for a = 1:3
    if a==3
        scale = double(siteTable.itQuartetMax);
    else
        scale = double(siteTable.maxFour);
    end
    sites = double(siteTable.site(siteTable.area==areas(a) & ...
        RF.inBounds & isfinite(scale) & scale>opt.Threshold));
    siteCounts(a) = numel(sites);
    assert(~isempty(sites) && all(isfinite(siteTable.muSpont(sites))) && ...
        all(siteTable.sdSpont(sites)>0),'Invalid selected-site normalization.');
    mu = double(siteTable.muSpont(sites));
    sd = double(siteTable.sdSpont(sites));
    for object = 1:2
        samples = cell(1,2);
        for bg = 1:2
            samples{bg} = table();
        end
        for quartet = 1:80
            stimuli = 4*(quartet-1)+(1:4);
            rows = double(S.ALLMAT(stimuli,:));
            assert(isequal(rows(:,[4 8]),[1 1;1 2;2 1;2 2]) && ...
                all(all(rows(:,[2 3 5 6 7])==rows(1,[2 3 5 6 7]))), ...
                'Quartet crossing changed.');
            coords = S.ALLCOORDS.(sprintf('stim_%d',stimuli(1)));
            [transforms,info] = recover_comp4_object_transforms( ...
                objects,rows(1,:),coords);
            assert(info.secondaryReflected==RF.secondaryReflection(quartet), ...
                'Stimulus reconstruction differs from RF visibility.');
            class = object;
            otherClass = 3-object;
            displayXY = [RF.xRF(sites),RF.yRF(sites)];
            transform = transforms{class};
            xy = ((displayXY-transform.targetOrigin)/transform.scale)/ ...
                transform.rotation+transform.sourceOrigin;
            if object==1
                focalOn = RF.onCrocodile(sites,quartet);
                otherOn = RF.onMonkey(sites,quartet);
            else
                focalOn = RF.onMonkey(sites,quartet);
                otherOn = RF.onCrocodile(sites,quartet);
            end
            onObject = focalOn & ~otherOn;
            trueBackground = ~focalOn & ~otherOn;
            otherPolygon = apply_comp4_similarity( ...
                double([objects{otherClass}.X(:), ...
                objects{otherClass}.Y(:)]),transforms{otherClass});
            backgroundRows = find(trueBackground);
            distance = polygonDistance(displayXY(backgroundRows,:),otherPolygon);
            farBackground = false(numel(sites),1);
            farBackground(backgroundRows(distance> ...
                pixelsPerDegree*opt.OtherObjectDistanceDeg)) = true;
            keep = onObject | farBackground;
            for bg = 1:2
                pairStimuli = stimuli([bg bg+2]);
                assert(all(rows([bg bg+2],8)==bg), ...
                    'Background labels disagree with stimulus order.');
                response = mean(double(R.meanAct(sites,pairStimuli,windowIndex)),2);
                z = (response-mu)./sd;
                normalized = z./scale(sites);
                ids = find(keep & isfinite(normalized));
                block = table(sites(ids),repmat(quartet,numel(ids),1), ...
                    xy(ids,1),xy(ids,2),normalized(ids), ...
                    onObject(ids),farBackground(ids), ...
                    'VariableNames',{'site','quartet','x','y','response', ...
                    'isObject','isBackground'});
                samples{bg} = [samples{bg};block];
            end
        end
        assert(isequal(samples{1}{:,{'site','quartet','x','y'}}, ...
            samples{2}{:,{'site','quartet','x','y'}}), ...
            'Backgrounds have unmatched RF samples.');
        for bg = 1:2
            results{object,a,bg} = samples{bg};
        end
    end
end

if ~isfolder(figureDir); mkdir(figureDir); end
summaryRows = cell(12,1);
figureFiles = strings(2,1);
for object = 1:2
    h = figure('Color','w','Visible','off', ...
        'Position',[20 20 1800 1700]);
    layout = tiledlayout(h,3,2,'Padding','compact','TileSpacing','compact');
    for a = 1:3
        s1 = results{object,a,1};
        bounds = [floor(min([objects{object}.X(:);s1.x])-30), ...
            ceil(max([objects{object}.X(:);s1.x])+30), ...
            floor(min([objects{object}.Y(:);s1.y])-30), ...
            ceil(max([objects{object}.Y(:);s1.y])+30)];
        for bg = 1:2
            samples = results{object,a,bg};
            field = smoothField(samples,bounds,opt.SmoothSigma);
            ax = nexttile(layout,(a-1)*2+bg);
            imagesc(ax,[bounds(1) bounds(2)],[bounds(3) bounds(4)],field, ...
                'AlphaData',double(isfinite(field)));
            hold(ax,'on');
            shape = objects{object};
            plot(ax,shape.X,shape.Y,'k-','LineWidth',1.5);
            for cue = 1:size(shape.cues,1)
                plot(ax,shape.cues(cue,1),shape.cues(cue,2),'p', ...
                    'MarkerFaceColor','w','MarkerEdgeColor','k','MarkerSize',8);
            end
            set(ax,'YDir','normal','Color',[0.78 0.78 0.78]);
            axis(ax,'image'); xlim(ax,bounds(1:2)); ylim(ax,bounds(3:4));
            axis(ax,'off'); colormap(ax,responseColormap(256)); caxis(ax,[-1 2]);
            colorbar(ax);
            title(ax,sprintf('%s | %s | %d sites | %d object + %d background', ...
                areas(a),backgroundNames(bg),siteCounts(a), ...
                nnz(samples.isObject),nnz(samples.isBackground)), ...
                'FontWeight','bold');
            summaryRows{(object-1)*6+(a-1)*2+bg} = table( ...
                areas(a),objectNames(object), ...
                backgroundNames(bg),siteCounts(a),height(samples), ...
                nnz(samples.isObject),nnz(samples.isBackground), ...
                mean(samples.response(samples.isObject),'omitnan'), ...
                mean(samples.response(samples.isBackground),'omitnan'), ...
                'VariableNames',{'area','object','background','nSites', ...
                'nSamples','nObject','nTrueBackground', ...
                'meanObjectResponse','meanBackgroundResponse'});
        end
    end
    title(layout,sprintf(['CompBack100 %s | %.0f-%.0f ms | score > %.1f | ' ...
        'jungle vs city, matched RFs'],objectNames(object), ...
        opt.WindowMs(1),opt.WindowMs(2),opt.Threshold));
    stem = sprintf('comp_back100_%s_visual_response_by_background_%g_%gms', ...
        objectNames(object),opt.WindowMs(1),opt.WindowMs(2));
    figureFiles(object) = string(fullfile(figureDir,[stem '.png']));
    print(h,char(figureFiles(object)),'-dpng','-r180');
    close(h);
end
summary = vertcat(summaryRows{:});
OUT = struct('summary',summary,'samples',{results},'options',opt, ...
    'figureFiles',figureFiles,'siteCounts',siteCounts, ...
    'rfProvenanceNote',RF.rfProvenanceNote);
OUT.normalization = ['(Mean response - pooled spontaneous mean) / ' ...
    'spontaneous SD / site selection score. Two foreground images are ' ...
    'averaged separately for each matched background.'];
OUT.inputFiles = {responseFile,rfFile,selectionFile,sessionFile};
OUT.resultFile = fullfile(metadataDir, ...
    sprintf('comp_back100_visual_response_by_background_%g_%gms.mat', ...
    opt.WindowMs(1),opt.WindowMs(2)));
save(OUT.resultFile,'OUT','-v7.3');
disp(summary);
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

function field = smoothField(samples,bounds,sigma)
width = bounds(2)-bounds(1)+1;
height = bounds(4)-bounds(3)+1;
x = round(samples.x)-bounds(1)+1;
y = round(samples.y)-bounds(3)+1;
assert(all(x>=1 & x<=width & y>=1 & y<=height));
index = sub2ind([height width],y,x);
sumMap = reshape(accumarray(index,samples.response, ...
    [height*width 1],@sum,0),height,width);
countMap = reshape(accumarray(index,1,[height*width 1],@sum,0), ...
    height,width);
radius = ceil(3*sigma);
axisValues = -radius:radius;
kernel = exp(-0.5*(axisValues/sigma).^2);
kernel = kernel/sum(kernel);
weighted = conv2(conv2(sumMap,kernel,'same'),kernel','same');
support = conv2(conv2(countMap,kernel,'same'),kernel','same');
field = weighted./max(support,eps);
field(support<0.01*max(support(:))) = NaN;
end

function map = responseColormap(n)
anchors = [0 .333 .6 1];
colors = [0 .68 .95;1 1 1;.95 .03 .03;1 .93 .1];
map = interp1(anchors,colors,linspace(0,1,n),'linear');
end
