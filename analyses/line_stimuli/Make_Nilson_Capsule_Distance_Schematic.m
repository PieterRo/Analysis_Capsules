function outputFile = Make_Nilson_Capsule_Distance_Schematic(outputFile)
% Make an editable vector schematic from Nilson capsule stimulus 1.

cfg = config();
addpath(fullfile(cfg.repoRoot,'core','render'));
if nargin<1 || isempty(outputFile)
    outputFile = fullfile(cfg.resultsDir, ...
        'Nilson_capsule_distance_schematic_stim1.svg');
end
A = load(fullfile(cfg.logsDir, ...
    'ObjAtt_lines_monkeyN_20220201_B1.mat'),'ALLCOORDS');
B = load(fullfile(cfg.logsDir,'RTAB384.mat'),'RTAB384');
stimNum = 1;
geom = A.ALLCOORDS.(sprintf('stim_%d',stimNum));
widthPx = double(B.RTAB384(stimNum,7));

% Rotate and uniformly scale the recorded geometry for left-to-right distance.
cue = [120 295];
scale = 1.17;
toCanvas = @(p) cue + scale * [double(p(2))-double(geom.s(2)), ...
    double(p(1))-double(geom.s(1))];
targetEnd = toCanvas(geom.t_fig);
distractorEnd = toCanvas(geom.t_back);
radius = scale*widthPx/2;
targetPath = capsulePath(cue,targetEnd,radius);
distractorPath = capsulePath(cue,distractorEnd,radius);
direction = (targetEnd-cue)/norm(targetEnd-cue);
normal = [-direction(2) direction(1)];
lengthPx = norm(targetEnd-cue);
[~,masks] = render_stim_with_masks2( ...
    A.ALLCOORDS,B.RTAB384,stimNum);
visibleTarget = masks.figArm & ~masks.backArm;
[rows,cols] = find(visibleTarget);
[height,width] = size(visibleTarget);
sourceCue = [double(geom.s(1))+width/2, ...
    height/2-double(geom.s(2))];
sourceEnd = [double(geom.t_fig(1))+width/2, ...
    height/2-double(geom.t_fig(2))];
sourceDirection = (sourceEnd-sourceCue)/norm(sourceEnd-sourceCue);
alongPx = ([double(cols) double(rows)]-sourceCue)*sourceDirection(:);
cutPointsPx = prctile(alongPx,(1:5)*100/6);
edges = [-radius scale*cutPointsPx lengthPx+radius];
areaCounts = histcounts(alongPx,[-inf cutPointsPx inf]);
assert(all(diff(edges)>0) && ...
    max(abs(areaCounts-mean(areaCounts)))/mean(areaCounts)<0.02, ...
    'Could not divide visible target area evenly.');
colors = {'#1259D1','#0099BA','#0A914F', ...
    '#7A9E12','#AB7A05','#C91F1A'};

folder = fileparts(outputFile);
if ~isempty(folder) && ~isfolder(folder); mkdir(folder); end
fid = fopen(outputFile,'w');
assert(fid>0,'Could not open schematic output file.');
closeFile = onCleanup(@() fclose(fid));
fprintf(fid,['<svg xmlns="http://www.w3.org/2000/svg" ' ...
    'width="800" height="600" viewBox="0 0 800 600">\n']);
fprintf(fid,['  <title>Nilson capsule cue-distance schematic</title>\n' ...
    '  <desc>Stimulus 1, rotated and uniformly scaled; each color band ' ...
    'has equal visible target area, excluding grey overlap. These are ' ...
    'not the area-specific decoder quantile boundaries.</desc>\n']);
fprintf(fid,'  <defs><clipPath id="target-shape"><path d="%s"/></clipPath></defs>\n', ...
    targetPath);
fprintf(fid,['  <path id="distractor-outline" d="%s" ' ...
    'fill="none" stroke="#26323A" stroke-width="4"/>\n'], ...
    distractorPath);
fprintf(fid,'  <g id="target-distance-bands" clip-path="url(#target-shape)">\n');
for group = 1:6
    near = cue + direction*edges(group);
    far = cue + direction*edges(group+1);
    reach = radius+2;
    corners = [near+normal*reach; far+normal*reach; ...
        far-normal*reach; near-normal*reach];
    fprintf(fid,'    <path id="distance-%d" d="%s" fill="%s"/>\n', ...
        group,polygonPath(corners),colors{group});
end
fprintf(fid,'  </g>\n');
fprintf(fid,['  <path id="overlap" d="%s" ' ...
    'clip-path="url(#target-shape)" fill="#AEB4BA"/>\n'], ...
    distractorPath);
fprintf(fid,['  <path id="target-outline" d="%s" ' ...
    'fill="none" stroke="#26323A" stroke-width="2.5"/>\n'], ...
    targetPath);
fprintf(fid,['  <path id="overlap-boundary-dashed" d="%s" ' ...
    'clip-path="url(#target-shape)" fill="none" stroke="#26323A" ' ...
    'stroke-width="1.5" stroke-dasharray="5 4" ' ...
    'stroke-linecap="round"/>\n'], ...
    distractorPath);
fprintf(fid,['  <circle id="cue-marker" cx="%.3f" cy="%.3f" r="6" ' ...
    'fill="#FFFFFF" stroke="#26323A" stroke-width="2.5"/>\n'],cue);
fprintf(fid,['  <g id="labels" fill="#26323A" ' ...
    'font-family="Arial,Helvetica,sans-serif" font-size="22">\n' ...
    '    <text x="65" y="350">Cue</text>\n' ...
    '    <text x="610" y="175">Target</text>\n' ...
    '    <text x="590" y="565">Distractor</text>\n' ...
    '  </g>\n']);
fprintf(fid,'</svg>\n');
fprintf('Visible target pixels per band: %s\n',mat2str(areaCounts));
clear closeFile
end

function path = capsulePath(startPoint,endPoint,radius)
direction = (endPoint-startPoint)/norm(endPoint-startPoint);
normal = [-direction(2) direction(1)];
a = startPoint+normal*radius;
b = endPoint+normal*radius;
c = endPoint-normal*radius;
d = startPoint-normal*radius;
path = sprintf(['M %.3f %.3f L %.3f %.3f ' ...
    'A %.3f %.3f 0 0 0 %.3f %.3f L %.3f %.3f ' ...
    'A %.3f %.3f 0 0 0 %.3f %.3f Z'], ...
    a,b,radius,radius,c,d,radius,radius,a);
end

function path = polygonPath(points)
path = sprintf('M %.3f %.3f',points(1,:));
for row = 2:size(points,1)
    path = [path sprintf(' L %.3f %.3f',points(row,:))]; %#ok<AGROW>
end
path = [path ' Z'];
end
