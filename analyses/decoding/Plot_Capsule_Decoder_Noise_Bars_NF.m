function [svgFile, paletteFile] = Plot_Capsule_Decoder_Noise_Bars_NF(outputDir, compact)
% Plot late decoder correlations with a fixed-weight quartet bootstrap SEM.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(root,'tmp','capsule_decoder_noise_comparison');
end
if nargin < 2; compact = false; end
names = {'nilson','figaro'};
areaPairs = [1 2; 1 3; 2 3];
pairLabels = {'V1-V4','V1-IT','V4-IT'};
values = zeros(3,4);
sem = zeros(3,4);
stream = RandStream('mt19937ar','Seed',281126);
nBootstrap = 5000;
colorRows = sub2ind([6 6],areaPairs(:,1)+3,areaPairs(:,2)+3);
attentionRows = sub2ind([6 6],areaPairs(:,1),areaPairs(:,2));
for m = 1:2
    stem = [names{m} '_capsule_decoder_noise'];
    s = load(fullfile(root,'tmp',stem,[stem '.mat']),'OUT');
    assert(isequal(s.OUT.sampledWindows(1,:), [300 499]));
    assert(isequal(s.OUT.labels, {'A_V1','A_V4','A_IT','C_V1','C_V4','C_IT'}));
    late = s.OUT.correlations(:,:,1);
    values(:,m) = late(colorRows);
    values(:,m+2) = late(attentionRows);
    r = bootstrapQuartets(s.OUT, stream, nBootstrap);
    sem(:,[m m+2]) = reshape(std(r([colorRows; attentionRows],:),0,2),3,2);
end
assert(all(isfinite(values(:))) && all(isfinite(sem(:)) & sem(:) > 0));

if ~isfolder(outputDir); mkdir(outputDir); end
stem = fullfile(outputDir,'Fig2_decoder_noise_correlations_300to500ms_NF_SEM');
xScale = 1;
if compact
    stem = [stem '_halfwidth'];
    xScale = .5;
end
svgFile = [stem '.svg'];
decoder = repmat(["Color"; "Color"; "Attention"; "Attention"],3,1);
monkey = repmat(["M1"; "M2"; "M1"; "M2"],3,1);
pair = repelem(string(pairLabels(:)),4);
results = table(pair,decoder,monkey,reshape(values',[],1),reshape(sem',[],1), ...
    'VariableNames',{'AreaPair','Decoder','Monkey','PearsonR','QuartetBootstrapSEM'});
disp(results);
writetable(results,[stem '.csv']);
writeSvg(svgFile, values, sem, pairLabels, {'#a97720','#3279a1'}, xScale);
paletteFile = fullfile(outputDir,'Fig2_decoder_noise_palette_options.svg');
writePalettes(paletteFile);
end

function r = bootstrapQuartets(out, stream, nBootstrap)
X = out.scores(:,:,1);
[q,~,group] = unique(out.quartet(:));
assert(size(X,1) == numel(group));
assert(max(abs(sum(X,1))) < 1e-8 && ...
    max(max(abs(corr(X)-out.correlations(:,:,1)))) < 1e-12);
gram = zeros(36,numel(q));
for k = 1:numel(q)
    x = X(group==k,:);
    assert(max(abs(sum(x,1))) < 1e-8);
    gram(:,k) = reshape(x'*x,36,1);
end
% A quartet carries all its matched trials from every recording block.
draws = randi(stream,numel(q),numel(q),nBootstrap);
r = zeros(36,nBootstrap);
for b = 1:nBootstrap
    ss = reshape(sum(gram(:,draws(:,b)),2),6,6);
    scale = sqrt(diag(ss));
    r(:,b) = reshape(ss./(scale*scale'),36,1);
end
fprintf('%d quartets, %d bootstrap draws, %d shared trials\n', ...
    numel(q),nBootstrap,size(X,1));
end

function writeSvg(path, values, sem, pairs, palette, xScale)
% Native SVG text stays editable on import into Illustrator.
f = fopen(path,'w');
assert(f >= 0,'Cannot open %s for writing.',path);
cleanup = onCleanup(@() fclose(f));
left = 70;
right = left + 566*xScale;
canvasWidth = right + 19;
fprintf(f,['<svg xmlns="http://www.w3.org/2000/svg" width="%g" height="318" ' ...
    'viewBox="0 0 %g 318">\n<title>Capsule decoder correlations, 300-500 ms</title>\n'], ...
    canvasWidth,canvasWidth);
fprintf(f,'<g font-family="Calibri" fill="#1a1f24">\n');
centers = left + ([164 353 542]-left)*xScale;
offsets = [-55 -23 23 55]*xScale;
barWidth = 27*xScale;
y = @(v) 251 - 305*v;
assert(max(values(:)+sem(:)) < .63);
fprintf(f,'<path d="M%g 251 H%g" fill="none" stroke="#777d82" stroke-width="0.75"/>\n', ...
    left,right);
for g = 1:3
    textAt(f,centers(g),29,16,'middle',strrep(pairs{g},'-','&#8211;'));
    for k = 1:4
        v = values(g,k);
        x = centers(g)+offsets(k);
        rect(f,x-barWidth/2,min(y(v),y(0)),barWidth,abs(y(v)-y(0)),palette{ceil(k/2)});
        yCap = y(v+sem(g,k));
        fprintf(f,['<path d="M%.2f %.2f V%.2f M%.2f %.2f h10" ' ...
            'fill="none" stroke="#1a1f24" stroke-width="0.95"/>\n'], ...
            x,y(v),yCap,x-5,yCap);
        textAt(f,x,yCap-6,11,'middle',sprintf('M%d',1+mod(k-1,2)));
    end
end
fprintf(f,'<g fill="none" stroke="#1a1f24" stroke-width="0.85">\n');
fprintf(f,'<path d="M%g 58 V272 H%g"/>\n',left,right);
for tick = 0:.1:.6
    fprintf(f,'<path d="M65 %.2f H70"/>\n',y(tick));
end
tickOffset = [mean(offsets(1:2)) mean(offsets(3:4))];
for g = 1:3
    for t = tickOffset; fprintf(f,'<path d="M%g 272 v5"/>\n',centers(g)+t); end
end
fprintf(f,'</g>\n');
for tick = 0:.1:.6
    textAt(f,61,y(tick)+4,12,'end',sprintf('%g',tick));
end
for g = 1:3
    textAt(f,centers(g)+tickOffset(1),294,13,'middle','Col.');
    textAt(f,centers(g)+tickOffset(2),294,13,'middle','Att.');
end
fprintf(f,['<text x="31" y="167" transform="rotate(-90 31 167)" ' ...
    'font-size="13" text-anchor="middle">Decoder correlation (Pearson r)</text>\n']);
fprintf(f,'</g>\n</svg>\n');
end

function writePalettes(path)
options = {
    'Teal',         'Brick',      '#237d78', '#b0523b'
    'Burnt orange', 'Violet',     '#ad6128', '#7256a1'
    'Plum',         'Pine',       '#9b4c72', '#367552'
    'Olive',        'Slate blue', '#74782e', '#416694'
    };
f = fopen(path,'w');
assert(f >= 0,'Cannot open %s for writing.',path);
cleanup = onCleanup(@() fclose(f));
fprintf(f,['<svg xmlns="http://www.w3.org/2000/svg" width="480" height="224" ' ...
    'viewBox="0 0 480 224">\n<title>Decoder palette alternatives</title>\n']);
fprintf(f,'<g font-family="Calibri" fill="#1a1f24">\n');
textAt(f,130,26,15,'middle','Color');
textAt(f,350,26,15,'middle','Attention');
for k = 1:size(options,1)
    y = 40+43*(k-1);
    textAt(f,20,y+18,12,'middle',sprintf('%d',k));
    for t = 1:2
        x = 40+220*(t-1);
        rect(f,x,y,180,28,options{k,t+2});
        fprintf(f,['<text x="%d" y="%d" font-size="13" text-anchor="middle" ' ...
            'fill="#ffffff">%s</text>\n'],x+90,y+18,options{k,t});
    end
end
fprintf(f,'</g>\n</svg>\n');
end

function rect(f,x,y,w,h,color)
fprintf(f,'<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s"/>\n', ...
    x,y,w,h,color);
end

function textAt(f,x,y,sizePx,anchor,value)
fprintf(f,'<text x="%.2f" y="%.2f" font-size="%d" text-anchor="%s">%s</text>\n', ...
    x,y,sizePx,anchor,value);
end
