function OUT = Decode_Figaro_Capsules_Without_PCA(outputDir, nRandom)
% Cumulative within-area and pooled PCA removal with fixed Figaro readouts.
if nargin < 1; outputDir = []; end
if nargin < 2; nRandom = []; end
OUT = decode_capsules_pca_ablation('Figaro', outputDir, nRandom);
end
