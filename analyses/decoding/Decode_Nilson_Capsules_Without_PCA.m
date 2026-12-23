function OUT = Decode_Nilson_Capsules_Without_PCA(outputDir, nRandom)
% Cumulative within-area and pooled PCA removal with fixed Nilson readouts.
if nargin < 1; outputDir = []; end
if nargin < 2; nRandom = []; end
OUT = decode_capsules_pca_ablation('Nilson', outputDir, nRandom);
end
