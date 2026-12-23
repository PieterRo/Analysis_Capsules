function [X, tuning] = capsule_it_color_fold_features(D, trainingMask, opt)
% Fold-specific IT color alignment and response centering.
nQuartets = max(D.quartet);
nSites = size(D.normalizedResponse, 2);
quartetMean = nan(nQuartets, nSites);
delta = nan(nQuartets, nSites);
deltaVariance = nan(nQuartets, nSites);

for q = 1:nQuartets
    inQuartet = trainingMask & D.quartet == q;
    cellMean = nan(2, 2, nSites);
    cellCount = zeros(2, 2);
    residualSumSquares = zeros(1, nSites);
    residualDegreesFreedom = 0;
    for classIdx = 1:2
        classValue = [-1 1];
        for colorIdx = 1:2
            colorValue = [-1 1];
            inCell = inQuartet & D.classLabel == classValue(classIdx) & ...
                D.targetColor == colorValue(colorIdx);
            nCell = nnz(inCell);
            assert(nCell >= 1, ...
                ['Training fold lacks trials for quartet %d, ' ...
                'class %d, target color %d.'], ...
                q, classValue(classIdx), colorValue(colorIdx));
            cellResponse = D.normalizedResponse(inCell, :);
            muCell = mean(cellResponse, 1);
            cellMean(classIdx, colorIdx, :) = muCell;
            cellCount(classIdx, colorIdx) = nCell;
            residualSumSquares = residualSumSquares + ...
                sum((cellResponse - muCell).^2, 1);
            residualDegreesFreedom = residualDegreesFreedom + nCell - 1;
        end
    end

    muNegative = reshape(mean(cellMean(1, :, :), 2), 1, nSites);
    muPositive = reshape(mean(cellMean(2, :, :), 2), 1, nSites);
    quartetMean(q, :) = reshape(mean(cellMean, [1 2]), 1, nSites);
    delta(q, :) = muPositive - muNegative;
    if residualDegreesFreedom > 0
        pooledVariance = residualSumSquares ./ residualDegreesFreedom;
        deltaVariance(q, :) = pooledVariance .* (0.25 * sum(1 ./ cellCount(:)));
    else
        assert(isfield(opt,'AllowNoWithinCellVariance') && opt.AllowNoWithinCellVariance, ...
            'Quartet %d has no within-cell degrees of freedom.', q);
    end
end

theta = double(D.colorDirectionDegByQuartet(:));
directionDesign = [cosd(theta), sind(theta)];
coefficient = zeros(nSites, 4);
alignment = zeros(nQuartets, nSites);
r2 = nan(nSites, 1);
status = strings(nSites, 1);

for site = 1:nSites
    localContrast = D.localColorContrastZByQuartetSite(:, site);
    hasLocalContrast = any(isfinite(localContrast));
    if hasLocalContrast
        localContrast(~isfinite(localContrast)) = 0;
        design = [ones(nQuartets, 1), directionDesign, localContrast];
    else
        design = [ones(nQuartets, 1), directionDesign];
    end

    y = delta(:, site);
    variance = deltaVariance(:, site);
    valid = all(isfinite(design), 2) & isfinite(y) & ...
        isfinite(variance) & variance >= 0;
    if nnz(valid) < size(design, 2) + 1
        status(site) = "too_few_quartets";
        continue;
    end

    positiveVariance = variance(valid & variance > 0);
    if isempty(positiveVariance)
        varianceFloor = 1;
    else
        varianceFloor = max(median(positiveVariance) * ...
            opt.VarianceFloorFraction, eps);
    end
    variance = max(variance, varianceFloor);
    sqrtWeight = sqrt(1 ./ variance(valid));
    weightedDesign = design(valid, :) .* sqrtWeight;
    weightedResponse = y(valid) .* sqrtWeight;
    beta = weightedDesign \ weightedResponse;

    coefficient(site, 1:numel(beta)) = beta(:)';
    predicted = design * beta;
    predictedNoIntercept = predicted - beta(1);
    rmsPrediction = sqrt(mean(predictedNoIntercept(valid).^2));
    if ~(isfinite(rmsPrediction) && rmsPrediction > eps)
        status(site) = "constant_prediction";
        continue;
    end
    alignment(:, site) = predictedNoIntercept ./ rmsPrediction;

    w = 1 ./ variance(valid);
    weightedMean = sum(w .* y(valid)) / sum(w);
    rssNull = sum(w .* (y(valid) - weightedMean).^2);
    rssFull = sum(w .* (y(valid) - predicted(valid)).^2);
    if rssNull > 0
        r2(site) = 1 - rssFull / rssNull;
    end
    status(site) = "ok";
end

centered = D.normalizedResponse - quartetMean(D.quartet, :);
X = centered .* alignment(D.quartet, :);
X(~isfinite(X)) = 0;

tuning = struct();
tuning.quartetMeanResponse = quartetMean;
tuning.deltaResponse = delta;
tuning.deltaVariance = deltaVariance;
tuning.varianceDefinition = ['Pooled within-cell variance for the four ' ...
    'configuration-by-target-color cells, propagated to their equally ' ...
    'weighted mean difference.'];
tuning.coefficient = coefficient;
tuning.coefficientNames = {'intercept','directionCos','directionSin','nearestCurve'};
tuning.alignmentByQuartetSite = alignment;
tuning.r2 = r2;
tuning.status = status;
end
