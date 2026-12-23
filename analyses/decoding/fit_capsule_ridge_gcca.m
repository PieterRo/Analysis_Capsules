function [coefficient, eigenvalue] = fit_capsule_ridge_gcca(response, ridge, nComponents)
% Three-area ridge MAXVAR GCCA on site-standardized responses.
n = size(response{1}, 1);
whitener = cell(1, 3);
whitened = cell(1, 3);
width = zeros(1, 3);
for areaIdx = 1:3
    X = response{areaIdx};
    assert(size(X, 1) == n, 'GCCA areas have different trial counts.');
    covariance = (X' * X) / max(n - 1, 1) + ...
        ridge * eye(size(X, 2));
    whitener{areaIdx} = inverseSquareRoot(covariance);
    whitened{areaIdx} = X * whitener{areaIdx} / sqrt(max(n - 1, 1));
    width(areaIdx) = size(X, 2);
end
[~, singularValue, right] = svd([whitened{:}], 'econ');
nComponents = min([nComponents, size(right, 2)]);
coefficient = cell(1, 3);
firstColumn = 1;
for areaIdx = 1:3
    rows = firstColumn:(firstColumn + width(areaIdx) - 1);
    coefficient{areaIdx} = whitener{areaIdx} * ...
        right(rows, 1:nComponents);
    firstColumn = rows(end) + 1;
end
eigenvalue = diag(singularValue).^2;
eigenvalue = eigenvalue(1:nComponents);
end

function M = inverseSquareRoot(S)
S = (S + S') / 2;
[V, D] = eig(S);
eigenvalue = diag(D);
floorValue = max(max(eigenvalue) * 1e-12, eps);
eigenvalue = max(eigenvalue, floorValue);
M = V * diag(1 ./ sqrt(eigenvalue)) * V';
M = (M + M') / 2;
end
