function [rows, aRandom, cRandom] = capsule_gcca_random_control(rows, A, C, quartet, nRandom, seed)
% Compare paired decoder loss with equal-rank random subspaces.
[aRandom, cRandom] = randomAccuracy(A, C, quartet, height(rows)-1, nRandom, seed);
assert(all(abs(100 * aRandom(:,1) - rows.AttentionAccuracyPct(1)) < 1e-10) && ...
    all(abs(100 * cRandom(:,1) - rows.ColorAccuracyPct(1)) < 1e-10));
randomExcess = 100 * ((aRandom(:,1) - aRandom) - (cRandom(:,1) - cRandom));
aBand = prctile(100 * aRandom, [2.5 50 97.5], 1)';
cBand = prctile(100 * cRandom, [2.5 50 97.5], 1)';
eBand = prctile(randomExcess, [2.5 50 97.5], 1)';
excessOverMedian = rows.ExcessAttentionLossPP - eBand(:,2);
upperTail = ((1 + sum(randomExcess >= ...
    rows.ExcessAttentionLossPP' - 1e-10, 1)) / (nRandom + 1))';
rows = [rows array2table([aBand cBand eBand excessOverMedian upperTail], ...
    'VariableNames', {'RandomAttentionLowPct','RandomAttentionMedianPct', ...
    'RandomAttentionHighPct','RandomColorLowPct','RandomColorMedianPct', ...
    'RandomColorHighPct','RandomExcessLowPP','RandomExcessMedianPP', ...
    'RandomExcessHighPP','ExcessOverRandomMedianPP','RandomUpperTailRank'})];
end

function [aRandom, cRandom] = randomAccuracy(A, C, quartet, nDim, nRandom, seed)
% Reuse the projected responses when only quartet centering differs.
[~, first, q] = unique(quartet);
shift = C.Z(first,:) - A.Z(first,:);
sharedResponse = max(abs(C.Z - A.Z - shift(q,:)), [], 'all') < 1e-10;
assert(isequal(A.weights, A.weights(first(q),:)) && ...
    isequal(C.weights, C.weights(first(q),:)));
aRandom = zeros(nRandom, nDim + 1);
cRandom = zeros(nRandom, nDim + 1);
stream = RandStream('mt19937ar', 'Seed', seed);
for draw = 1:nRandom
    % Prefixes of one Gaussian QR basis give nested uniform random subspaces.
    [basis, ~] = qr(randn(stream, size(A.Z, 2), nDim), 0);
    aResponse = A.Z * basis;
    if sharedResponse
        shiftAlong = shift * basis;
        cResponse = aResponse + shiftAlong(q,:);
    else
        cResponse = C.Z * basis;
    end
    aWeights = A.weights(first,:) * basis;
    cWeights = C.weights(first,:) * basis;
    aScore = subtractDirections(A.score, aResponse, aWeights(q,:));
    cScore = subtractDirections(C.score, cResponse, cWeights(q,:));
    if draw == 1
        assert(norm(basis' * basis - eye(nDim), 'fro') < 1e-10);
        cProjected = C.Z - (C.Z * basis) * basis';
        directC = C.score + sum((cProjected - C.Z) .* C.weights, 2);
        assert(max(abs(directC - cScore(:,end))) < 1e-9);
    end
    aRandom(draw,:) = balancedAccuracy(aScore, A.label);
    cRandom(draw,:) = balancedAccuracy(cScore, C.label);
end
end

function score = subtractDirections(baseline, responseAlong, weightAlong)
score = baseline - [zeros(size(baseline)), cumsum(responseAlong .* weightAlong, 2)];
end

function accuracy = balancedAccuracy(score, label)
accuracy = 0.5 * (mean(score(label == 1, :) >= 0, 1) + ...
    mean(score(label == -1, :) < 0, 1));
end
