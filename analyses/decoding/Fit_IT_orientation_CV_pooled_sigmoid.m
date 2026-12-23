function OUT = Fit_IT_orientation_CV_pooled_sigmoid(pooledFile, varargin)
%FIT_IT_ORIENTATION_CV_POOLED_SIGMOID Sigmoid latency of pooled paired T-D.
% Model: A/(1+exp(-(t-t50)/tau)); baseline fixed at zero. Bootstrap sites
% within each monkey, keeping their complete saved CV trajectories paired.

p = inputParser;
p.addParameter('Monkey', 'pooled', ...
    @(x) any(strcmpi(string(x), ["pooled" "N" "F"])));
p.addParameter('OutputDir', fullfile(pwd, 'tmp', 'it_orientation_pooled_sigmoid'), ...
    @(x) ischar(x) || isstring(x));
p.addParameter('FitWindowMs', [80 450], ...
    @(x) isnumeric(x) && numel(x) == 2 && x(1) < x(2));
p.addParameter('BootstrapSamples', 5000, ...
    @(x) isnumeric(x) && isscalar(x) && x >= 100 && x == floor(x));
p.addParameter('RandomSeed', 210926, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x));
p.parse(varargin{:});
opt = p.Results;
assert(isfile(pooledFile), 'Missing %s.', pooledFile);
assert(exist('lsqcurvefit', 'file') == 2, 'Existing Optimization Toolbox is required.');
loaded = load(pooledFile, 'OUT');
P = loaded.OUT;
time = double(P.timeCentersMs(:));
selectedRows = true(P.nSites, 1);
monkeyName = 'Nilson + Figaro';
curveSourceFile = char(pooledFile);
referenceSummary = P.summary;
if ~strcmpi(opt.Monkey, 'pooled')
    selectedMonkey = 1;
    if strcmpi(opt.Monkey, 'F')
        selectedMonkey = 2;
    end
    monkeyName = P.monkeyNames{selectedMonkey};
    selectedRows = P.monkeyIndex == selectedMonkey;
    curveSourceFile = P.sourceFiles{selectedMonkey+2};
    referenceData = load(curveSourceFile, 'OUT');
    referenceSummary = referenceData.OUT.summary;
    assert(isequal(P.siteIndexGlobal(selectedRows), referenceData.OUT.siteIndexGlobal));
    assert(isequal(P.targetMinusDistractorUniqueR2(selectedRows, :), ...
        referenceData.OUT.targetMinusDistractorUniqueR2));
end
delta = double(P.targetMinusDistractorUniqueR2(selectedRows, :));
curve = median(delta, 1);
assert(isequal(curve, referenceSummary.deltaMedian));
assert(isequal(delta, P.targetUniqueR2(selectedRows, :) - ...
    P.distractorUniqueR2(selectedRows, :)));
assert(contains(P.uniqueContributionDefinition, 'Held-out'));
monkeyIndex = P.monkeyIndex(selectedRows);
groups = unique(monkeyIndex(:));
assert(size(delta, 1) == nnz(selectedRows));
rowsByMonkey = cell(1, numel(groups));
nSitesByMonkey = zeros(1, numel(groups));
for k = 1:numel(groups)
    rowsByMonkey{k} = find(monkeyIndex == groups(k));
    nSitesByMonkey(k) = numel(rowsByMonkey{k});
end

settings = struct('minTau', 5, 'maxTau', 400, 't50PadMs', 100, 'maxAmpFactor', 3);
solver = optimoptions('lsqcurvefit', 'Display', 'off', ...
    'SpecifyObjectiveGradient', true, 'FunctionTolerance', 1e-10, ...
    'StepTolerance', 1e-10, 'OptimalityTolerance', 1e-10, ...
    'MaxIterations', 200, 'MaxFunctionEvaluations', 1000);
fitMask = time >= opt.FitWindowMs(1) & time <= opt.FitWindowMs(2);
assert(nnz(fitMask) >= 6);
fit = fitTrace(time(fitMask), curve(fitMask)', settings, solver, [], true);
assert(fit.valid, 'Primary sigmoid failed to converge.');
fit.prediction = sigmoidPhysical(fit.parameters, time)';
assert(abs(sigmoidPhysical(fit.parameters, fit.t50) - fit.amplitude/2) < 1e-12);

rng(opt.RandomSeed + 10000, 'twister');
bootCurves = nan(opt.BootstrapSamples, numel(time));
bootParameters = nan(opt.BootstrapSamples, 3);
bootExitflag = zeros(opt.BootstrapSamples, 1);
bootAtBounds = false(opt.BootstrapSamples, 3);
timer = tic;
for b = 1:opt.BootstrapSamples
    draw = [];
    for k = 1:numel(groups)
        rows = rowsByMonkey{k};
        draw = [draw; rows(randi(numel(rows), numel(rows), 1))]; %#ok<AGROW>
    end
    bootCurves(b, :) = median(delta(draw, :), 1);
    F = fitTrace(time(fitMask), bootCurves(b, fitMask)', settings, solver, ...
        fit.parameters, false);
    bootExitflag(b) = F.exitflag;
    if F.valid
        bootParameters(b, :) = F.parameters;
        bootAtBounds(b, :) = F.atBounds;
    end
    if b == 1 || mod(b, 250) == 0 || b == opt.BootstrapSamples
        fprintf('Sigmoid site bootstrap %d/%d; elapsed %.1f s.\n', ...
            b, opt.BootstrapSamples, toc(timer));
    end
end
valid = all(isfinite(bootParameters), 2) & bootExitflag > 0;
assert(any(valid), 'No bootstrap sigmoid converged.');
t50CI = prctile(bootParameters(valid, 2), [2.5 97.5]);
curveCI = prctile(bootCurves, [2.5 97.5], 1);
assert(max(abs(curveCI(:) - referenceSummary.deltaBootstrap95CI(:))) < 1e-12, ...
    'Bootstrap draws must reproduce the source difference confidence bands.');

windows = [0 500; 80 500; 120 450];
sensitivity = struct([]);
for k = 1:size(windows, 1)
    mask = time >= windows(k, 1) & time <= windows(k, 2);
    F = fitTrace(time(mask), curve(mask)', settings, solver, [], true);
    sensitivity(k).windowMs = windows(k, :);
    sensitivity(k).fit = F;
end
control = fit;
if strcmpi(opt.Monkey, 'pooled')
    control = fitTrace(time(fitMask), P.equalMonkeySummary.deltaMedian(fitMask)', ...
        settings, solver, [], true);
end

OUT = struct();
OUT.description = 'Zero-baseline sigmoid fitted to pooled cross-validated IT orientation T-D.';
if ~strcmpi(opt.Monkey, 'pooled')
    OUT.description = ['Zero-baseline sigmoid fitted to cross-validated IT ' ...
        'orientation T-D in ' monkeyName '.'];
end
OUT.monkey = monkeyName;
OUT.sourceFile = char(pooledFile);
OUT.curveSourceFile = char(curveSourceFile);
OUT.siteIndexGlobal = P.siteIndexGlobal(selectedRows);
OUT.monkeyIndex = monkeyIndex;
OUT.nSites = size(delta, 1);
OUT.nSitesByMonkey = nSitesByMonkey;
OUT.modelDefinition = 'difference(t) = A / (1 + exp(-(t - t50)/tau))';
OUT.t50Definition = 'Time from stimulus onset at half the fitted asymptotic amplitude above zero.';
OUT.timeCentersMs = time';
OUT.observedDifference = curve;
OUT.fitWindowMs = opt.FitWindowMs;
OUT.fitMask = fitMask;
OUT.fit = fit;
OUT.t50 = fit.t50;
OUT.t50Bootstrap95CI = t50CI;
OUT.bootstrapCurves = bootCurves;
OUT.bootstrapParameters = bootParameters;
OUT.bootstrapExitflag = bootExitflag;
OUT.bootstrapValid = valid;
OUT.bootstrapAtBounds = bootAtBounds;
OUT.nValidBootstrap = nnz(valid);
OUT.nFailedBootstrap = nnz(~valid);
OUT.bootstrapBoundCounts = sum(bootAtBounds(valid, :), 1);
OUT.bootstrapCurve95CI = curveCI;
OUT.fitWindowSensitivity = sensitivity;
OUT.equalMonkeyFit = control;
OUT.equalMonkeyControlApplicable = strcmpi(opt.Monkey, 'pooled');
OUT.parameterBounds = settings;
OUT.options = opt;
OUT.inferenceScope = ['Fixed saved site CV outcomes; sites resampled within ' ...
    'each monkey. Inclusion and orientation regressions are not re-estimated. ' ...
    'Uncertainty is conditional on the selected monkey population, zero baseline, selected ' ...
    'fit window and sigmoid form. Converged boundary fits are retained in the CI.'];
outDir = char(opt.OutputDir);
if ~isfolder(outDir)
    mkdir(outDir);
end
OUT.resultFile = fullfile(outDir, 'Pooled_IT_orientation_sigmoid_t50.mat');
if ~strcmpi(opt.Monkey, 'pooled')
    OUT.resultFile = fullfile(outDir, ...
        ['IT_orientation_sigmoid_t50_' upper(char(opt.Monkey)) '.mat']);
end
assert(~isfile(OUT.resultFile), 'Refusing to overwrite %s.', OUT.resultFile);
save(OUT.resultFile, 'OUT', '-v7.3');
fprintf('t50 %.6f ms; 95%% site-bootstrap CI [%.6f %.6f] ms.\n', ...
    fit.t50, t50CI(1), t50CI(2));
fprintf('Valid fits %d/%d; boundary counts A/t50/tau %d/%d/%d.\n', ...
    nnz(valid), opt.BootstrapSamples, OUT.bootstrapBoundCounts);
end

function F = fitTrace(time, response, bounds, solver, previous, useGrid)
% Scale only the optimizer coordinates; predictions retain original units.
scale = max(abs(response));
m = max(response);
F = struct('valid', false, 'exitflag', 0, 'parameters', [NaN NaN NaN], ...
    'amplitude', NaN, 't50', NaN, 'tau', NaN, 'atBounds', false(1, 3));
if ~isfinite(scale) || scale <= 0 || ~isfinite(m) || m <= 0
    return;
end
lb = [0 (min(time) - bounds.t50PadMs)/100 bounds.minTau/100];
ub = [max(1e-3, bounds.maxAmpFactor*m)/scale ...
    (max(time) + bounds.t50PadMs)/100 bounds.maxTau/100];
first = find(response >= m/2, 1);
starts = [m/scale time(first)/100 0.4];
if ~isempty(previous)
    starts = [previous(1)/scale previous(2:3)/100; starts];
end
if useGrid
    for midpoint = [150 250 350]
        for tau = [20 50 120]
            starts(end+1, :) = [m/scale midpoint/100 tau/100]; %#ok<AGROW>
        end
    end
end
best = Inf;
bestQ = [];
for k = 1:size(starts, 1)
    q0 = min(max(starts(k, :), lb+1e-8), ub-1e-8);
    [q, loss, ~, exitflag] = lsqcurvefit(@scaledSigmoid, q0, ...
        time/100, response/scale, lb, ub, solver);
    if exitflag > 0 && isfinite(loss) && loss < best
        best = loss;
        bestQ = q;
        F.exitflag = exitflag;
    end
end
if isempty(bestQ) || bestQ(1)*scale <= 1e-8
    return;
end
F.parameters = [bestQ(1)*scale bestQ(2:3)*100];
F.amplitude = F.parameters(1);
F.t50 = F.parameters(2);
F.tau = F.parameters(3);
F.valid = true;
margin = 1e-4 * (ub - lb);
F.atBounds = bestQ - lb <= margin | ub - bestQ <= margin;
predicted = sigmoidPhysical(F.parameters, time);
F.sse = sum((predicted-response).^2);
F.rmse = sqrt(mean((predicted-response).^2));
F.rSquared = 1 - F.sse / sum((response-mean(response)).^2);
F.lowerBounds = [lb(1)*scale lb(2:3)*100];
F.upperBounds = [ub(1)*scale ub(2:3)*100];
end

function [y, J] = scaledSigmoid(q, time)
s = 1 ./ (1 + exp(-(time - q(2)) ./ q(3)));
y = q(1) * s;
if nargout > 1
    d = q(1) * s .* (1-s);
    J = [s, -d/q(3), -d.*(time-q(2))/(q(3)^2)];
end
end

function y = sigmoidPhysical(parameters, time)
y = parameters(1) ./ (1 + exp(-(time-parameters(2))/parameters(3)));
end
