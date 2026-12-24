function [vc, stats] = softmin_sdr_benchmark(H, Imax, Ns, opts)
% SOFTMIN_SDR_BENCHMARK Table 6. Select a unit-norm vc by Eq. (5).
%   The solver supports three optional features controlled through opts:
%   - UseSmarterInitialization
%   - UseAdaptiveSmoothing
%   - UseLowDimSubspaceAcceleration through exact row-space reduction

if nargin < 4 || isempty(opts)
    opts = struct();
end

opts = apply_default_options(opts);

useFastSolver = ~opts.UseSmarterInitialization && ...
    ~opts.UseAdaptiveSmoothing && ...
    ~opts.UseLowDimFullPolish;

if opts.UseLowDimSubspaceAcceleration
    [H_work, basis, subspaceStats] = project_to_row_space(H);
else
    H_work = H;
    basis = [];
    subspaceStats = struct();
end

if useFastSolver
    V0 = build_initial_pool_fast(H_work, Ns);
else
    V0 = build_initial_pool(H_work, Ns, opts);
end

if useFastSolver
    if nargout < 2
        bestVec = solve_softmin_multistart_fast(H_work, Imax, V0, opts);
    else
        [bestVec, bestStats] = solve_softmin_multistart_fast(H_work, Imax, V0, opts);
    end
else
    [bestVec, bestStats] = solve_softmin_multistart(H_work, Imax, V0, opts);
end

if isempty(basis)
    vc = bestVec;
    if nargout >= 2
        stats = bestStats;
    end
else
    % Eq. (25). Lift the reduced solution before scoring it on H.
    VcReduced = normalize_vector(basis * bestVec);

    vc = VcReduced;
    if nargout >= 2
        gainReducedOriginal = min(abs(H * VcReduced).^2);
        stats = bestStats;
        stats.lowDimPolishAccepted = false;
    end

    if nargout >= 2 && opts.UseLowDimFullPolish
        polishMaxIter = min(Imax, opts.LowDimPolishMaxIter);
        [vPolished, polishStats] = solve_softmin_single_start(H, polishMaxIter, VcReduced, opts);
        gainPolished = min(abs(H * vPolished).^2);

        if gainPolished >= gainReducedOriginal
            vc = vPolished;
            stats = polishStats;
            stats.lowDimPolishAccepted = true;
        end

        stats.lowDimReducedOriginalGain = gainReducedOriginal;
        stats.lowDimPolishedGain = gainPolished;
        stats.lowDimPolishMaxIter = polishMaxIter;
        stats.lowDimReducedSolveStats = bestStats;
    else
        if nargout >= 2
            stats.lowDimReducedOriginalGain = gainReducedOriginal;
        end
    end
end
vc = vc / norm(vc);

if nargout < 2
    return;
end

stats.nTrials = Ns;
stats.UseSmarterInitialization = opts.UseSmarterInitialization;
stats.UseAdaptiveSmoothing = opts.UseAdaptiveSmoothing;
stats.UseLowDimSubspaceAcceleration = opts.UseLowDimSubspaceAcceleration;
stats.UseLowDimFullPolish = opts.UseLowDimFullPolish;
stats.finalMinGain = min(abs(H * vc).^2);
stats.subspace = subspaceStats;
if isempty(basis)
    stats.subspaceDimension = size(H, 2);
else
    stats.subspaceDimension = size(basis, 2);
end

end

function opts = apply_default_options(opts)
defaults = struct( ...
    'UseSmarterInitialization', false, ...
    'UseAdaptiveSmoothing', false, ...
    'UseLowDimSubspaceAcceleration', false, ...
    'NumStages', 6, ...
    'MuFloorRatio', 1e-6, ...
    'UseLowDimFullPolish', false, ...
    'LowDimPolishMaxIter', 15);

fields = fieldnames(defaults);
for idx = 1:numel(fields)
    name = fields{idx};
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = defaults.(name);
    end
end
opts.LowDimPolishMaxIter = max(1, round(opts.LowDimPolishMaxIter));
end

function [H_reduced, basis, stats] = project_to_row_space(H)
[K, M] = size(H);
if K >= M
    basis = [];
    H_reduced = H;
    stats = struct( ...
        'singularValues', [], ...
        'reducedRank', M, ...
        'isReduced', false, ...
        'mode', "full");
    return;
end

% For the simulated channels used in the experiments, K < M implies full
% row rank almost surely. QR is enough and avoids a costly SVD.
[basis, ~] = qr(H', 0);
H_reduced = H * basis;  % Eq. (23), basis B spans the row space.
stats = struct();
stats.reducedRank = size(basis, 2);
stats.isReduced = true;
stats.mode = "exact-row-space";
end

function [bestVec, bestStats] = solve_softmin_multistart(H, Imax, V0, opts)
Ns = size(V0, 2);
bestMetric = -Inf;
bestVec = V0(:, 1);
bestStats = struct();

for trial = 1:Ns
    [vcTrial, trialStats] = solve_softmin_single_start(H, Imax, V0(:, trial), opts);
    metric = min(abs(H * vcTrial).^2);
    if metric > bestMetric
        bestMetric = metric;
        bestVec = vcTrial;
        bestStats = trialStats;
        bestStats.bestTrial = trial;
        bestStats.bestMetricReduced = metric;
    end
end
end

function [bestVec, bestStats] = solve_softmin_multistart_fast(H, Imax, V0, opts)
Ns = size(V0, 2);
bestMetric = -Inf;
bestVec = V0(:, 1);
bestTrial = 1;

for trial = 1:Ns
    vcTrial = solve_softmin_single_start_fast(H, Imax, V0(:, trial), opts);
    metric = min(abs(H * vcTrial).^2);
    if metric > bestMetric
        bestMetric = metric;
        bestVec = vcTrial;
        bestTrial = trial;
    end
end

bestStats = struct( ...
    'bestTrial', bestTrial, ...
    'bestMetricReduced', bestMetric, ...
    'totalIterations', NaN, ...
    'totalBacktracks', NaN, ...
    'totalObjectiveEvaluations', NaN);
end
function vc = solve_softmin_single_start_fast(H, Imax, v0, opts)
vc = v0(:);
vc = vc / norm(vc);
gk = abs(H * vc).^2;

mu = mean(gk);
muMin = max(opts.MuFloorRatio * max(mu, eps), eps);

for stage = 1:opts.NumStages
    for it = 1:Imax
        % Shift by g_min before exponentiation, Eqs. (11) and (12).
        Hv = H * vc;
        gk = abs(Hv).^2;
        gMin = min(gk);
        z = exp(-(gk - gMin) / mu);
        wMu = z / sum(z);

        % Eqs. (10) and (17). Project the ambient gradient.
        nablaFmu = 2 * (H' * (wMu .* Hv));
        gradFmu = nablaFmu - (vc' * nablaFmu) * vc;
        gradNormSq = real(gradFmu' * gradFmu);

        if gradNormSq < 1e-14
            break;
        end

        alpha = 1;
        fMu = gMin - mu * log(sum(z));

        % Eq. (18) followed by the Armijo test in Eq. (19).
        % This loop also exits once alpha drops below the step threshold.
        while true
            vcTrial = vc + alpha * gradFmu;
            vcTrial = vcTrial / norm(vcTrial);
            gkTrial = abs(H * vcTrial).^2;
            fTrial = softmin_objective(gkTrial, mu);

            if fTrial >= fMu + 1e-2 * alpha * gradNormSq || alpha < 1e-9
                break;
            end

            alpha = alpha / 2;
        end

        vc = vcTrial;
    end

    mu = max(mu / 3, muMin);
end
end

function V0 = build_initial_pool(H, Ns, opts)
M = size(H, 2);
V0 = zeros(M, Ns);
col = 1;

[~, ~, Vsvd] = svd(H, 'econ');
V0(:, col)   = normalize_vector(Vsvd(:, 1));
col = col + 1;

if opts.UseSmarterInitialization && col <= Ns
    smartPool = smarter_initializations(H);
    for idx = 1:size(smartPool, 2)
        if col > Ns
            break;
        end
        candidate = smartPool(:, idx);
        if isempty(candidate)
            continue;
        end
        V0(:, col) = normalize_vector(candidate);
        col = col + 1;
    end
end

while col <= Ns
    vc = randn(M, 1) + 1i * randn(M, 1);
    V0(:, col) = normalize_vector(vc);
    col = col + 1;
end
end

function V0 = build_initial_pool_fast(H, Ns)
M = size(H, 2);
V0 = randn(M, Ns) + 1i * randn(M, Ns);
V0 = V0 ./ vecnorm(V0);

[~, ~, Vsvd] = svd(H, 'econ');
V0(:, 1) = Vsvd(:, 1);
end

function Vsmart = smarter_initializations(H)
[K, M] = size(H);
[~, ~, Vsvd]  = svd(H, 'econ');
vRef = normalize_vector(Vsvd(:, 1));
yRef = abs(H * vRef).^2;

yShift = yRef - min(yRef);
scale = max(mean(yRef), eps);
weakWeights = exp(-yShift / scale);
weakWeights = weakWeights / sum(weakWeights);

GramWeighted = H' * (weakWeights .* H);
[eigVecs, eigVals] = eig((GramWeighted + GramWeighted') / 2);
[~, idxMax]        = max(real(diag(eigVals)));
vWeighted = eigVecs(:, idxMax);

[~, weakestOrder] = sort(yRef, 'ascend');
nWeak = min(K, max(2, ceil(sqrt(K))));
weakSet = weakestOrder(1:nWeak);
rowNorms = vecnorm(H(weakSet, :), 2, 2);
rowNorms = max(rowNorms, eps);
vWeakSum = H(weakSet, :)' * (1 ./ rowNorms);

phaseAligned = sum(H(weakSet, :) ./ rowNorms, 1).';
phaseAligned = exp(1i * angle(phaseAligned));

Vsmart = zeros(M, 3);
Vsmart(:, 1) = normalize_vector(vWeighted);
Vsmart(:, 2) = normalize_vector(vWeakSum);
Vsmart(:, 3) = normalize_vector(phaseAligned);
end

function [vc, stats] = solve_softmin_single_start(H, Imax, v0, opts)
vc = normalize_vector(v0);
gk = abs(H * vc).^2;

mu = mean(gk);
muMin = max(opts.MuFloorRatio * max(mu, eps), eps);
Fhistory = min(gk);

stats.iterationsPerStage = zeros(1, opts.NumStages);
stats.backtracksPerStage = zeros(1, opts.NumStages);
stats.objectiveEvaluationsPerStage = zeros(1, opts.NumStages);
stats.finalGradientNormPerStage = zeros(1, opts.NumStages);
stats.terminatedByTolerance = false(1, opts.NumStages);
stats.totalIterations = 0;
stats.totalBacktracks = 0;
stats.totalObjectiveEvaluations = 0;
stats.initialMu = mu;
stats.finalMu = mu;
stats.finalObjective = NaN;
stats.yPlot = Fhistory;

for stage = 1:opts.NumStages
    for it = 1:Imax
        gk = abs(H * vc).^2;
        wMu = exp(-(gk - min(gk)) / mu);
        wMu = wMu / sum(wMu);

        % Eqs. (10) and (17). Project the ambient gradient.
        nablaFmu = 2 * (H' * (wMu .* (H * vc)));
        gradFmu = nablaFmu - (vc' * nablaFmu) * vc;
        gradNormSq = real(gradFmu' * gradFmu);

        alpha = 1;
        fMu = softmin_objective(gk, mu);
        stageEvaluations = 1;
        stageBacktracks = 0;

        % Eq. (18) followed by the Armijo test in Eq. (19).
        % This loop also exits once alpha drops below the step threshold.
        while true
            vcTrial = normalize_vector(vc + alpha * gradFmu);
            gkTrial = abs(H * vcTrial).^2;
            fTrial = softmin_objective(gkTrial, mu);
            stageEvaluations = stageEvaluations + 1;

            if fTrial >= fMu + 1e-2 * alpha * gradNormSq || alpha < 1e-9
                break;
            end

            alpha = alpha / 2;
            stageBacktracks = stageBacktracks + 1;
        end

        stats.iterationsPerStage(stage)           = stats.iterationsPerStage(stage) + 1;
        stats.backtracksPerStage(stage)           = stats.backtracksPerStage(stage) + stageBacktracks;
        stats.objectiveEvaluationsPerStage(stage) = stats.objectiveEvaluationsPerStage(stage) + stageEvaluations;
        stats.finalGradientNormPerStage(stage)    = sqrt(max(gradNormSq, 0));
        stats.yPlot(end + 1, 1)                   = min(gkTrial);

        vc = vcTrial;

        if gradNormSq < 1e-14
            stats.terminatedByTolerance(stage) = true;
            break;
        end
    end

    gk = abs(H * vc).^2;
    if opts.UseAdaptiveSmoothing
        mu = update_mu_adaptive(gk, mu, muMin);
    else
        mu = max(mu / 3, muMin);
    end
end

gk = abs(H * vc).^2;
stats.totalIterations = sum(stats.iterationsPerStage);
stats.totalBacktracks = sum(stats.backtracksPerStage);
stats.totalObjectiveEvaluations = sum(stats.objectiveEvaluationsPerStage);
stats.finalMu = mu;
stats.finalObjective = softmin_objective(gk, mu);
end

function muNext = update_mu_adaptive(gk, mu, muMin)
yShift = gk - min(gk);
wMu = exp(-yShift / mu);
wMu = wMu / sum(wMu);

entropySupport = exp(-sum(wMu .* log(max(wMu, realmin))));
supportRatio = min(1, entropySupport / numel(gk));
coolingFactor = 0.30 + 0.50 * supportRatio;

ySorted = sort(gk, 'ascend');
supportCount = max(2, min(numel(gk), ceil(entropySupport)));
localSpread = ySorted(supportCount) - ySorted(1);
targetMu = max(muMin, localSpread);

muNext = min(coolingFactor * mu, max(targetMu, 0.15 * mu));
muNext = max(muNext, muMin);
end

function value = softmin_objective(gk, mu)
yShift = gk - min(gk);
value = min(gk) - mu * log(sum(exp(-yShift / mu)));
end

function vc = normalize_vector(vc)
vc = vc(:);
n = norm(vc);
if n < eps
    vc = ones(numel(vc), 1) / sqrt(numel(vc));
else
    vc = vc / n;
end
end
