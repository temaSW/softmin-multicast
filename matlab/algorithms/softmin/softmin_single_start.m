function [vc, Fhistory, stats] = softmin_single_start(H, Imax, v0, options)
% SOFTMIN_SINGLE_START Algorithm 1, one initialization of the multicast problem in Eq. (5).
% H is K-by-M with user k in row k. vc is an M-by-1 unit vector.
% Fhistory records the minimum user gain at initialization and before
% each inner step. The line search maximizes the smooth f_mu in Eq. (6).
% stats.minGainPerStage and stats.phaseInvariantChangePerStage give F_j
% and d_j in Table 1. Disable collectHistory or collectDiagnostics to
% omit the corresponding outputs during repeated measurements.
%   numStages     Fixed-length geometric sweep (Figures 1-2).
%   fixedMuRatio  Constant mu/mu_0, optionally capped by workBudget (Table 3).
%   stageLimit    Use a prefix of the continuation schedule (Table 7).
%   cacheProducts Reuse H*vc and H*gradFmu in the line search (Table 7).
if nargin < 3 || isempty(v0)
    [~, ~, V] = svd(H, 'econ');
    vc = V(:, 1);
else
    vc = v0(:);
end
if nargin < 4 || isempty(options)
    options = struct();
end
options = softmin_options(options);
validateattributes(options.workBudget, {'numeric'}, {'scalar','real','nonnegative','nonnan'});
assert(isfinite(Imax) || isfinite(options.workBudget), 'Specify an iteration or work limit.');
collectDiagnostics = options.collectDiagnostics;
collectHistory = options.collectHistory;
assert(isscalar(options.betaMu) && options.betaMu > 0 && options.betaMu < 1);
assert(isscalar(options.muTol) && options.muTol > 0 && options.muTol <= 1);
vc = vc / norm(vc);

% Algorithm 1. Initialize mu_0 from the average gain at this start.
gk = abs(H * vc).^2;
mu0 = mean(gk);
muMin = mu0 * options.muTol;
mu = mu0;
Fhistory = [];
if collectHistory, Fhistory = min(gk, [], 'all'); end

assert(isfinite(mu0) && mu0 > 0, 'Initial smoothing level must be positive.');

muValues = smoothing_levels(mu0, muMin, options);
numStages = numel(muValues);
limited = isfinite(options.workBudget);
work = 0;
if limited
    % Table 3 counts every trial, including rejected Armijo steps.
    assert(~isempty(options.fixedMuRatio) && ~options.cacheProducts, ...
        'A work budget requires fixed smoothing and direct channel products.');
    [iterationCost, trialCost] = softmin_work_cost(size(H, 2), size(H, 1));
end
if options.cacheProducts
    roundoff = options.cacheGuardFactor * eps * size(H, 2);
    muLogK = muValues * log(size(H, 1));
end
stats = struct();
if collectDiagnostics
    stats.iterationsPerStage = zeros(1, numStages);
    stats.backtracksPerStage = zeros(1, numStages);
    stats.objectiveEvaluationsPerStage = zeros(1, numStages);
    stats.finalGradientNormPerStage = zeros(1, numStages);
    stats.initialGradientNormPerStage = zeros(1, numStages);
    stats.terminatedByTolerance = false(1, numStages);
    stats.totalIterations = 0;
    stats.totalBacktracks = 0;
    stats.totalObjectiveEvaluations = 0;
    stats.initialMu = mu;
    stats.finalMu = mu;
    stats.finalObjective = NaN;
    stats.muPerStage = muValues;
    stats.minGainPerStage = zeros(1, numStages);
    stats.smoothedObjectivePerStage = zeros(1, numStages);
    stats.phaseInvariantChangePerStage = zeros(1, numStages);
    stats.armijoTrialsPerStage = zeros(1, numStages);
    stats.stageTerminationReason = cell(1, numStages);
end

for j = 1:numStages
    mu = muValues(j);
    if collectDiagnostics
        vcIn = vc;
        [~, wIn] = softmin_value_weights(abs(H * vc).^2, mu);
        stats.initialGradientNormPerStage(j) = norm(softmin_gradient(H, vc, wIn));
        stats.stageTerminationReason{j} = 'max_iterations';
    end
    iteration = 0;
    while iteration < Imax
        if limited
            if work + iterationCost > options.workBudget
                if collectDiagnostics, stats.stageTerminationReason{j} = 'work_budget'; end
                break;
            end
            work = work + iterationCost;
        end
        iteration = iteration + 1;
        % User gains g_k and shifted softmin weights, Eqs. (11) and (12).
        Hvc = H * vc;
        gk = abs(Hvc).^2;
        if collectHistory, Fhistory = [Fhistory; min(gk)]; end %#ok<AGROW>
        [fMu, wMu] = softmin_value_weights(gk, mu);

        % Eq. (10) gives the ambient gradient. Eq. (17) projects it
        % onto the tangent space in Eq. (16).
        if options.cacheProducts
            gradFmu = softmin_gradient(H, vc, wMu, Hvc);
        else
            % Table 3 charges a second H*vc in the gradient evaluation.
            gradFmu = softmin_gradient(H, vc, wMu);
        end
        gradNormSq = real(gradFmu' * gradFmu);
        if collectDiagnostics
            stats.iterationsPerStage(j) = stats.iterationsPerStage(j)+1;
            stats.objectiveEvaluationsPerStage(j) = stats.objectiveEvaluationsPerStage(j)+1;
        end
        % The fixed-length sensitivity sweep uses a strict threshold.
        if gradNormSq < options.gradientNormSqTolerance || ...
                (isempty(options.numStages) && gradNormSq == options.gradientNormSqTolerance)
            if collectDiagnostics
                stats.terminatedByTolerance(j) = true;
                stats.stageTerminationReason{j} = 'gradient_tolerance';
            end
            break;
        end

        % Eqs. (18)-(19). Retract and test ascent for the current mu.
        alpha = options.alpha0;
        trials = 0;
        accepted = false;
        if options.cacheProducts
            Hgrad = H * gradFmu;
            vNormSq = real(vc' * vc);
            radialG = real(vc' * gradFmu);
        end
        while alpha >= options.alphaMin
            if limited
                if work + trialCost > options.workBudget, break; end
                work = work + trialCost;
            end
            trials = trials + 1;
            threshold = fMu + options.armijoC * alpha * gradNormSq;
            direct = true;
            if options.cacheProducts
                trialNorm = sqrt(max(realmin, vNormSq + 2*alpha*radialG + alpha^2*gradNormSq));
                Htrial = (Hvc + alpha*Hgrad) / trialNorm;
                [fTrial, direct] = cached_trial(abs(Htrial).^2, mu, ...
                    muLogK(j), fMu, threshold, roundoff);
            end
            if direct
                vcTrial = vc + alpha * gradFmu;
                vcTrial = vcTrial / norm(vcTrial);
                fTrial = softmin_value_weights(abs(H * vcTrial).^2, mu);
            end
            if fTrial >= threshold
                if ~direct
                    vcTrial = vc + alpha * gradFmu;
                    vcTrial = vcTrial / norm(vcTrial);
                end
                accepted = true;
                break;
            end
            alpha = alpha / 2;
        end

        if collectDiagnostics
            stats.backtracksPerStage(j) = stats.backtracksPerStage(j) + trials - accepted;
            stats.objectiveEvaluationsPerStage(j) = stats.objectiveEvaluationsPerStage(j) + trials;
            stats.armijoTrialsPerStage(j) = stats.armijoTrialsPerStage(j) + trials;
        end
        if ~accepted
            if collectDiagnostics
                if alpha >= options.alphaMin
                    stats.stageTerminationReason{j} = 'work_budget';
                else
                    stats.stageTerminationReason{j} = 'line_search_failed';
                end
            end
            break;
        end
        vc = vcTrial;
    end

    if collectDiagnostics
        gkEnd = abs(H*vc).^2;
        [fEnd,wEnd] = softmin_value_weights(gkEnd,mu);
        gradEnd = softmin_gradient(H, vc, wEnd);
        stats.finalGradientNormPerStage(j) = norm(gradEnd);
        stats.minGainPerStage(j) = min(gkEnd);
        stats.smoothedObjectivePerStage(j) = fEnd;
        % Table 1. Minimize over a common phase and clip roundoff at 1.
        stats.phaseInvariantChangePerStage(j) = sqrt(max(0,2-2*min(1,abs(vc'*vcIn))));
        stats.objectiveEvaluationsPerStage(j) = stats.objectiveEvaluationsPerStage(j)+1;
    end
end

vc = vc / norm(vc);
if limited, stats.work = work; end
if collectDiagnostics
    stats.totalIterations = sum(stats.iterationsPerStage);
    stats.totalBacktracks = sum(stats.backtracksPerStage);
    stats.totalObjectiveEvaluations = sum(stats.objectiveEvaluationsPerStage);
    stats.finalMu = mu;
    stats.finalObjective = stats.smoothedObjectivePerStage(end);
    stats.numStages = numStages;
    stats.totalArmijoTrials = sum(stats.armijoTrialsPerStage);
end
end

function levels = smoothing_levels(mu0, muMin, options)
if ~isempty(options.fixedMuRatio)
    validateattributes(options.fixedMuRatio, {'numeric'}, {'scalar','real','finite','positive'});
    levels = mu0 * options.fixedMuRatio;
elseif ~isempty(options.numStages)
    % Figures 1-2. Use exactly S smoothing levels, even for small beta.
    validateattributes(options.numStages, {'numeric'}, {'scalar','integer','positive','finite'});
    levels = zeros(1, options.numStages);
    levels(1) = mu0;
    for j = 2:options.numStages
        levels(j) = max(levels(j-1) * options.betaMu, muMin);
    end
else
    % Include the clamped terminal stage even when beta_mu^j skips mu_min.
    count = ceil(log(options.muTol) / log(options.betaMu)) + 1;
    levels = mu0 * max(options.betaMu.^(0:count-1), options.muTol);
    levels(end) = muMin;
end
if ~isempty(options.stageLimit)
    validateattributes(options.stageLimit, {'numeric'}, ...
        {'scalar','integer','positive','<=',numel(levels)});
    levels = levels(1:options.stageLimit);
end
end

function [value, direct] = cached_trial(gk, mu, muLogK, fMu, threshold, roundoff)
% Eq. (7) bounds f_mu between g_min - mu*log(K) and g_min.
% Near the Armijo threshold use the direct product H*vcTrial instead.
gMin = min(gk);
guard = roundoff * max(max(1, abs(fMu)), max(gk));
direct = false;
if gMin < threshold - guard
    value = gMin;
elseif gMin - muLogK > threshold + guard
    value = gMin - muLogK;
else
    value = softmin_value_weights(gk, mu);
    direct = abs(value - threshold) <= guard;
end
end

function options = softmin_options(options)
defaults = struct('muTol', 1e-6, 'betaMu', 0.25, 'alpha0', 1, ...
    'alphaMin', 1e-9, 'armijoC', 1e-2, 'tau', 1e-7, ...
    'gradientNormSqTolerance', [], 'collectDiagnostics', true, 'collectHistory', true, ...
    'fixedMuRatio', [], 'workBudget', Inf, 'numStages', [], 'stageLimit', [], ...
    'cacheProducts', false, 'cacheGuardFactor', 64);
names = fieldnames(defaults);
for idx = 1:numel(names)
    name = names{idx};
    if ~isfield(options, name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end
if isempty(options.gradientNormSqTolerance)
    % The solver tests a squared gradient norm, whereas tau is a gradient
    % norm tolerance in the experiment configuration.
    options.gradientNormSqTolerance = options.tau^2;
end
end
