function [R, Pc, Pp, Rc, sumRp] = rsma_sum_rate(F, privateGain, K, sigma2, Pmax, tolerance)
% RSMA_SUM_RATE Power allocation in Eq. (4), perfect CSIT.
% F contains one minimum gain from Eq. (5) per method. Rows index methods
% and columns index SNR. The scalar privateGain is 1 / ||pinv(H)||_F^2.
% Compare both endpoints, then refine each power split independently
% until the search step reaches tolerance * Pmax (Sec. 4.1).
if nargin < 6, tolerance = 1e-6; end
F = F(:);
sigma2 = sigma2(:).';
assert(all(isfinite(F) & F >= 0) && isfinite(privateGain) && privateGain > 0);
assert(all(isfinite(sigma2) & sigma2 > 0) && Pmax > 0 && tolerance > 0 && tolerance <= 1);
assert(isscalar(K) && K >= 1 && K == floor(K));
gridSize = [numel(F), numel(sigma2)];
Pc = zeros(gridSize);
bestRate = objective(Pc, F, privateGain, K, sigma2, Pmax);
endpoint = Pmax*ones(gridSize);
endpointRate = objective(endpoint, F, privateGain, K, sigma2, Pmax);
useEndpoint = endpointRate > bestRate;
Pc(useEndpoint) = Pmax;
bestRate(useEndpoint) = endpointRate(useEndpoint);
step = (Pmax/10)*ones(gridSize);
finalStep = tolerance*Pmax;
active = true(gridSize);
iterations = 0;
while any(active,'all')
    lower = max(Pc-step,0);
    upper = min(Pc+step, Pmax);
    lowerRate = objective(lower, F, privateGain, K, sigma2, Pmax);
    upperRate = objective(upper, F, privateGain, K, sigma2, Pmax);
    takeLower = active & lowerRate > bestRate & lowerRate >= upperRate;
    takeUpper = active & upperRate > bestRate & upperRate > lowerRate;
    improved = takeLower | takeUpper;
    Pc(takeLower) = lower(takeLower);
    bestRate(takeLower) = lowerRate(takeLower);
    Pc(takeUpper) = upper(takeUpper);
    bestRate(takeUpper) = upperRate(takeUpper);
    stalled = active & ~improved;
    finished = stalled & step <= finalStep;
    active(finished) = false;
    refine = stalled & ~finished;
    step(refine) = max(step(refine)/10, finalStep);
    iterations = iterations + 1;
    assert(iterations<2000,'Numerical power search failed to terminate.');
end
[R, Rc, sumRp, Pp] = objective(Pc, F, privateGain, K, sigma2, Pmax);
end

function [R, Rc, sumRp, Pp] = objective(Pc, F, privateGain, K, sigma2, Pmax)
% Sec. 2.2. Pp is the total private power. Global ZF normalization makes
% the interference-plus-noise level eta identical for every user.
Pp = Pmax - Pc;
eta = Pp * privateGain + sigma2;
Rc = log2(1 + Pc .* F ./ eta);              % Eq. (1)
sumRp = K * log2(1 + Pp * privateGain ./ sigma2);
R = Rc + sumRp;                             % Objective of Eq. (2)
end
