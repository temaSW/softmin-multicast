function [X, stats] = sdr(H, opts)
% SDR Sec. 4.2, Table 6.
% Lift Eq. (5) to X = vc*vc' and relax rank(X) = 1. The optimum t is
% an upper bound. X itself need not define a feasible beamformer.

if nargin < 2 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'Quiet') || isempty(opts.Quiet)
    opts.Quiet = true;
end

K = size(H, 1);
M = size(H, 2);    % Matrix dimension in the CVX variable declaration.

timerSDR = tic;

if opts.Quiet
    cvx_begin sdp quiet
else
    cvx_begin sdp
end
    variable X(M, M) hermitian semidefinite
    variable t
    maximize(t)
    subject to
        real(trace(X)) == 1
        for k = 1:K
            hk = H(k, :);
            real(trace((hk' * hk) * X)) >= t
        end
cvx_end

timeSDR_s = toc(timerSDR);

X = full((X + X') / 2);

lambda = max(real(eig(X)), 0);
lambda = sort(lambda, 'descend');

stats = struct();
stats.cvxStatus = cvx_status;
stats.sdrUpperBound = cvx_optval;
% RI = nu_1 / sum_i nu_i, where nu_1 is the largest eigenvalue of X.
stats.rankIndicator = lambda(1) / max(sum(lambda), eps);
stats.eigenvalues = lambda;
stats.timeSDR_s = timeSDR_s;
end
