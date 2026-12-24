function [bestVc, diagnostics] = softmin(H, options)
% SOFTMIN Select the best of N_s starts by the unsmoothed F in Eq. (5).
%   vc = softmin(H) uses the settings in Sec. 4.1.
%   Set options.numStarts = 1 for the SVD-only profiles in Table 7.
%   Each start uses softmin_single_start (Algorithm 1).
if nargin < 2 || isempty(options), options = struct(); end
if ~isfield(options, 'numStarts') || ~isfield(options, 'maxIterations')
    cfg = simulation_config();
    if ~isfield(options, 'numStarts'), options.numStarts = cfg.softmin.numStarts; end
    if ~isfield(options, 'maxIterations'), options.maxIterations = cfg.softmin.maxIterations; end
end
validateattributes(options.numStarts, {'numeric'}, {'scalar','integer','positive','finite'});

% Algorithm 1 starts at the dominant right singular vector, followed by
% N_s - 1 independent normalized complex Gaussian vectors (Sec. 4.1).
M = size(H, 2);
[~, ~, V] = svd(H, 'econ');
starts = zeros(M, options.numStarts);
starts(:, 1) = V(:, 1);
for start = 2:options.numStarts
    candidate = (randn(M, 1) + 1i * randn(M, 1)) / sqrt(2);
    starts(:, start) = candidate / norm(candidate);
end

bestF = -inf;
bestVc = starts(:, 1);
diagnostics = struct();
collectDiagnostics = nargout > 1 && ...
    (~isfield(options, 'collectDiagnostics') || options.collectDiagnostics);
if collectDiagnostics, startStats = cell(options.numStarts, 1); end
for start = 1:options.numStarts
    if collectDiagnostics
        [candidate, ~, stats] = softmin_single_start(H, options.maxIterations, ...
            starts(:, start), options);
    else
        candidate = softmin_single_start(H, options.maxIterations, starts(:, start), options);
    end
    if options.numStarts == 1 && ~collectDiagnostics
        bestVc = candidate;
        return;
    end
    F = multicast_min_gain(H, candidate);
    if collectDiagnostics, startStats{start} = stats; end
    if F > bestF
        bestF = F;
        bestVc = candidate;
        bestStart = start;
    end
end
if collectDiagnostics
    diagnostics = struct('selectedStart', bestStart, 'startStatistics', {startStats}, ...
        'configuration', options);
end
end
