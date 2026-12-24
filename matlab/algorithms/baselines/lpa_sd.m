function [vc, diagnostics] = lpa_sd(H, options, v0)
% LPA_SD Sec. 4.1. LP-assisted subgradient descent (Jiang et al.).
% Minimize max_k(-g_k) on the real sphere to solve the problem in Eq. (5).
% objectiveHistory stores -F(vc). Set options.lpSolver to
% 'linprog' (Figures 3-7, default) or 'simplex' (Table 7).
% Both use the same active set, tangent directions and line search.

if nargin < 2 || isempty(options)
    options = struct();
end
options = apply_defaults(options);

M = size(H, 2);
if nargin < 3 || isempty(v0)
    v0 = svd_precoder(H);
end
if numel(v0) ~= M || norm(v0) <= eps
    error('lpa_sd:InvalidInitialPoint', ...
        'v0 must be a nonzero M-by-1 beamformer.');
end

% Stack the real and imaginary parts of the common precoder.
x = [real(v0(:)); imag(v0(:))];
x = x / norm(x);

deltaLPA = options.delta0;
useSimplex = strcmpi(options.lpSolver, 'simplex');
if useSimplex
    % Pivot limit, pricing, pivot, tie, feasibility and duality tolerances.
    lpOptions = [20000, 1e-11, 1e-13, 1e-12, 1e-8, 1e-7];
elseif strcmpi(options.lpSolver, 'linprog')
    lpOptions = make_lp_options(options);
else
    error('lpa_sd:InvalidSolver', 'Choose linprog or simplex.');
end
[f, Hvc] = component_values(H, x);
negativeF = max(f);
collect = nargout > 1;
if collect
    diagnostics = struct();
    diagnostics.reference = 'Jiang, Liu, So, LPA-SD, SPAWC 2018';
    diagnostics.deltaHistory = zeros(options.maxIterations, 1);
    diagnostics.tHistory = nan(options.maxIterations, 1);
    diagnostics.activeSetSize = zeros(options.maxIterations, 1);
    diagnostics.lineSearchSteps = zeros(options.maxIterations, 1);
    diagnostics.objectiveHistory = zeros(options.maxIterations + 1, 1);
    diagnostics.objectiveHistory(1) = negativeF;
    diagnostics.converged = false;
    diagnostics.terminationReason = 'max_iterations';
end

for iteration = 1:options.maxIterations
    % abs(negativeF - f_k) = g_k - F. Include all nearly worst users.
    active = find(abs(negativeF - f) <= deltaLPA + options.activeSetTolerance);

    while true
        [direction, tStar, lpExitFlag] = lp_direction(H, x, Hvc, active, useSimplex, lpOptions);
        if lpExitFlag <= 0
            error('lpa_sd:LinearProgramFailure', ...
                '%s failed at iteration %d (exit flag %d).', options.lpSolver, iteration, lpExitFlag);
        end

        if tStar <= options.epsilon && deltaLPA <= options.deltaMin
            if collect
                diagnostics.converged = true;
                diagnostics.terminationReason = 'critical_point';
                diagnostics = trim_diagnostics(diagnostics, iteration - 1);
                diagnostics.finalDelta = deltaLPA;
                diagnostics.finalT = tStar;
            end
            vc = x(1:M) + 1i*x(M+1:end);
            vc = vc / norm(vc);
            return;
        end

        if tStar <= options.epsilon && deltaLPA > options.deltaMin
            % Sec. 4.1. Shrink the active set before solving the LP again.
            deltaLPA = deltaLPA / 2;
            active = active(abs(negativeF - f(active)) <= deltaLPA + options.activeSetTolerance);
            if isempty(active)
                active = find(abs(negativeF - f) <= deltaLPA + options.activeSetTolerance);
            end
        else
            break;
        end
    end

    beta = options.gamma;
    lineSearchCount = 0;
    vc = complex_from_real_vector(x);
    directionW = complex_from_real_vector(direction);
    Hdirection = H * directionW;
    while true
        % Cache the two channel products throughout backtracking.
        % This is algebraically identical to evaluating -F(vc) after retraction.
        unnormalizedTrial = vc - beta * directionW;
        trialNorm = norm(unnormalizedTrial);
        Htrial = (Hvc - beta * Hdirection) / trialNorm;
        fTrial = -abs(Htrial).^2;
        negativeFtrial = max(fTrial);
        if negativeFtrial <= negativeF - options.tau * beta * tStar + options.armijoTolerance
            break;
        end
        beta = beta * options.theta;
        lineSearchCount = lineSearchCount + 1;
        if beta < options.minStep
            if collect
                diagnostics.terminationReason = 'line_search_failed';
                diagnostics = trim_diagnostics(diagnostics, iteration - 1);
                diagnostics.finalDelta = deltaLPA;
                diagnostics.finalT = tStar;
            end
            vc = x(1:M) + 1i*x(M+1:end);
            vc = vc / norm(vc);
            return;
        end
    end

    x = [real(unnormalizedTrial); imag(unnormalizedTrial)] / trialNorm;
    f = fTrial;
    Hvc = Htrial;
    negativeFprevious = negativeF;
    negativeF = negativeFtrial;
    if collect
        diagnostics.deltaHistory(iteration) = deltaLPA;
        diagnostics.tHistory(iteration) = tStar;
        diagnostics.activeSetSize(iteration) = numel(active);
        diagnostics.lineSearchSteps(iteration) = lineSearchCount;
        diagnostics.objectiveHistory(iteration + 1) = negativeFtrial;
    end

    if abs(negativeFtrial - negativeFprevious) <= options.functionTolerance
        if collect
            diagnostics.converged = true;
            diagnostics.terminationReason = 'function_tolerance';
            diagnostics = trim_diagnostics(diagnostics, iteration);
            diagnostics.finalDelta = deltaLPA;
            diagnostics.finalT = tStar;
        end
        vc = x(1:M) + 1i*x(M+1:end);
        vc = vc / norm(vc);
        return;
    end
end

if collect
    diagnostics = trim_diagnostics(diagnostics, options.maxIterations);
    diagnostics.finalDelta = deltaLPA;
    diagnostics.finalT = diagnostics.tHistory(end);
end
vc = x(1:M) + 1i*x(M+1:end);
vc = vc / norm(vc);
end

function options = apply_defaults(options)
defaults = struct( ...
    'delta0', 1, 'deltaMin', 1e-5, 'epsilon', 1e-3, ...
    'tau', 0, 'gamma', 1, 'theta', 0.5, 'maxIterations', 150, ...
    'functionTolerance', 1e-5, 'minStep', 1e-12, ...
    'activeSetTolerance', 1e-12, 'armijoTolerance', 1e-12, ...
    'lpSolver', 'linprog', 'linprogOptions', []);
names = fieldnames(defaults);
for idx = 1:numel(names)
    name = names{idx};
    if ~isfield(options, name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end
if options.delta0 < options.deltaMin || options.deltaMin <= 0
    error('lpa_sd:InvalidDelta', 'Require delta0 >= deltaMin > 0.');
end
end

function [values, Hvc] = component_values(H, x)
vc = complex_from_real_vector(x);
Hvc = H * vc;
values = -abs(Hvc).^2;
end

function [direction, tStar, exitFlag] = lp_direction(H, x, Hvc, active, useSimplex, lpOptions)
% For f_k(x)=-|H(k,:)*vc|^2, this is exactly 2*A_k*x,
% expressed without forming the dense real matrix A_k.
weightedChannels = conj(Hvc(active)) .* H(active, :);
gradient = [-2 * real(weightedChannels).'; 2 * imag(weightedChannels).'];
G = gradient - x * (x.' * gradient);
B = real(G' * G);
% Maximize t subject to B*lambda >= t*1 and lambda on the simplex.
if useSimplex
    [weights, t, exitFlag] = solve_simplex(B, lpOptions);
else
    [weights, t, exitFlag] = solve_linprog(B, lpOptions);
end
tStar = max(real(t), 0);
direction = G * real(weights);
end

function [weights, t, exitFlag] = solve_linprog(B, lpOptions)
r = size(B, 1);
f = [zeros(r, 1); -1];
Aineq = [-B, ones(r, 1)];
bineq = zeros(r, 1);
Aeq = [ones(1, r), 0];
beq = 1;
lb = [zeros(r, 1); -inf];
[solution, ~, exitFlag] = linprog(f, Aineq, bineq, Aeq, beq, lb, [], lpOptions);
if exitFlag > 0
    weights = solution(1:r);
    t = solution(end);
else
    weights = nan(r, 1);
    t = NaN;
end
end

function options = make_lp_options(options)
if isempty(options.linprogOptions)
    options = optimoptions('linprog', 'Display', 'none');
else
    options = options.linprogOptions;
end
end

function vc = complex_from_real_vector(x)
M = numel(x) / 2;
vc = x(1:M) + 1i * x(M+1:end);
end

function diagnostics = trim_diagnostics(diagnostics, iterationCount)
diagnostics.iterations = iterationCount;
diagnostics.deltaHistory = diagnostics.deltaHistory(1:iterationCount);
diagnostics.tHistory = diagnostics.tHistory(1:iterationCount);
diagnostics.activeSetSize = diagnostics.activeSetSize(1:iterationCount);
diagnostics.lineSearchSteps = diagnostics.lineSearchSteps(1:iterationCount);
diagnostics.objectiveHistory = diagnostics.objectiveHistory(1:iterationCount + 1);
end

function [lambda,t,exitflag] = solve_simplex(B,par)
% SOLVE_SIMPLEX Sec. 4.1, Table 7. Maximize t with B*lambda >= t
% componentwise and lambda on the probability simplex.
% par holds the pivot limit and tolerances for pricing, positive pivots,
% ties, feasibility and the duality gap. Retry without a tie tolerance.
[lambda,t,exitflag]=simplex_attempt(B,par);
if exitflag>0,return;end
par(4)=0;
[lambda,t,exitflag]=simplex_attempt(B,par);
end

function [lambda,t,exitflag]=simplex_attempt(B,par)
r=size(B,1);
scale=max(abs(B(:)));
pivots=0;
if r==1 || scale==0
    lambda=zeros(r,1); lambda(1)=1; p=lambda;
else
    scaled=B/scale;
    shift=1-min(scaled(:));
    A=scaled+shift;
    % Last row contains negative reduced costs for a maximization problem.
    T=[A',eye(r),ones(r,1);-ones(1,r),zeros(1,r+1)];
    basis=r+(1:r);
    while true
        % Bland pricing and Bland tie-breaking avoid exact-arithmetic cycling.
        enter=find(T(end,1:2*r)<-par(2),1,'first');
        if isempty(enter), break; end
        if pivots>=par(1)
            [lambda,t,exitflag]=simplex_failure(r,pivots,'pivot_limit'); return;
        end
        column=T(1:r,enter);
        eligible=find(column>par(3));
        if isempty(eligible)
            [lambda,t,exitflag]=simplex_failure(r,pivots,'no_positive_pivot'); return;
        end
        ratios=T(eligible,end)./column(eligible);
        best=min(ratios);
        tied=eligible(abs(ratios-best)<=par(4)*max(1,abs(best)));
        [~,index]=min(basis(tied)); leave=tied(index);
        pivot=T(leave,enter);
        row=T(leave,:)/pivot;
        factors=T(:,enter); factors(leave)=0;
        T=T-factors*row;
        T(leave,:)=row;
        T(:,enter)=0; T(leave,enter)=1;
        basis(leave)=enter;
        pivots=pivots+1;
        if min(T(1:r,end)) < -par(5) || any(~isfinite(T(:)))
            [lambda,t,exitflag]=simplex_failure(r,pivots,'tableau_feasibility'); return;
        end
    end
    y=max(T(end,r+1:2*r)',0);
    z=zeros(r,1);
    active=basis<=r; z(basis(active))=max(T(find(active),end),0); %#ok<FNDSB>
    if sum(y)<=0 || sum(z)<=0
        [lambda,t,exitflag]=simplex_failure(r,pivots,'invalid_dual_prices'); return;
    end
    lambda=y/sum(y); p=z/sum(z);
end
t=min(B*lambda);
upper=max(B'*p);
gap=upper-t;
normalizer=max(1,scale);
violation=max([0;-lambda;abs(sum(lambda)-1)]);
exitflag=double(violation<=par(5) ...
    && gap>=-par(6)*normalizer ...
    && gap<=par(6)*normalizer);
if exitflag==0, exitflag=-2; end
end

function [lambda,t,flag]=simplex_failure(r,pivots,reason) %#ok<INUSD>
lambda=nan(r,1);t=nan;flag=-1;
end
