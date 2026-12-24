function simulate_continuation(data, out, options, n)
% SIMULATE_CONTINUATION Tables 1 and 3. Pair starts within each channel.
% F(i,j) and d(i,j) follow one trajectory, selected at its last stage.
% fixed(i,q) is the best gain at the q-th value of mu / mu_0.
ratios = [1 .1 .01 .001 .0001 1e-6];
Ns = options.numStarts;
controlOptions = options;
controlOptions.collectHistory = false;
controlOptions.collectDiagnostics = false;
for M = [4 16 64]
    K = M;
    samples = load(fullfile(data, 'continuation', sprintf('M%d.mat', M)));
    [iterationCost, trialCost] = softmin_work_cost(M, K);
    F = zeros(n, 11);
    d = zeros(n, 11);
    fixed = zeros(n, numel(ratios));
    for i = 1:n
        H = samples.H(:,:,i);
        Fcont = zeros(Ns, 1);
        Ffixed = zeros(Ns, numel(ratios));
        trajectory = cell(Ns, 1);
        for s = 1:Ns
            v0 = samples.starts(:,s,i);
            [vc, ~, stats] = softmin_single_start(H, options.maxIterations, v0, options);
            assert(stats.numStages == size(F, 2))
            trajectory{s} = stats;
            Fcont(s) = min(abs(H * vc).^2);  % Eq. (5)

            % Table 3. The cap is specific to this start, including backtracking.
            budget = sum(stats.iterationsPerStage) * iterationCost ...
                   + sum(stats.armijoTrialsPerStage) * trialCost;
            for q = 1:numel(ratios)
                controlOptions.fixedMuRatio = ratios(q);
                controlOptions.workBudget = budget;
                [vcFixed, ~, control] = softmin_single_start(H, Inf, v0, controlOptions);
                assert(control.work <= budget)
                Ffixed(s,q) = min(abs(H * vcFixed).^2);
            end
        end

        % Table 1, Sec. 3.2. Select by final F, then recover every F_j and d_j.
        [~, winner] = max(Fcont);
        F(i,:) = trajectory{winner}.minGainPerStage;
        d(i,:) = trajectory{winner}.phaseInvariantChangePerStage;
        fixed(i,:) = max(Ffixed, [], 1);
    end

    % Table 3 averages the relative losses of paired channels.
    loss = 100 * mean((F(:,end) - fixed) ./ F(:,end), 1);
    save(fullfile(out, sprintf('T1_T3_M%d.mat', M)), 'F', 'd', 'fixed', 'ratios', 'loss');
    delta = max(abs(F(:,end) - samples.gain(1:n,end)));
    fprintf('M=%d F final %.9g, max |difference| %.3g\n', M, mean(F(:,end)), delta);
end
end
