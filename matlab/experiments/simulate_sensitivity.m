function simulate_sensitivity(out, n)
% SIMULATE_SENSITIVITY Sec. 3.4, Figures 1 and 2. M = K in this sweep.
% Arrays are indexed by channel, beta_mu, then N_s. Figure 1 uses N_s = 5.
% Figure 2 fixes beta_mu = 0.25 and compares each prefix to one start.
beta = .05:.05:.50;
for M = [2 4 8 16 64]
    seed = 20261224 + M;
    rng(seed, 'twister');
    gain = zeros(n, numel(beta), 10);
    seconds = zeros(size(gain));
    for i = 1:n
        H = (randn(M) + 1i*randn(M)) / sqrt(2);
        % Reuse the same ten starts across beta_mu. Drawing all ten before
        % replacing the first with the SVD vector fixes the random stream.
        V0 = randn(M, 10) + 1i*randn(M, 10);
        V0 = V0 ./ vecnorm(V0);
        [~, ~, V] = svd(H, 'econ');
        V0(:,1) = V(:,1);

        for b = 1:numel(beta)
            options = struct('betaMu', beta(b), 'numStages', 6, ...
                'collectHistory', false, 'collectDiagnostics', false);
            bestF = -Inf;
            elapsed = 0;
            for s = 1:size(V0, 2)
                timer = tic;
                vc = softmin_single_start(H, 50, V0(:,s), options);
                elapsed = elapsed + toc(timer);
                bestF = max(bestF, min(abs(H * vc).^2));  % Eq. (5)
                gain(i,b,s) = bestF;
                seconds(i,b,s) = elapsed;
            end
        end
    end
    save(fullfile(out, sprintf('F1_F2_M%d.mat', M)), 'gain', 'seconds', 'beta', 'seed');
end
end
