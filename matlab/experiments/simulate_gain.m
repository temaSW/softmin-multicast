function simulate_gain(data, out, n, cfg)
% SIMULATE_GAIN Figure 3. Compare F(vc) in Eq. (5) for every M,K pair.
% Each row of gains contains five methods on one shared Rayleigh channel.
% The multicast objective also applies to K > M, where full ZF is infeasible.
reference = load(fullfile(data, 'gains.mat'));
methods = reference.methods;
stream = RandStream('mt19937ar', 'Seed', cfg.seed);
for M = cfg.MList
    for K = cfg.KList
        pair = find(reference.pairs(:,1) == M & reference.pairs(:,2) == K);
        % Draw a full block even in a short run to preserve subsequent pairs.
        seeds = randi(stream, intmax('uint32'), 2, 1000);
        gains = zeros(n, numel(methods));
        for i = 1:n
            channelStream = RandStream('mt19937ar', 'Seed', seeds(1,i));
            H = (randn(channelStream,K,M) + 1i*randn(channelStream,K,M)) / sqrt(2);
            results = compare_methods(H, methods, cfg, seeds(2,i));
            gains(i,:) = [results.minGain];
        end
        delta = max(abs(gains - reference.gains(1:n,:,pair)), [], 'all');
        fprintf('Grid M=%d K=%d max |difference| %.4g\n', M, K, delta);
        save(fullfile(out, sprintf('F3_M%d_K%d.mat', M, K)), 'gains', 'seeds', 'methods');
    end
end
end
