function simulate_sdr(out, n)
% SIMULATE_SDR Table 6, Sec. 4.2. Each H is shared by SDR and Softmin.
% Axes are channel, method (upper bound, feasible gain), then (M,K).
% RI is the fraction of trace carried by the largest eigenvalue of X.
rng(1, 'twister');
gains = zeros(n, 2, 9);
times = zeros(size(gains));
RI = zeros(n, 9);
i = 0;
for M = [2 4 8]
    for K = [2 4 8]
        i = i + 1;
        for j = 1:n
            H = (randn(K,M) + 1i*randn(K,M)) / sqrt(2);
            [~, sdrStats] = sdr(H);
            assert(contains(sdrStats.cvxStatus, 'Solved'));
            RI(j,i) = sdrStats.rankIndicator;

            % Keep TUAA outside the two measured intervals.
            tuaa(H, 100);
            timer = tic;
            [~, softminStats] = softmin_sdr_benchmark(H, 50, 5);
            times(j,:,i) = [sdrStats.timeSDR_s, toc(timer)];
            gains(j,:,i) = [sdrStats.sdrUpperBound, softminStats.finalMinGain];
        end
        % The last saved index i counts completed configurations.
        save(fullfile(out, 'T6.mat'), 'gains', 'times', 'RI', 'i');
    end
end
end
