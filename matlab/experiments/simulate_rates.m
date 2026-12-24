function simulate_rates(data, out, n, methods)
% SIMULATE_RATES Figures 4-6. Perfect CSIT, K = M, globally normalized ZF.
% R and Pc have axes [channel, method, SNR]. All three figures share R.
source = 'paired_all_methods_n1000_beta025_globalzf_powerfix_continuation.mat';
reference = load(fullfile(data, source), 'cfg', 'samples');
cfg = reference.cfg;
snr = cfg.snrDb;
sigma2 = cfg.Pmax ./ 10.^(snr/10);
for dim = 1:numel(cfg.MList)
    M = cfg.MList(dim);
    K = M;
    R = zeros(n, numel(methods), numel(snr));
    Pc = zeros(size(R));
    maxError = 0;
    for i = 1:n
        [H, seed] = correlated_channel(M, i, cfg);
        results = compare_methods(H, methods, cfg, seed + 50000000);
        % Eqs. (1)-(5). Select vc first, then optimize the power split
        % using F(vc) and the equal private gains of H*Vp.
        privateGain = 1 / norm(pinv(H), 'fro')^2;
        [Ri, Pci] = rsma_sum_rate([results.minGain], privateGain, ...
            K, sigma2, cfg.Pmax);
        R(i,:,:) = Ri;
        Pc(i,:,:) = Pci;
        for m = 1:numel(methods)
            archived = reference.samples.([methods{m} '_zf']){dim}(i,:);
            maxError = max(maxError, max(abs(Ri(m,:) - archived)));
        end
    end
    fprintf('Rates M=%d max |difference| %.3g\n', M, maxError);
    avg = mean(R, 1);                   % Figure 4
    p10 = prctile(R, 10, 1);            % Figure 5
    ecdf20 = sort(R(:,:,snr == 20), 1); % Figure 6, ordinate i/n
    save(fullfile(out, sprintf('F4_F6_M%d.mat', M)), ...
        'R', 'Pc', 'snr', 'avg', 'p10', 'ecdf20', 'methods');
end
end
