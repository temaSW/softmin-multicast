function simulate_csit(data, out, n)
% SIMULATE_CSIT Figure 7, Sec. 4.5. Pair true channels across error levels.
% Rc and Pc have axes [channel, method, SNR, epsilon]. Design on Hhat,
% then evaluate every user's common decoding rate on the true H.
reference = load(fullfile(data, 'grid_results.mat'), 'cfg', 'commonRate');
source = 'paired_all_methods_n1000_beta025_globalzf_powerfix_continuation.mat';
perfect = load(fullfile(data, source), 'cfg');
cfg = reference.cfg;
sigma2 = cfg.Pmax ./ 10.^(cfg.snrDb/10);
for dim = 1:numel(cfg.MList)
    M = cfg.MList(dim);
    K = M;
    Rc = zeros(n, numel(cfg.methods), numel(sigma2), numel(cfg.errorLevels));
    Pc = zeros(size(Rc));
    for e = 1:numel(cfg.errorLevels)
        epsilon = cfg.errorLevels(e);
        if M == 4
            % The zero-error estimates supply the paired true channels.
            sample = load(fullfile(data, sprintf('csit4_%d.mat', e)));
            if e == 1
                assert(epsilon == 0)
                trueChannels = sample.est;
            end
        end
        for i = 1:n
            if M == 4
                H = trueChannels(:,:,i);
                Hhat = sample.est(:,:,i);
                beams = from_saved_starts(Hhat, sample.starts(:,:,i), cfg);
            else
                [H, seed] = correlated_channel(M, i, perfect.cfg);
                if e == 1
                    Hhat = H;
                    methodSeed = seed + 50000000;
                else
                    offset = 100000*M + 1000*e + i;
                    stream = RandStream('mt19937ar', 'Seed', cfg.errorSeedBase + offset);
                    Hhat = channel_estimate(H, epsilon, struct(), stream);
                    methodSeed = cfg.methodSeedBase + offset;
                end
                results = compare_methods(Hhat, cfg.methods, cfg, methodSeed);
                beams = [results.beamformer];
            end
            assert(abs(norm(Hhat-H,'fro')^2 / norm(H,'fro')^2 - epsilon) < 1e-10)

            % Eq. (4) uses the channel estimate available at the transmitter.
            beams = beams ./ vecnorm(beams);
            Vp = zf_precoder(Hhat);
            Fhat = min(abs(Hhat * beams).^2, [], 1);
            privateGain = mean(diag(abs(Hhat * Vp).^2));
            [~, PcHat] = rsma_sum_rate(Fhat, privateGain, ...
                K, sigma2, cfg.Pmax, cfg.powerAllocationTolerance);
            Pc(i,:,:,e) = PcHat;

            % Sec. 2.2. With imperfect CSIT the denominator varies by user.
            % Retain all private streams before minimizing over k.
            interference = sum(abs(H * Vp).^2, 2);
            for m = 1:size(beams, 2)
                vc = beams(:,m);
                gk = abs(H * vc).^2;
                Pp = cfg.Pmax - PcHat(m,:);
                Rck = log2(1 + PcHat(m,:) .* gk ./ (Pp .* interference + sigma2));
                Rc(i,m,:,e) = min(Rck, [], 1);
            end
        end
    end
    delta = max(abs(Rc - reference.commonRate(1:n,:,:,:,dim)), [], 'all');
    fprintf('CSIT M=%d max |difference| %.4g\n', M, delta);
    save(fullfile(out, sprintf('F7_M%d.mat', M)), 'Rc', 'Pc', 'cfg');
end
end

function beams = from_saved_starts(Hhat, V0, cfg)
% The M = 4 data include the actual five initial vectors for each estimate.
bestF = -Inf;
for s = 1:5
    vc = softmin_single_start(Hhat, 50, V0(:,s), cfg.softmin);
    F = multicast_min_gain(Hhat, vc);
    if F > bestF
        bestF = F;
        bestVc = vc;
    end
end
beams = [bestVc, lpa_sd(Hhat, cfg.lpaSd)];
end
