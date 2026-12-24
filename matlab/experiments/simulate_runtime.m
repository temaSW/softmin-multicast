function simulate_runtime(data, out, cfg, n, session)
% SIMULATE_RUNTIME Sec. 4.3. One MATLAB session, one warmup, two measured passes.
% F stores Eq. (5) in linear units. All elapsed times are in seconds.
time_profiles(data, out, cfg, n, session);
time_row_space(data, out, cfg, n, session);
end

function time_profiles(data, out, cfg, n, session)
% Table 7 uses profiles 1, 2, 4 and 6. Keep the two adjacent iteration
% caps in the schedule so that the execution order remains balanced.
profiles = cell(1, 6);
options = cfg.softmin;
% Table 7 reuses channel products during Armijo backtracking.
options.cacheProducts = true;
options.collectDiagnostics = false;
options.collectHistory = false;
options.stageLimit = 11;
profiles{1} = options;                % N_s/S/I_max = 5/11/50
options.numStarts = 1;
profiles{2} = options;                % 1/11/50
options.stageLimit = 6;
for k = 3:5
    options.maxIterations = 2*k + 2;  % 1/6/8, 1/6/10, 1/6/12
    profiles{k} = options;
end

profiles{6} = cfg.lpaSd;
profiles{6}.lpSolver = 'simplex';
pairs = [8 22 36];                    % M = K = 4, 16, 64
seconds = zeros(n, 6, 2, 3);
F = zeros(n, 6, 3);
for pass = 0:2
    for i = 1:numel(pairs)
        pair = pairs(i);
        sample = load(fullfile(data, 'timing', sprintf('fixture_%02d.mat', pair)));
        for j = 1:n
            H = sample.H(:,:,j);
            seed = double(sample.seeds(j));
            order = circshift(1:6, [0, mod(j+pair+session+pass-3, 6)]);
            if mod(floor((j-1)/6)+session+pass+pair, 2)
                order = fliplr(order);
            end
            for k = order
                options = profiles{k};
                rng(seed, 'twister');
                timer = tic;
                if k <= 5
                    vc = softmin(H, options);
                else
                    vc = lpa_sd(H, options);
                end
                vc = vc(:) / norm(vc);
                gain = min(abs(H * (vc / norm(vc))).^2);
                elapsed = toc(timer);
                F(j,k,i) = gain;
                if pass > 0
                    seconds(j,k,pass,i) = elapsed;
                end
            end
        end
        if pass == 2
            delta = max(abs(F(:,:,i) - sample.gains(1:n,:)), [], 'all');
            fprintf('Timing M=%d max |F difference| %.3g\n', sample.M, delta);
        end
    end
end
save(fullfile(out, sprintf('T7_session%d.mat', session)), 'F', 'seconds', 'pairs');
end

function time_row_space(data, out, cfg, n, session)
% Table 8. Pair Algorithms 1 and 2 on the same H and the same five starts.
modes = {'full', 'reduced'};
options = cfg.softmin;
options.collectDiagnostics = false;
options.collectHistory = false;
seconds = zeros(n, 2, 2, 15);
F = zeros(n, 2, 15);
pairs = zeros(15, 2);
inputs = cell(1, 15);
for i = 1:15
    inputs{i} = load(fullfile(data, 'rowspace', sprintf('pair_%02d.mat', i)));
    pairs(i,:) = [size(inputs{i}.H, 2), size(inputs{i}.H, 1)];
end
for pass = 0:2
    order = 1:15;
    count = min(n, 3);
    if pass > 0
        order = circshift(order, [0 session-1]);
        count = n;
    end
    if pass == 2
        order = fliplr(order);
    end
    for i = order
        for j = 1:count
            sample = struct('H', inputs{i}.H(:,:,j), 'V0', inputs{i}.V0(:,:,j));
            ids = 1:2;
            if pass && mod(session+i+j+pass, 2) == 0
                ids = [2 1];
            end
            for k = ids
                result = softmin_paired_starts(sample, modes{k}, options, cfg.softmin);
                F(j,k,i) = result.originalGain;
                if pass > 0
                    seconds(j,k,pass,i) = result.timing.total_s;
                end
            end
        end
    end
end
delta = max(abs(F(:,2,:) ./ F(:,1,:) - 1), [], 'all');
fprintf('Row space max relative difference %.3g\n', delta);
save(fullfile(out, sprintf('T8_session%d.mat', session)), 'F', 'seconds', 'pairs');
end
