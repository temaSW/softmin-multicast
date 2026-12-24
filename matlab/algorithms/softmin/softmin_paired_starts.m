function rec = softmin_paired_starts(sample, method, options, cfg)
% SOFTMIN_PAIRED_STARTS Table 8. Compare Algorithm 1 and Algorithm 2 on paired starts.
% H is K-by-M with K < M and rank K. All initial vectors in V0 lie in
% range(H'). Include QR, coordinate changes and recovery in total_s.
totalClock = tic;
timing = struct('basis_s',0,'channelTransform_s',0,'startTransform_s',0, ...
    'solver_s',0,'selection_s',0,'recovery_s',0,'finalEvaluation_s',0,'total_s',0);
H = sample.H;
B = [];
if strcmp(method, 'reduced')
    timer = tic;
    [B, ~] = qr(H', 0);                       % B is M-by-K, B'*B = I
    timing.basis_s = toc(timer);

    timer = tic;
    Hred = H * B;                             % Eq. (23)
    timing.channelTransform_s = toc(timer);

    timer = tic;
    starts = B' * sample.V0;                  % Inverse of Eq. (22) on range(B)
    starts = starts ./ vecnorm(starts);
    timing.startTransform_s = toc(timer);
    Hwork = Hred;
else
    Hwork = H;
    starts = sample.V0;
end

% Solve Eq. (5) or Eq. (24) in the selected coordinates.
beams = complex(zeros(size(starts)));
statistics = cell(1, cfg.numStarts);
timer = tic;
for s = 1:cfg.numStarts
    [beams(:,s), ~, statistics{s}] = softmin_single_start( ...
        Hwork, cfg.maxIterations, starts(:,s), options);
end
timing.solver_s = toc(timer);

timer = tic;
gains = min(abs(Hwork * beams).^2, [], 1);
[coordinateGain, selectedStart] = max(gains);
timing.selection_s = toc(timer);

timer = tic;
if strcmp(method, 'reduced')
    vcTilde = beams(:,selectedStart);
    vc = B * vcTilde;                         % Eq. (25)
else
    vc = beams(:,selectedStart);
end
vc = vc / norm(vc);
timing.recovery_s = toc(timer);

% Score both methods in the same antenna coordinates.
timer = tic;
originalGain = min(abs(H * vc).^2);
timing.finalEvaluation_s = toc(timer);
timing.total_s = toc(totalClock);
rec = struct('method',method,'v',vc,'originalGain',originalGain, ...
    'coordinateGain',coordinateGain,'gains',gains,'selectedStart',selectedStart, ...
    'beamsCoordinates',beams,'basis',B,'startsCoordinates',starts, ...
    'stats',{statistics},'timing',timing,'options',options);
end
