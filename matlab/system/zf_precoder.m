function Vp = zf_precoder(H)
% ZF_PRECODER Sec. 2.2. Global normalization gives eta in Eq. (1).
%   For K <= M, Vp = pinv(H)/norm(pinv(H),'fro'). For full row rank,
%   H*Vp is a scalar multiple of the identity. Do not normalize columns:
%   that changes the common-stream denominators across users.
%   Outside the RSMA experiments (K > M), only M users are assigned private ZF streams. The remaining
%   private columns are zero and those users are served by the common stream.

[K, M] = size(H);
if K <= M
    W = pinv(H);
    scale = norm(W, 'fro');
    if ~isfinite(scale) || scale == 0
        error('zf_precoder:InvalidChannel', 'ZF requires a finite nonzero channel.');
    end
    Vp = W / scale;
    return;
end

privateSet = select_private_users_greedy(H, min(K, M));
Hs = H(privateSet, :);
W = pinv(Hs);

Vp = zeros(M, K);
Vp(:, privateSet) = W;
Vp = Vp / norm(Vp, 'fro');
end

function privateSet = select_private_users_greedy(H, maxUsers)
K = size(H, 1);
privateSet = zeros(1, maxUsers);
available = true(K, 1);

[~, firstUser] = max(sum(abs(H).^2, 2));
privateSet(1) = firstUser;
available(firstUser) = false;

for idxUser = 2:maxUsers
    basis = orth(H(privateSet(1:idxUser - 1), :).');
    scores = -inf(K, 1);

    for k = find(available).'
        h = H(k, :).';
        residual = h - basis * (basis' * h);
        scores(k) = real(residual' * residual);
    end

    [~, nextUser] = max(scores);
    privateSet(idxUser) = nextUser;
    available(nextUser) = false;
end
end
