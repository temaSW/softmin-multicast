function vc = mbf(H)
% MBF Matched beamforming (MBF), Sec. 4.1.
% a = pinv(H*H') * ones(K,1). Accumulate H'*a in user order.
[K, M] = size(H);
gram = H * H';
a = ones(1, K) * pinv(gram.');
vc = zeros(M, 1);
for k = 1:K
    vc = vc + a(k) * H(k,:)';
end
vc = vc ./ abs(norm(vc, 'fro'));
end
