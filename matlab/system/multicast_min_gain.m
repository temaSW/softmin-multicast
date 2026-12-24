function F = multicast_min_gain(H, vc)
% MULTICAST_MIN_GAIN Eq. (5). Return F(vc) = min_k g_k(vc) in linear units.
% Normalize the input so that methods are compared at equal transmit power.

vc = vc(:);
if norm(vc) <= eps
    error('multicast_min_gain:ZeroBeamformer', 'The beamformer must be nonzero.');
end
vc = vc / norm(vc);
F = min(abs(H * vc).^2);
end
